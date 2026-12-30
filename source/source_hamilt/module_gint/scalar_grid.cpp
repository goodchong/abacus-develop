#include "scalar_grid.h"
#include "gint_info.h"
#include "phi_operator.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/timer.h"
#include <algorithm>
#include <limits>
#include <new>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleGint
{
namespace
{
int teamsize()
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

int worker_id()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

struct TileAtom
{
    int start;
    int width;
};

struct Pair
{
    int left;
    int right;
    int first;
    int rows;
    std::size_t offset;
};
} // namespace

struct ScalarGrid::Tile
{
    int rows = 0;
    int cols = 0;
    std::vector<int> index;
    std::vector<double> orbitals;
    std::vector<TileAtom> atoms;
    std::vector<Pair> density;
    std::vector<Pair> potential;
    bool prepare(const std::shared_ptr<BigGrid>& grid, const Bank& bank, std::size_t elements);
    void contract(const double* dm, double* work, double* rho) const;
    void integrate(const double* v, double dr3, double* work, double* partial) const;
};

ScalarGrid::ScalarGrid() = default;
ScalarGrid::~ScalarGrid() = default;

bool ScalarGrid::Tile::prepare(const std::shared_ptr<BigGrid>& grid, const Bank& bank, std::size_t elements)
{
    const int n = grid->get_atoms_num();
    if (!n)
    {
        return true;
    }
    PhiOperator op;
    op.set_bgrid(grid);
    rows = op.get_rows();
    cols = op.get_cols();
    grid->set_mgrids_local_idx(index);
    const std::size_t orbital_count = static_cast<std::size_t>(rows) * cols;
    orbitals.resize(orbital_count);
    op.set_phi(orbitals.data());
    int begin = 0;
    for (int i = 0; i < n; ++i)
    {
        const GintAtom* a = grid->get_atom(i);
        const int a_nw = a->get_nw();
        atoms.push_back({begin, a_nw});
        begin += a_nw;
        for (int j = 0; j < n; ++j)
        {
            const GintAtom* other = grid->get_atom(j);
            const int ia = a->get_iat();
            const int ib = other->get_iat();
            if (i > j && ia > ib)
            {
                continue;
            }
            const ModuleBase::Vector3<int> image = other->get_R() - a->get_R();
            const hamilt::BaseMatrix<double>* block = bank.find_matrix(ia, ib, image);
            if (!block)
            {
                if (i == j)
                {
                    return false;
                }
                continue;
            }
            const std::size_t offset = static_cast<std::size_t>(block->get_pointer() - bank.get_wrapper());
            const int other_nw = other->get_nw();
            const std::size_t block_size = static_cast<std::size_t>(a_nw) * other_nw;
            if (block->get_row_size() != a_nw || block->get_col_size() != other_nw
                || offset > elements || block_size > elements - offset)
            {
                return false;
            }
            // D uses the local image order. The self block uses its stored
            // triangle, whereas other images of the same atom count twice.
            if (i == j)
            {
                density.push_back({i, j, 0, rows, offset});
            }
            const std::pair<int, int> range = op.pair_range(i, j);
            if (range.second < range.first)
            {
                continue;
            }
            const int span_rows = range.second - range.first + 1;
            const Pair pair{i, j, range.first, span_rows, offset};
            if (i < j)
            {
                density.push_back(pair);
            }
            // compose_hr_gint fills only ia > ib. Keep BOTH image
            // directions for equal atoms, including nonzero translations.
            if (ia <= ib)
            {
                potential.push_back(pair);
            }
        }
    }
    return begin == cols;
}

void ScalarGrid::Tile::contract(const double* dm, double* work, double* rho) const
{
    const Tile& t = *this;
    if (t.orbitals.empty())
    {
        return;
    }
    const int ld = t.cols;
    const double* phi = t.orbitals.data();
    std::fill_n(work, t.orbitals.size(), 0.0);
    for (const Pair& pair : t.density)
    {
        const TileAtom& left = t.atoms[pair.left];
        const TileAtom& right = t.atoms[pair.right];
        const int shift = pair.first * ld;
        const double* dm_ptr = dm + pair.offset;
        if (pair.left == pair.right)
        {
            const double* phi_left = phi + left.start;
            double* work_left = work + left.start;
            BlasConnector::symm_cm('L', 'U', left.width, t.rows, 1.0, dm_ptr, left.width,
                                   phi_left, ld, 1.0, work_left, ld);
        }
        else
        {
            const double* phi_left = phi + shift + left.start;
            double* work_right = work + shift + right.start;
            BlasConnector::gemm('N', 'N', pair.rows, right.width, left.width, 2.0,
                                phi_left, ld, dm_ptr, right.width,
                                1.0, work_right, ld);
        }
    }
    for (int i = 0; i < t.rows; ++i)
    {
        const int row_offset = i * ld;
        const double* work_row = work + row_offset;
        const double* phi_row = phi + row_offset;
        rho[t.index[i]] += BlasConnector::dotc(ld, work_row, 1, phi_row, 1);
    }
}

void ScalarGrid::Tile::integrate(const double* v, double dr3, double* work, double* partial) const
{
    const Tile& t = *this;
    if (t.orbitals.empty())
    {
        return;
    }
    const int ld = t.cols;
    const double* phi = t.orbitals.data();
    for (int i = 0; i < t.rows; ++i)
    {
        const double weight = v[t.index[i]] * dr3;
        const int row_offset = i * ld;
        for (int j = 0; j < ld; ++j)
        {
            work[row_offset + j] = phi[row_offset + j] * weight;
        }
    }
    for (const Pair& pair : t.potential)
    {
        const TileAtom& left = t.atoms[pair.left];
        const TileAtom& right = t.atoms[pair.right];
        const int shift = pair.first * ld;
        const double* phi_left = phi + shift + left.start;
        const double* work_right = work + shift + right.start;
        double* partial_dst = partial + pair.offset;
        BlasConnector::gemm('T', 'N', left.width, right.width, pair.rows, 1.0,
                            phi_left, ld, work_right, ld,
                            1.0, partial_dst, right.width, base_device::AbacusDevice_t::CpuDevice);
    }
}

std::shared_ptr<ScalarGrid> ScalarGrid::build(GintInfo& info, const Bank& bank)
{
    // Worker zero can accumulate into the destination itself. Other
    // workers need private space until the local potential is reduced.
    // Oversize layouts continue using the streaming grid kernels.
    constexpr std::size_t limit = 512u * 1024u * 1024u;
    const std::vector<std::shared_ptr<BigGrid>>& grids = info.get_biggrids();
    // get_nnr() walks every atom pair. The bank is immutable throughout
    // preparation, so each tile can check offsets against the same extent.
    const std::size_t elements = bank.get_nnr();
    if (grids.empty() || !elements)
    {
        return nullptr;
    }
    const int max_workers = teamsize();
    const int grid_count = static_cast<int>(grids.size());
    const int workers = std::min(max_workers, grid_count);
    std::size_t stride = 0;
    long double bytes = static_cast<long double>(elements) * sizeof(double) * (workers - 1);
    for (const std::shared_ptr<BigGrid>& grid : grids)
    {
        const std::size_t n = grid->get_atoms_num();
        if (!n)
        {
            continue;
        }
        const std::size_t mgrids = static_cast<std::size_t>(grid->get_mgrids_num());
        const std::size_t phi_len = static_cast<std::size_t>(grid->get_phi_len());
        const std::size_t values = mgrids * phi_len;
        if (values > static_cast<std::size_t>(std::numeric_limits<int>::max()) || n > 46340)
        {
            return nullptr;
        }
        bytes += static_cast<long double>(values) * sizeof(double) + 4.0L * n * n * sizeof(Pair);
        stride = std::max(stride, values);
    }
    bytes += static_cast<long double>(stride) * workers * sizeof(double);
    if (!stride || bytes > static_cast<long double>(limit))
    {
        return nullptr;
    }
    try
    {
        std::shared_ptr<ScalarGrid> result(new ScalarGrid);
        result->workers_ = workers;
        result->stride_ = stride;
        result->elements_ = elements;
        result->tiles_.resize(grids.size());
        int failed = 0;
#pragma omp parallel for num_threads(workers) schedule(dynamic) reduction(|:failed)
        for (int i = 0; i < grid_count; ++i)
        {
            try
            {
                if (!result->tiles_[i].prepare(grids[i], bank, elements))
                {
                    failed = 1;
                }
            }
            catch (const std::bad_alloc&)
            {
                failed = 1;
            }
        }
        if (failed)
        {
            return nullptr;
        }
        return result;
    }
    catch (const std::bad_alloc&)
    {
        return nullptr;
    }
}

bool ScalarGrid::density(const std::vector<Bank>& dm, const std::vector<double*>& rho) const
{
    ModuleBase::timer::start("ScalarGrid", "density");
    if (dm.empty() || dm.size() != rho.size())
    {
        ModuleBase::timer::end("ScalarGrid", "density");
        return false;
    }
    for (const Bank& part : dm)
    {
        if (part.get_nnr() != elements_ || !part.get_wrapper())
        {
            ModuleBase::timer::end("ScalarGrid", "density");
            return false;
        }
    }
    // Validate and reserve the whole call before modifying any output.
    const std::size_t work_size = stride_ * static_cast<std::size_t>(workers_);
    std::unique_ptr<double[]> work(new (std::nothrow) double[work_size]);
    if (!work)
    {
        ModuleBase::timer::end("ScalarGrid", "density");
        return false;
    }
    const int tile_count = static_cast<int>(tiles_.size());
#pragma omp parallel for num_threads(workers_) schedule(dynamic)
    for (int i = 0; i < tile_count; ++i)
    {
        double* scratch = work.get() + stride_ * static_cast<std::size_t>(worker_id());
        for (std::size_t spin = 0; spin < dm.size(); ++spin)
        {
            tiles_[i].contract(dm[spin].get_wrapper(), scratch, rho[spin]);
        }
    }
    ModuleBase::timer::end("ScalarGrid", "density");
    return true;
}

bool ScalarGrid::potential(const double* const* v, double dr3, Bank* hr, int components) const
{
    ModuleBase::timer::start("ScalarGrid", "potential");
    for (int spin = 0; spin < components; ++spin)
    {
        if (hr[spin].get_nnr() != elements_ || !hr[spin].get_wrapper() || !v[spin])
        {
            ModuleBase::timer::end("ScalarGrid", "potential");
            return false;
        }
    }
    const std::size_t work_size = stride_ * static_cast<std::size_t>(workers_);
    std::unique_ptr<double[]> work(new (std::nothrow) double[work_size]);
    std::unique_ptr<double[]> partial;
    if (workers_ > 1)
    {
        const std::size_t partial_size = elements_ * static_cast<std::size_t>(workers_ - 1);
        partial.reset(new (std::nothrow) double[partial_size]);
        if (!partial)
        {
            ModuleBase::timer::end("ScalarGrid", "potential");
            return false;
        }
    }
    if (!work)
    {
        ModuleBase::timer::end("ScalarGrid", "potential");
        return false;
    }
    const int tile_count = static_cast<int>(tiles_.size());
#pragma omp parallel num_threads(workers_)
    {
        int active = 1;
#ifdef _OPENMP
        active = omp_get_num_threads();
#endif
        const int worker = worker_id();
        double* scratch = work.get() + stride_ * static_cast<std::size_t>(worker);
        // No other worker touches the destination until the tile barrier.
        // Both callers provide fresh, zeroed local matrices per component.
        for (int spin = 0; spin < components; ++spin)
        {
            double* target = hr[spin].get_wrapper();
            double* out = target;
            if (worker > 0)
            {
                out = partial.get() + elements_ * static_cast<std::size_t>(worker - 1);
                std::fill_n(out, elements_, 0.0);
            }
#pragma omp for schedule(dynamic)
            for (int i = 0; i < tile_count; ++i)
            {
                tiles_[i].integrate(v[spin], dr3, scratch, out);
            }
            if (active == 1)
            {
                continue;
            }
            const int pairs = hr[spin].size_atom_pairs();
#pragma omp for schedule(static)
            for (int p = 0; p < pairs; ++p)
            {
                const hamilt::AtomPair<double>& pair = hr[spin].get_atom_pair(p);
                // integrate() visits only upper atom blocks. For i == j
                // retain every signed image, including both R and -R.
                if (pair.get_atom_i() > pair.get_atom_j() || !pair.get_R_size())
                {
                    continue;
                }
                double* values = pair.get_pointer(0);
                const std::size_t offset = static_cast<std::size_t>(values - target);
                const std::size_t length = static_cast<std::size_t>(pair.get_R_size()) * pair.get_size();
                for (int j = 1; j < active; ++j)
                {
                    const double* add = partial.get() + static_cast<std::size_t>(j - 1) * elements_ + offset;
                    for (std::size_t i = 0; i < length; ++i)
                    {
                        values[i] += add[i];
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("ScalarGrid", "potential");
    return true;
}
} // namespace ModuleGint
