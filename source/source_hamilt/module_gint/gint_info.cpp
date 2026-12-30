#include "gint_info.h"
#include "gint_type.h"
#include "grid_support.h"
#include "scalar_grid.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_cell/cal_nelec_nband.h"
#include <cassert>
#include <cmath>
#include <exception>
#include <map>
#include <new>
#include <ostream>
#include <utility>

namespace ModuleGint
{

GintInfo::GintInfo(
    const FFTGridView &grid,
    std::ostream &log,
    const Numerical_Orbital *Phi,
    const UnitCell &ucell,
    Grid_Driver &gd,
    const int nspin,
    const bool gamma_only,
    const bool domag,
    const bool use_gpu,
    const int nstream)
    : ucell_(&ucell), nspin_(nspin), gamma_only_(gamma_only), domag_(domag), use_gpu_(use_gpu)
{
    // initialize the unitcell information
    unitcell_info_ = std::make_shared<UnitCellInfo>(
        ucell_->a1 * ucell_->lat0, ucell_->a2 * ucell_->lat0, ucell_->a3 * ucell_->lat0, grid.blocks.x, grid.blocks.y,
        grid.blocks.z, grid.mesh.x, grid.mesh.y, grid.mesh.z);

    biggrid_info_ = unitcell_info_->get_bgrid_info();
    meshgrid_info_ = biggrid_info_->get_mgrid_info();

    const SlabAxis axis = GintSlabLayout::select_axis(grid, ucell);
    slab_layout_ = std::make_shared<GintSlabLayout>(grid, axis);
    log << " Gint slab axis = " << "abc"[static_cast<int>(axis)] << '\n';
    const Vec3i &start = slab_layout_->block_start();
    const Vec3i &count = slab_layout_->block_count();
    localcell_info_ =
        std::make_shared<LocalCellInfo>(start.x, start.y, start.z, count.x, count.y, count.z, unitcell_info_);

    // initialize the biggrids
    BigGrid::init_localcell_info(localcell_info_);
    BigGrid::init_unitcell_info(unitcell_info_);
    BigGrid::init_bgrid_info(biggrid_info_);

    for (int i = 0; i < localcell_info_->get_bgrids_num(); i++)
    {
        biggrids_.push_back(std::make_shared<BigGrid>(i));
    }

    // initialize the atoms and the numerical orbital
    init_atoms_(ucell_->ntype, ucell_->atoms, Phi);

    // initialize trace_lo_ and lgd_
    init_trace_lo_(ucell, nspin_);

    // initialize the ijr_info
    // this step needs to be done after init_atoms_, because it requires the information of is_atom_on_bgrid
    init_ijr_info_(ucell, gd);

#ifdef __CUDA
    if (use_gpu_)
    {
        streams_num_ = nstream; // the default value of num_stream is 4
        const int batch_size = grid.local_z_blocks();
        init_bgrid_batches_(batch_size);
        gpu_vars_ = std::make_shared<GintGpuVars>(biggrid_info_, ucell, Phi);
    }
#endif
}

GintInfo::~GintInfo()
{
    ModuleBase::Memory::record("GintInfo::trace_lo_", -(long long)(sizeof(int) * trace_lo_.size()), true);
    ModuleBase::Memory::record("GintInfo::ijr_info_", -(long long)(sizeof(int) * ijr_info_.size()), true);
}

void GintInfo::enable_scalar_grid()
{
    plan_pending_ = !use_gpu_ && !gamma_only_;
}

const ScalarGrid *GintInfo::scalar_grid(const HContainer<double> &bank)
{
    // A mixed-precision controller may switch between calls. Reuse the
    // immutable geometry only when this particular contraction is fp64.
    if (exec_precision_ != GintPrecision::fp64 || (!scalar_ && !plan_pending_))
    {
        return nullptr;
    }
    if (bank.is_gamma_only() || !bank.get_wrapper() || bank.get_ijr_info() != ijr_info_)
    {
        return nullptr;
    }
    if (plan_pending_)
    {
        plan_pending_ = false;
        scalar_ = ScalarGrid::build(*this, bank);
    }
    return scalar_.get();
}

void GintInfo::locate_atom_(
    const int type_idx,
    const int atom_idx,
    const int global_iat,
    const Atom &atom,
    const Numerical_Orbital *orb,
    const Vec3i &ext_bgrid,
    std::vector<std::pair<int, const GintAtom *>> *hits)
{
    Vec3d fraction;
    fraction.x = atom.taud[atom_idx].x * unitcell_info_->get_nbx();
    fraction.y = atom.taud[atom_idx].y * unitcell_info_->get_nby();
    fraction.z = atom.taud[atom_idx].z * unitcell_info_->get_nbz();
    const Vec3i atom_bgrid_idx(
        static_cast<int>(fraction.x), static_cast<int>(fraction.y), static_cast<int>(fraction.z));
    const Vec3d delta(fraction.x - atom_bgrid_idx.x, fraction.y - atom_bgrid_idx.y, fraction.z - atom_bgrid_idx.z);
    const Vec3d tau_in_biggrid = biggrid_info_->get_cartesian_coord(delta);

    const Vec3i ucell_idx_atom = unitcell_info_->get_unitcell_idx(atom_bgrid_idx);
    std::map<ModuleBase::Vector3<int>, ModuleGint::GintAtom> &r_to_atom = atoms_[global_iat];

    for (int bgrid_x = atom_bgrid_idx.x - ext_bgrid.x; bgrid_x <= atom_bgrid_idx.x + ext_bgrid.x; bgrid_x++)
    {
        for (int bgrid_y = atom_bgrid_idx.y - ext_bgrid.y; bgrid_y <= atom_bgrid_idx.y + ext_bgrid.y; bgrid_y++)
        {
            for (int bgrid_z = atom_bgrid_idx.z - ext_bgrid.z; bgrid_z <= atom_bgrid_idx.z + ext_bgrid.z; bgrid_z++)
            {
                const Vec3i ext_bgrid_idx(bgrid_x, bgrid_y, bgrid_z);
                const Vec3i norm_bgrid_idx = unitcell_info_->map_ext_idx_to_ucell(ext_bgrid_idx);
                if (localcell_info_->is_bgrid_in_lcell(norm_bgrid_idx) == false)
                {
                    continue;
                }
                const int bgrid_local_idx = localcell_info_->get_bgrid_local_idx_1D(norm_bgrid_idx);
                const Vec3i ucell_idx_bgrid = unitcell_info_->get_unitcell_idx(ext_bgrid_idx);

                // Folding the grid into cell zero shifts the atom image by the same lattice translation.
                const Vec3i ucell_idx_rel = ucell_idx_atom - ucell_idx_bgrid;
                std::map<ModuleBase::Vector3<int>, ModuleGint::GintAtom>::iterator it = r_to_atom.find(ucell_idx_rel);
                if (it == r_to_atom.end())
                {
                    Vec3i ext_atom_bgrid_idx(
                        atom_bgrid_idx.x - ucell_idx_bgrid.x * unitcell_info_->get_nbx(),
                        atom_bgrid_idx.y - ucell_idx_bgrid.y * unitcell_info_->get_nby(),
                        atom_bgrid_idx.z - ucell_idx_bgrid.z * unitcell_info_->get_nbz());
                    assert(unitcell_info_->get_unitcell_idx(ext_atom_bgrid_idx) == ucell_idx_rel);
                    it = r_to_atom
                             .insert(std::make_pair(
                                 ucell_idx_rel,
                                 GintAtom(
                                     &atom, type_idx, atom_idx, global_iat, ext_atom_bgrid_idx, ucell_idx_rel,
                                     tau_in_biggrid, orb, ucell_)))
                             .first;
                }
                if (biggrids_[bgrid_local_idx]->is_atom_on_bgrid(&it->second))
                {
                    if (hits)
                    {
                        hits->emplace_back(bgrid_local_idx, &it->second);
                    }
                    else
                    {
                        biggrids_[bgrid_local_idx]->add_atom(&it->second);
                        is_atom_in_proc_[global_iat] = true;
                    }
                }
            }
        }
    }
}

void GintInfo::init_atoms_(int ntype, const Atom *atoms, const Numerical_Orbital *Phi)
{
    ModuleBase::timer::start("GintInfo", "init_atoms");
    int first = 0;
    is_atom_in_proc_.resize(ucell_->nat, false);
    atoms_.resize(ucell_->nat);
    orbs_.resize(ntype);

    using Hits = std::vector<std::pair<int, const GintAtom *>>;
#ifdef _OPENMP
    const bool threaded = !use_gpu_;
#endif
    for (int i = 0; i < ntype; i++)
    {
        const Atom &atom = atoms[i];
        orbs_[i] = Phi[i];
        const Numerical_Orbital *orb = &orbs_[i];

        // rcut extends to the maximum big grids in x, y, z directions
        const Vec3i ext_bgrid = biggrid_info_->max_ext_bgrid_num(atom.Rcut);
#ifdef _OPENMP
        if (threaded && atom.na > 1)
        {
            // One map and hit list per atom. Map nodes keep their addresses.
            std::vector<Hits> pending(atom.na);
            std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 1)
            for (int j = 0; j < atom.na; ++j)
            {
                try
                {
                    locate_atom_(i, j, first + j, atom, orb, ext_bgrid, &pending[j]);
                }
                catch (...)
                {
#pragma omp critical(gint_locate_atom_error)
                    {
                        if (!error)
                        {
                            error = std::current_exception();
                        }
                    }
                }
            }
            if (error)
            {
                std::rethrow_exception(error);
            }
            // Replay type, atom, then x/y/z order. Also keep vector<bool>
            // writes serial because unrelated bits may share a storage word.
            for (int j = 0; j < atom.na; ++j)
            {
                for (const std::pair<int, const GintAtom *> &hit : pending[j])
                {
                    biggrids_[hit.first]->add_atom(hit.second);
                }
                is_atom_in_proc_[first + j] = !pending[j].empty();
            }
        }
        else
#endif
        {
            for (int j = 0; j < atom.na; ++j)
            {
                locate_atom_(i, j, first + j, atom, orb, ext_bgrid, nullptr);
            }
        }
        first += atom.na;
    }
    ModuleBase::timer::end("GintInfo", "init_atoms");
}

void GintInfo::init_trace_lo_(const UnitCell &ucell, const int nspin)
{
    // same helper that cal_atoms_info() uses to fill PARAM.globalv.nlocal, so this
    // no longer duplicates that formula
    const int nlocal = unitcell::cal_nlocal(ucell.atoms, ucell.ntype, nspin);
    this->trace_lo_ = std::vector<int>(nlocal, -1);
    this->lgd_ = 0;
    int iat = 0;
    int iw_all = 0;
    int iw_local = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            if (is_atom_in_proc_[iat])
            {
                int nw0 = ucell.atoms[it].nw;
                if (nspin == 4)
                { // added by zhengdy-soc, need to be double in soc
                    nw0 *= 2;
                    this->lgd_ += nw0;
                }
                else
                {
                    this->lgd_ += nw0;
                }

                for (int iw = 0; iw < nw0; iw++)
                {
                    this->trace_lo_[iw_all] = iw_local;
                    ++iw_local;
                    ++iw_all;
                }
            }
            else
            {
                // global index of atomic orbitals
                iw_all += ucell.atoms[it].nw;
                if (nspin == 4)
                {
                    iw_all += ucell.atoms[it].nw;
                }
            }
            ++iat;
        }
    }
    ModuleBase::Memory::record("GintInfo::trace_lo_", (long long)(sizeof(int) * trace_lo_.size()), true);
}

void GintInfo::init_ijr_info_(const UnitCell &ucell, Grid_Driver &gd)
{
    // Partitioned CPU grids can own many atoms without ever using all
    // their pair images together. Only narrow the grid-local matrix, never
    // the Hamiltonian or density matrix owned by the electronic solver.
    std::unique_ptr<GridSupport> support;
    const bool partitioned = get_bgrids_num() < unitcell_info_->get_bgrids_num();
    if (partitioned && !gamma_only_ && !use_gpu_)
    {
        try
        {
            support.reset(new GridSupport(ucell.nat));
            for (int block = 0; block < get_bgrids_num(); ++block)
            {
                for (const GintAtom *atom : biggrids_[block]->get_atoms())
                {
                    support->add(atom->get_iat(), atom->get_R(), block);
                }
            }
        }
        catch (const std::bad_alloc &)
        {
            support.reset();
        }
    }

    HContainer<double> hr_gint_local(ucell.nat);
    // prepare the row_index and col_index for construct AtomPairs, they are
    // same, name as orb_index
    std::vector<int> orb_index(ucell.nat + 1);
    orb_index[0] = 0;
    for (int i = 1; i < orb_index.size(); i++)
    {
        int type = ucell.iat2it[i - 1];
        orb_index[i] = orb_index[i - 1] + ucell.atoms[type].nw;
    }

    for (int T1 = 0; T1 < ucell.ntype; ++T1)
    {
        const Atom *atom1 = &(ucell.atoms[T1]);
        for (int I1 = 0; I1 < atom1->na; ++I1)
        {
            const ModuleBase::Vector3<double> &tau1 = atom1->tau[I1];
            const int iat1 = ucell.itia2iat(T1, I1);
            // whether this atom is in this processor.
            if (this->is_atom_in_proc_[iat1])
            {
                gd.Find_atom(ucell, tau1, T1, I1);
                for (int ad = 0; ad < gd.getAdjacentNum() + 1; ++ad)
                {
                    const int T2 = gd.getType(ad);
                    const int I2 = gd.getNatom(ad);
                    const int iat2 = ucell.itia2iat(T2, I2);
                    const Atom *atom2 = &(ucell.atoms[T2]);

                    // NOTE: hr_gint wil save total number of atom pairs,
                    // if only upper triangle is saved, the lower triangle will
                    // be lost in 2D-block parallelization. if the adjacent atom
                    // is in this processor.
                    if (this->is_atom_in_proc_[iat2])
                    {
                        Vec3d dtau = gd.getAdjacentTau(ad) - tau1;
                        double distance = dtau.norm() * ucell.lat0;
                        double rcut = atom1->Rcut + atom2->Rcut;

                        // if(distance < rcut)
                        //  mohan reset this 2013-07-02 in Princeton
                        //  we should make absolutely sure that the distance is
                        //  smaller than rcuts[it] this should be consistant
                        //  with LCAO_nnr::cal_nnrg function typical example : 7
                        //  Bohr cutoff Si orbital in 14 Bohr length of cell.
                        //  distance = 7.0000000000000000
                        //  rcuts[it] = 7.0000000000000008
                        if (distance < rcut - 1.0e-15)
                        {
                            // calculate R index
                            const ModuleBase::Vector3<int> &R_index = gd.getBox(ad);
                            if (support && !support->shares_block(iat1, iat2, R_index))
                            {
                                continue;
                            }
                            // insert this atom-pair into this->hr_gint
                            hamilt::AtomPair<double> tmp_atom_pair(
                                iat1, iat2, R_index.x, R_index.y, R_index.z, orb_index.data(), orb_index.data(),
                                ucell.nat);
                            hr_gint_local.insert_pair(tmp_atom_pair);
                        }
                    }
                }
            }
        }
    }
    this->ijr_info_ = hr_gint_local.get_ijr_info();
    ModuleBase::Memory::record("GintInfo::ijr_info_", (long long)(sizeof(int) * ijr_info_.size()), true);
    return;
}

#ifdef __CUDA
void GintInfo::init_bgrid_batches_(int batch_size)
{
    for (int i = 0; i < biggrids_.size(); i += batch_size)
    {
        std::vector<std::shared_ptr<BigGrid>> bgrid_vec;
        for (int j = i; j < i + batch_size && j < biggrids_.size(); j++)
        {
            bgrid_vec.push_back(biggrids_[j]);
        }
        std::shared_ptr<BatchBigGrid> bgrid_batch = std::make_shared<BatchBigGrid>(bgrid_vec);
        bgrid_batches_.push_back(bgrid_batch);
    }
}
#endif

} // namespace ModuleGint
