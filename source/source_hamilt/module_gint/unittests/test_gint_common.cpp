#include "../gint_common.h"
#include "../gint_info.h"
#include "gtest/gtest.h"

#include <complex>
#include <vector>

#ifdef __MPI
#include <mpi.h>
#endif

namespace
{

double expected_density_entry(const int atom_i, const int atom_j, const int row, const int col)
{
    return 1.0 + 100.0 * static_cast<double>(atom_i) + 10.0 * static_cast<double>(atom_j) +
           static_cast<double>(row * 4 + col);
}

std::complex<double> expected_upper_entry(
    const int row,
    const int col,
    const bool transverse,
    const std::complex<double> &existing)
{
    if (row == 0 && col == 2)
    {
        return std::complex<double>(5.0, 0.0);
    }
    if (row == 1 && col == 3)
    {
        return std::complex<double>(-3.0, 0.0);
    }
    if (row == 0 && col == 3)
    {
        return transverse ? std::complex<double>(2.0, -3.0) : existing;
    }
    if (row == 1 && col == 2)
    {
        return transverse ? std::complex<double>(2.0, 3.0) : std::complex<double>(0.0, 0.0);
    }
    return std::complex<double>(0.0, 0.0);
}

class GintCommonSpinorTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
#ifdef __MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
#endif
        ucell_.ntype = 1;
        ucell_.nat = 2;
        ucell_.atoms = new Atom[ucell_.ntype];
        ucell_.iat2it.resize(ucell_.nat);
        ucell_.iat2ia.resize(ucell_.nat);
        ucell_.atoms[0].na = 2;
        ucell_.atoms[0].nw = 2;
        ucell_.iat2it[0] = 0;
        ucell_.iat2it[1] = 0;
        ucell_.iat2ia[0] = 0;
        ucell_.iat2ia[1] = 1;
        ucell_.set_iat2iwt(2);
#ifdef __MPI
        paraV_ = new Parallel_Orbitals();
        paraV_->para_2d().init(8, 8, 2, MPI_COMM_WORLD, false);
        paraV_->set_atomic_trace(ucell_.get_iat2iwt(), ucell_.nat, 8);
#endif
    }

    void TearDown() override
    {
#ifdef __MPI
        delete paraV_;
        paraV_ = nullptr;
#endif
        delete[] ucell_.atoms;
        ucell_.atoms = nullptr;
    }

    UnitCell ucell_;
    int rank_ = 0;
#ifdef __MPI
    Parallel_Orbitals *paraV_ = nullptr;
#endif
};

TEST_F(GintCommonSpinorTest, SpinorPauliBlocksAndConjugateTransposeAtOppositeImage)
{
    using Complex = std::complex<double>;
    // Only the forward atom pair is integrated. Test a nonzero lattice return.
    const std::vector<int> images{2, 0, 1, 1, 1, 0, 0, 1, 0, 1, -1, 0, 0};
    const ModuleBase::Vector3<int> R(1, 0, 0);
    const Complex existing(5.0, 1.0);
    const bool transverse_cases[2] = {false, true};

    for (int t = 0; t < 2; ++t)
    {
        const bool transverse = transverse_cases[t];
        ModuleGint::GintInfo *info =
            ModuleGint::GintInfo::make_test_instance_ptr(ucell_, images, 4, transverse);

        std::vector<hamilt::HContainer<double>> pauli;
        for (int channel = 0; channel < 4; ++channel)
        {
            pauli.push_back(info->get_hr<double>());
            if (rank_ == 0)
            {
                pauli.back().find_matrix(0, 1, R)->get_value(0, 1) = static_cast<double>(channel + 1);
            }
        }

#ifdef __MPI
        hamilt::HContainer<Complex> spin(paraV_, nullptr, &images);
        spin.set_zero();
        hamilt::AtomPair<Complex> *upper_pair = spin.find_pair(0, 1);
        if (upper_pair != nullptr)
        {
            hamilt::BaseMatrix<Complex> *upper = upper_pair->find_matrix(R);
            for (int row = 0; row < upper_pair->get_row_size(); ++row)
            {
                const int grow = paraV_->para_2d().irglb(upper_pair->get_begin_row() + row);
                for (int col = 0; col < upper_pair->get_col_size(); ++col)
                {
                    const int gcol = paraV_->para_2d().icglb(upper_pair->get_begin_col() + col);
                    if (grow == 0 && gcol == 7)
                    {
                        upper->get_value(row, col) = existing;
                    }
                }
            }
        }
#else
        hamilt::HContainer<Complex> spin = info->get_hr<Complex>(2);
        spin.find_matrix(0, 1, R)->get_value(0, 3) = existing;
#endif

        ModuleGint::merge_hr_part_to_hR(pauli, &spin, *info);

#ifdef __MPI
        if (upper_pair != nullptr)
        {
            const hamilt::BaseMatrix<Complex> *upper = upper_pair->find_matrix(R);
            for (int row = 0; row < upper_pair->get_row_size(); ++row)
            {
                const int arow = paraV_->para_2d().irglb(upper_pair->get_begin_row() + row);
                for (int col = 0; col < upper_pair->get_col_size(); ++col)
                {
                    const int acol = paraV_->para_2d().icglb(upper_pair->get_begin_col() + col) - 4;
                    const Complex want = expected_upper_entry(arow, acol, transverse, existing);
                    EXPECT_EQ(upper->get_value(row, col), want);
                }
            }
        }
        hamilt::AtomPair<Complex> *lower_pair = spin.find_pair(1, 0);
        if (lower_pair != nullptr)
        {
            const hamilt::BaseMatrix<Complex> *lower = lower_pair->find_matrix(-R);
            for (int row = 0; row < lower_pair->get_row_size(); ++row)
            {
                const int arow = paraV_->para_2d().irglb(lower_pair->get_begin_row() + row) - 4;
                for (int col = 0; col < lower_pair->get_col_size(); ++col)
                {
                    const int acol = paraV_->para_2d().icglb(lower_pair->get_begin_col() + col);
                    const Complex want =
                        transverse ? std::conj(expected_upper_entry(acol, arow, true, existing))
                                   : std::conj(expected_upper_entry(acol, arow, false, Complex(0.0, 0.0)));
                    EXPECT_EQ(lower->get_value(row, col), want);
                }
            }
        }

        hamilt::HContainer<double> density(paraV_, nullptr, &images);
        density.set_zero();
        for (int p = 0; p < density.size_atom_pairs(); ++p)
        {
            hamilt::AtomPair<double> &ap = density.get_atom_pair(p);
            const int ai = ap.get_atom_i();
            const int aj = ap.get_atom_j();
            hamilt::BaseMatrix<double> *mat = ap.find_matrix(ap.get_R_index(0));
            for (int row = 0; row < ap.get_row_size(); ++row)
            {
                const int arow = paraV_->para_2d().irglb(ap.get_begin_row() + row) - ai * 4;
                for (int col = 0; col < ap.get_col_size(); ++col)
                {
                    const int acol = paraV_->para_2d().icglb(ap.get_begin_col() + col) - aj * 4;
                    mat->get_value(row, col) = expected_density_entry(ai, aj, arow, acol);
                }
            }
        }
#else
        const hamilt::BaseMatrix<Complex> *upper = spin.find_matrix(0, 1, R);
        const hamilt::BaseMatrix<Complex> *lower = spin.find_matrix(1, 0, -R);
        EXPECT_EQ(upper->get_value(0, 2), Complex(5.0, 0.0));
        EXPECT_EQ(upper->get_value(1, 3), Complex(-3.0, 0.0));
        if (transverse)
        {
            EXPECT_EQ(upper->get_value(0, 3), Complex(2.0, -3.0));
            EXPECT_EQ(upper->get_value(1, 2), Complex(2.0, 3.0));
            for (int row = 0; row < 4; ++row)
            {
                for (int col = 0; col < 4; ++col)
                {
                    EXPECT_EQ(lower->get_value(col, row), std::conj(upper->get_value(row, col)));
                }
            }
        }
        else
        {
            EXPECT_EQ(upper->get_value(0, 3), existing);
        }

        hamilt::HContainer<double> density = info->get_hr<double>(2);
        for (int p = 0; p < density.size_atom_pairs(); ++p)
        {
            hamilt::AtomPair<double> &ap = density.get_atom_pair(p);
            const int ai = ap.get_atom_i();
            const int aj = ap.get_atom_j();
            hamilt::BaseMatrix<double> *mat = ap.find_matrix(ap.get_R_index(0));
            for (int row = 0; row < 4; ++row)
            {
                for (int col = 0; col < 4; ++col)
                {
                    mat->get_value(row, col) = expected_density_entry(ai, aj, row, col);
                }
            }
        }
#endif

        std::vector<hamilt::HContainer<double> *> input{&density};
        std::vector<hamilt::HContainer<float>> split;
        for (int channel = 0; channel < 4; ++channel)
        {
            split.push_back(info->get_hr<float>());
        }
        ModuleGint::dm_2d_to_gint(*info, input, split);
        for (int channel = 0; channel < 4; ++channel)
        {
            const int row_shift = channel / 2;
            const int col_shift = channel % 2;
            const double expected = expected_density_entry(0, 1, row_shift, 2 + col_shift);
            EXPECT_FLOAT_EQ(split[channel].find_matrix(0, 1, R)->get_value(0, 1), static_cast<float>(expected));
        }
    }
}

} // namespace
