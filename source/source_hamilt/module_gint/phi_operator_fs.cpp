#include "phi_operator.h"
#include "source_base/matrix.h"

namespace ModuleGint
{

// Contract each directed block once for simultaneous force and stress.
// The caller supplies thread-local accumulators. Periodic images may share iat.
void PhiOperator::force_and_stress(
    const double *phi,
    const double *dx,
    const double *dy,
    const double *dz,
    ModuleBase::matrix &force,
    ModuleBase::matrix &stress) const
{
    for (int a = 0; a < biggrid_->get_atoms_num(); ++a)
    {
        const int atom = biggrid_->get_atom(a)->get_iat();
        double fx = 0.0;
        double fy = 0.0;
        double fz = 0.0;
        double xx = 0.0;
        double xy = 0.0;
        double xz = 0.0;
        double yy = 0.0;
        double yz = 0.0;
        double zz = 0.0;
        for (int j = 0; j < biggrid_->get_mgrids_num(); ++j)
        {
            const Vec3d &r = atom_rcoords_[a][j];
            const int start = j * cols_ + atoms_startidx_[a];
            const int end = start + atoms_phi_len_[a];
            double x = 0.0;
            double y = 0.0;
            double z = 0.0;
            for (int k = start; k < end; ++k)
            {
                x += phi[k] * dx[k];
                y += phi[k] * dy[k];
                z += phi[k] * dz[k];
            }
            fx += x;
            fy += y;
            fz += z;
            xx += x * r.x;
            xy += x * r.y;
            xz += x * r.z;
            yy += y * r.y;
            yz += y * r.z;
            zz += z * r.z;
        }
        force(atom, 0) += 2.0 * fx;
        force(atom, 1) += 2.0 * fy;
        force(atom, 2) += 2.0 * fz;
        stress(0, 0) += 2.0 * xx;
        stress(0, 1) += 2.0 * xy;
        stress(0, 2) += 2.0 * xz;
        stress(1, 1) += 2.0 * yy;
        stress(1, 2) += 2.0 * yz;
        stress(2, 2) += 2.0 * zz;
    }
}

} // namespace ModuleGint
