#ifndef MODULE_GINT_SCALAR_GRID_H
#define MODULE_GINT_SCALAR_GRID_H

#include <cstddef>
#include <memory>
#include <vector>

namespace hamilt
{
template <class T>
class HContainer;
}

namespace ModuleGint
{
class GintInfo;

// One immutable geometry. No density matrix or local potential survives a call.
class ScalarGrid
{
  public:
    ~ScalarGrid();
    using Bank = hamilt::HContainer<double>;
    static std::shared_ptr<ScalarGrid> build(GintInfo& info, const Bank& bank);
    bool density(const std::vector<Bank>& dm, const std::vector<double*>& rho) const;
    bool potential(const double* const* v, double dr3, Bank* hr, int components) const;

  private:
    struct Tile;
    std::vector<Tile> tiles_;
    std::size_t stride_ = 0;
    std::size_t elements_ = 0;
    int workers_ = 1;
    ScalarGrid();
};
} // namespace ModuleGint

#endif // MODULE_GINT_SCALAR_GRID_H
