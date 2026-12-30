#ifndef MODULE_GINT_GRID_SUPPORT_H
#define MODULE_GINT_GRID_SUPPORT_H

#include "source_base/vector3.h"
#include <map>
#include <vector>

namespace ModuleGint
{
// Record only local block numbers, never grid values or orbital products.
// The order of insertion is the increasing local BigGrid index.
class GridSupport
{
  public:
    using Image = ModuleBase::Vector3<int>;

    explicit GridSupport(int atoms) : images_(atoms) {}

    void add(int atom, const Image& image, int block)
    {
        images_[atom][image].push_back(block);
    }

    bool shares_block(int i, int j, const Image& shift) const
    {
        // PhiOperator and ScalarGrid both address H and D by Rj - Ri.
        // Retain the complete block even when only one mesh point might
        // contribute. This also covers derivatives and both spin indices.
        using ImageMap = std::map<Image, std::vector<int>>;
        for (const std::pair<const Image, std::vector<int>>& left : images_[i])
        {
            const Image other = left.first + shift;
            const ImageMap::const_iterator right = images_[j].find(other);
            if (right != images_[j].end() && intersect(left.second, right->second))
            {
                return true;
            }
        }
        return false;
    }

  private:
    static bool intersect(const std::vector<int>& a, const std::vector<int>& b)
    {
        if (a.back() < b.front() || b.back() < a.front())
        {
            return false;
        }
        std::vector<int>::const_iterator x = a.begin();
        std::vector<int>::const_iterator y = b.begin();
        while (x != a.end() && y != b.end())
        {
            if (*x == *y)
            {
                return true;
            }
            if (*x < *y)
            {
                ++x;
            }
            else
            {
                ++y;
            }
        }
        return false;
    }

    std::vector<std::map<Image, std::vector<int>>> images_;
};
} // namespace ModuleGint

#endif // MODULE_GINT_GRID_SUPPORT_H
