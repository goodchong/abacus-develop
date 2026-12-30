#include "../grid_support.h"
#include <gtest/gtest.h>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

using ModuleGint::GridSupport;

TEST(GridSupport, DifferentBlocksAndSignedImages)
{
    GridSupport support(3);
    support.add(0, {2, -1, 0}, 1);
    support.add(1, {0, 1, 0}, 2);
    support.add(0, {2, -1, 0}, 3);
    EXPECT_FALSE(support.shares_block(0, 1, {-2, 2, 0}));
    support.add(1, {0, 1, 0}, 3);
    EXPECT_TRUE(support.shares_block(0, 1, {-2, 2, 0}));
    EXPECT_TRUE(support.shares_block(1, 0, {2, -2, 0}));
    EXPECT_FALSE(support.shares_block(0, 1, {2, -2, 0}));
    EXPECT_TRUE(support.shares_block(0, 0, {0, 0, 0}));
    EXPECT_FALSE(support.shares_block(2, 2, {0, 0, 0}));
}

TEST(GridSupport, MatchesExplicitPairsIncludingSelfImages)
{
    using Image = GridSupport::Image;
    using Key = std::tuple<int, int, Image>;
    std::set<Key> reference;
    GridSupport support(5);
    for (int b = 0; b < 23; ++b)
    {
        std::vector<std::pair<int, Image>> atoms;
        for (int k = 0; k < b % 8; ++k)
        {
            const int i = (k + 2 * b) % 4;
            const Image r(k % 3 - 1, b % 2, (k + b) % 5 - 2);
            support.add(i, r, b);
            atoms.emplace_back(i, r);
        }
        for (const std::pair<int, Image> &a : atoms)
        {
            for (const std::pair<int, Image> &c : atoms)
            {
                const Image delta = c.second - a.second;
                reference.emplace(a.first, c.first, delta);
            }
        }
    }
    for (int i = 0; i < 5; ++i)
    {
        for (int j = 0; j < 5; ++j)
        {
            for (int x = -3; x <= 3; ++x)
            {
                for (int y = -1; y <= 1; ++y)
                {
                    for (int z = -5; z <= 5; ++z)
                    {
                        const Image shift(x, y, z);
                        const Key key(i, j, shift);
                        EXPECT_EQ(reference.count(key) != 0, support.shares_block(i, j, shift));
                    }
                }
            }
        }
    }
}
