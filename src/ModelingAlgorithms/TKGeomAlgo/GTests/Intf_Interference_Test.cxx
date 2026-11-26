// Copyright (c) 2026 Timon Gentzsch
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

#include <Intf_Interference.hxx>
#include <Intf_SectionLine.hxx>
#include <Intf_TangentZone.hxx>
#include <gtest/gtest.h>
#include <initializer_list>
#include <utility>
#include <vector>

namespace
{
class Zones : public Intf_Interference
{
public:
  Zones()
      : Intf_Interference(false)
  {
  }

  void add(std::initializer_list<int> addresses, double parameter)
  {
    Intf_TangentZone zone;
    for (int id : addresses)
      zone.Append(Intf_SectionPoint(gp_Pnt(id, parameter, 0),
                                    Intf_VERTEX,
                                    id,
                                    0,
                                    parameter,
                                    Intf_FACE,
                                    3,
                                    1,
                                    parameter,
                                    0));
    if (!Insert(zone))
      myTZones.Append(std::move(zone));
  }

  std::vector<int> boundary(int index) const
  {
    const auto&      zone = ZoneValue(index);
    std::vector<int> ids;
    for (int i = 1; i <= zone.NumberOfPoints(); ++i)
    {
      Intf_PIType type;
      int         id, other;
      double      parameter;
      zone.GetPoint(i).InfoFirst(type, id, other, parameter);
      ids.push_back(id);
    }
    return ids;
  }
};
} // namespace

TEST(Intf_Interference, MergingTangentZonesPreservesWindingAndRepeatedMeshAddresses)
{
  // Points at different parameters and coordinates still name the same two mesh elements.
  const auto merged = [](std::initializer_list<int> incoming) {
    Zones zones;
    zones.add({1, 2, 3}, 0.2);
    zones.add(incoming, 0.8);
    EXPECT_EQ(zones.NbTangentZones(), 1);
    return zones.boundary(1);
  };
  EXPECT_EQ(merged({2, 1, 4}), (std::vector<int>{1, 4, 2, 3}));
  EXPECT_EQ(merged({2, 1, 4, 5, 6}), (std::vector<int>{1, 4, 5, 6, 2, 3}));
  EXPECT_EQ(merged({1, 2, 4, 5, 6}), (std::vector<int>{1, 6, 5, 4, 2, 3}));
  EXPECT_EQ(merged({2, 5, 6, 2, 3}), (std::vector<int>{1, 2, 6, 5, 2, 3}));
  EXPECT_EQ(merged({3, 7, 3, 8, 9}), (std::vector<int>{1, 2, 3, 8, 9, 3, 7, 3, 3}));
}

TEST(Intf_Interference, ASharedBoundaryJoinsTwoPreviouslyDisjointZones)
{
  Zones zones;
  zones.add({1, 2, 3}, 0.);
  zones.add({4, 5, 6}, 0.);
  ASSERT_EQ(zones.NbTangentZones(), 2);
  zones.add({2, 1, 4, 5, 7}, 0.5);
  ASSERT_EQ(zones.NbTangentZones(), 1);
  EXPECT_EQ(zones.boundary(1), (std::vector<int>{4, 1, 3, 2, 7, 5, 6}));
}
