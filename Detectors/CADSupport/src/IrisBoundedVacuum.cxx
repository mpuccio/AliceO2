// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#include "CADSupport/IrisBoundedVacuum.h"
#include "CADSupport/O2BVHSurfaceSolid.h"

#include <TGeoBoolNode.h>
#include <TGeoMatrix.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

ClassImp(IrisBoundedVacuum);

namespace
{
using Point = std::array<double, 3>;
constexpr double boxPaddingCM = .001;

struct Bounds {
  Point low, high;

  bool contains(const double* point) const
  {
    for (int axis = 0; axis < 3; ++axis) {
      if (point[axis] < low[axis] || point[axis] > high[axis])
        return false;
    }
    return true;
  }

  double lowerDistanceSquared(const double* point) const
  {
    double square = 0.;
    for (int axis = 0; axis < 3; ++axis) {
      const auto gap = std::max({0., low[axis] - point[axis], point[axis] - high[axis]});
      square += gap * gap;
    }
    return square;
  }
};

Bounds placedBounds(const TGeoBBox& box, const TGeoMatrix& matrix)
{
  constexpr auto inf = std::numeric_limits<double>::infinity();
  Bounds bounds{{inf, inf, inf}, {-inf, -inf, -inf}};
  const Point half{box.GetDX(), box.GetDY(), box.GetDZ()};
  const auto* origin = box.GetOrigin();
  for (int corner = 0; corner < 8; ++corner) {
    Point local{}, world{};
    for (int axis = 0; axis < 3; ++axis) {
      local[axis] = origin[axis] + (corner & (1 << axis) ? half[axis] : -half[axis]);
    }
    matrix.LocalToMaster(local.data(), world.data());
    for (int axis = 0; axis < 3; ++axis) {
      bounds.low[axis] = std::min(bounds.low[axis], world[axis] - boxPaddingCM);
      bounds.high[axis] = std::max(bounds.high[axis], world[axis] + boxPaddingCM);
    }
  }
  return bounds;
}

TGeoSubtraction* copySubtraction(const TGeoCompositeShape& original)
{
  const auto* node = dynamic_cast<const TGeoSubtraction*>(original.GetBoolNode());
  if (!node) {
    throw std::invalid_argument("Expected an IRIS vacuum bore subtraction");
  }
  return new TGeoSubtraction(node->GetLeftShape(), node->GetRightShape(),
                             node->GetLeftMatrix(), node->GetRightMatrix());
}
} // namespace

struct IrisBoundedVacuum::Tree {
  struct Cut {
    const TGeoShape* shape;
    const TGeoMatrix* matrix;
    Bounds bounds;
    bool exactSafety;
  };

  struct Group {
    Bounds bounds;
    int left = -1, right = -1, leaf = -1;
    bool exactSafety = false;
  };

  std::vector<Cut> leaves;
  std::vector<Group> groups;

  explicit Tree(const TGeoSubtraction& node)
  {
    // The generated union has no transforms at group nodes. The exact
    // cutter-local transforms remain attached to the terminal branches.
    if (!append(*node.GetRightShape(), *node.GetRightMatrix())) {
      return;
    }
    groups.reserve(2 * leaves.size() - 1);
    build(0, leaves.size());
  }

  bool append(const TGeoShape& shape, const TGeoMatrix& matrix)
  {
    const auto* compound = dynamic_cast<const TGeoCompositeShape*>(&shape);
    if (compound && std::string_view(shape.GetName()).starts_with("IRISVacCut_")) {
      const auto* node = dynamic_cast<const TGeoUnion*>(compound->GetBoolNode());
      return node && matrix.IsIdentity() &&
             append(*node->GetLeftShape(), *node->GetLeftMatrix()) &&
             append(*node->GetRightShape(), *node->GetRightMatrix());
    }
    // The CADSupport nearest-patch safety cannot be below the distance
    // to the union of its conservative patch boxes. Keep the ROOT and
    // tessellated estimates in the minimum even if their boxes are far.
    const auto* box = dynamic_cast<const TGeoBBox*>(&shape);
    if (!box || matrix.IsScale()) {
      return false;
    }
    leaves.push_back({&shape, &matrix, placedBounds(*box, matrix), shape.IsA() == o2::cad::O2BVHSurfaceSolid::Class()});
    return true;
  }

  int build(int begin, int end)
  {
    const auto index = static_cast<int>(groups.size());
    Group node{leaves[begin].bounds};
    if (end - begin == 1) {
      node.leaf = begin;
      node.exactSafety = leaves[begin].exactSafety;
      groups.push_back(node);
      return index;
    }

    Point low = leaves[begin].bounds.low, high = low;
    for (int i = begin; i < end; ++i) {
      for (int axis = 0; axis < 3; ++axis) {
        const auto& box = leaves[i].bounds;
        node.bounds.low[axis] = std::min(node.bounds.low[axis], box.low[axis]);
        node.bounds.high[axis] = std::max(node.bounds.high[axis], box.high[axis]);
        const auto centre = box.low[axis] + box.high[axis];
        if (i == begin)
          low[axis] = high[axis] = centre;
        low[axis] = std::min(low[axis], centre);
        high[axis] = std::max(high[axis], centre);
      }
    }
    int axis = 0;
    for (int i = 1; i < 3; ++i) {
      if (high[i] - low[i] > high[axis] - low[axis])
        axis = i;
    }
    const auto middle = begin + (end - begin) / 2;
    std::stable_sort(leaves.begin() + begin, leaves.begin() + end, [axis](const Cut& a, const Cut& b) {
      return a.bounds.low[axis] + a.bounds.high[axis] < b.bounds.low[axis] + b.bounds.high[axis];
    });
    groups.push_back(node);
    node.left = build(begin, middle);
    node.right = build(middle, end);
    node.exactSafety = groups[node.left].exactSafety && groups[node.right].exactSafety;
    groups[index] = node;
    return index;
  }

  bool contains(const double* point, int index = 0) const
  {
    const auto& group = groups[index];
    if (!group.bounds.contains(point))
      return false;
    if (group.leaf < 0)
      return contains(point, group.left) || contains(point, group.right);
    const auto& leaf = leaves[group.leaf];
    Point local;
    leaf.matrix->MasterToLocal(point, local.data());
    return leaf.shape->Contains(local.data());
  }

  double outsideSafety(const double* point, double best, int index = 0) const
  {
    const auto& group = groups[index];
    if (group.exactSafety && group.bounds.lowerDistanceSquared(point) > best * best)
      return best;
    if (group.leaf < 0) {
      best = outsideSafety(point, best, group.left);
      return outsideSafety(point, best, group.right);
    }
    const auto& leaf = leaves[group.leaf];
    Point local;
    leaf.matrix->MasterToLocal(point, local.data());
    return std::min(best, leaf.shape->Safety(local.data(), false));
  }
};

IrisBoundedVacuum::IrisBoundedVacuum() = default;
IrisBoundedVacuum::~IrisBoundedVacuum() = default;

IrisBoundedVacuum::IrisBoundedVacuum(const TGeoCompositeShape& original)
  : TGeoCompositeShape("IRISBoundedVacuumShape", copySubtraction(original))
{
}

const IrisBoundedVacuum::Tree* IrisBoundedVacuum::cuts(const TGeoSubtraction& subtraction) const
{
  std::call_once(mBuildOnce, [&] {
    auto tree = std::make_unique<Tree>(subtraction);
    if (!tree->groups.empty()) {
      mTree = std::move(tree);
    }
  });
  return mTree.get();
}

Bool_t IrisBoundedVacuum::Contains(const Double_t* point) const
{
  const auto* node = dynamic_cast<const TGeoSubtraction*>(GetBoolNode());
  if (!node) {
    return TGeoCompositeShape::Contains(point);
  }
  Point borePoint, cutPoint;
  node->GetLeftMatrix()->MasterToLocal(point, borePoint.data());
  if (!node->GetLeftShape()->Contains(borePoint.data())) {
    return false;
  }
  const auto* tree = cuts(*node);
  if (!tree) {
    return TGeoCompositeShape::Contains(point);
  }
  node->GetRightMatrix()->MasterToLocal(point, cutPoint.data());
  return !tree->contains(cutPoint.data());
}

Double_t IrisBoundedVacuum::Safety(const Double_t* point, Bool_t inside) const
{
  const auto* node = dynamic_cast<const TGeoSubtraction*>(GetBoolNode());
  const auto* tree = node ? cuts(*node) : nullptr;
  if (!tree) {
    return TGeoCompositeShape::Safety(point, inside);
  }
  Point borePoint, cutPoint;
  node->GetLeftMatrix()->MasterToLocal(point, borePoint.data());
  node->GetRightMatrix()->MasterToLocal(point, cutPoint.data());
  const bool inBore = node->GetLeftShape()->Contains(borePoint.data());
  if (tree->contains(cutPoint.data())) {
    // Preserve the original Boolean's inside safety.
    return TGeoCompositeShape::Safety(point, inside);
  }
  if (inBore != inside) {
    return 0.;
  }
  const auto boreSafety = node->GetLeftShape()->Safety(borePoint.data(), inBore);
  return inBore ? tree->outsideSafety(cutPoint.data(), boreSafety) : boreSafety;
}

int IrisBoundedVacuum::CutCount() const
{
  const auto* node = dynamic_cast<const TGeoSubtraction*>(GetBoolNode());
  const auto* tree = node ? cuts(*node) : nullptr;
  return tree ? tree->leaves.size() : 0;
}
