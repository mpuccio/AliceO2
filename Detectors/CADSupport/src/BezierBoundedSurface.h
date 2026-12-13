// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".

#ifndef ALICEO2_CADSUPPORT_BEZIERBOUNDEDSURFACE_H_
#define ALICEO2_CADSUPPORT_BEZIERBOUNDEDSURFACE_H_

#include "BoundedSurface.h"
#include "CADSupport/O2BVHSurfaceSolid.h"
#include <span>
#include <type_traits>

namespace o2::cad::surface
{

/// A trimmed spline decomposed into Bézier spans. Positive weights preserve the
/// control hull bound in the rational case. Only display code emits triangles.
template <bool Rational>
class BezierSurfaceImpl final : public BoundedSurface
{
 public:
  bool initialize(const BVHBezierGrid& grid, bool reversed, const std::vector<Curve2D>& outer,
                  const std::vector<std::vector<Curve2D>>& holes, double joinTolerance,
                  std::span<const double> controlWeights = {})
  {
    mU = grid.degreeU;
    mV = grid.degreeV;
    mOrientation = reversed ? -1. : 1.;
    if (mU < 1 || mU > MaxDegree || mV < 1 || mV > MaxDegree ||
        !validKnots(grid.knotsU) || !validKnots(grid.knotsV) ||
        (outer.empty() && !holes.empty())) {
      return false;
    }
    mKnotsU = grid.knotsU;
    mKnotsV = grid.knotsV;
    const size_t nU = mKnotsU.size() - 1;
    const size_t nV = mKnotsV.size() - 1;
    if (grid.poles.size() != 3 * nU * nV * width()) {
      return false;
    }
    double weightScale = 1.;
    if constexpr (Rational) {
      if (controlWeights.empty() || controlWeights.size() != grid.poles.size() / 3 ||
          std::any_of(controlWeights.begin(), controlWeights.end(), [](double w) { return !std::isfinite(w) || w <= 0.; })) {
        return false;
      }
      weightScale = *std::max_element(controlWeights.begin(), controlWeights.end());
    } else if (!controlWeights.empty()) {
      return false;
    }
    size_t k = 0;
    for (size_t i = 0; i < nU; ++i) {
      for (size_t j = 0; j < nV; ++j) {
        Patch span;
        span.u0 = mKnotsU[i];
        span.u1 = mKnotsU[i + 1];
        span.v0 = mKnotsV[j];
        span.v1 = mKnotsV[j + 1];
        for (size_t p = 0; p < width(); ++p, k += 3) {
          span.poles[p] = {grid.poles[k], grid.poles[k + 1], grid.poles[k + 2]};
          if (!finite(span.poles[p])) {
            return false;
          }
          if constexpr (Rational) {
            span.controlWeights[p] = controlWeights[k / 3] / weightScale;
            if (span.controlWeights[p] < std::numeric_limits<double>::min()) {
              return false;
            }
          }
        }
        mSpans.push_back(span);
        // A finer hull is useful for both safety and ray rejection.
        const auto halves = split(span, true);
        for (const auto& half : halves) {
          const auto strips = split(half, true);
          for (const auto& strip : strips) {
            for (const auto& cell : split(strip, false)) {
              addCell(cell);
            }
          }
        }
      }
    }
    mTrimmed = !outer.empty();
    if (mTrimmed) {
      WireStatus status;
      auto metric = parametricMetricOf(*this);
      if (!mOuter.initialize(outer, WireRole::Outer, status, metric, joinTolerance)) {
        return false;
      }
      for (const auto& wire : holes) {
        if (!mInner.emplace_back().initialize(wire, WireRole::Inner, status, metric, joinTolerance)) {
          return false;
        }
      }
    }
    integrateVolume();
    return true;
  }

  void conservativeBounds(Vec3& lo, Vec3& hi) const override
  {
    for (const auto& cell : mCells) {
      include(lo, hi, cell.box.first);
      include(lo, hi, cell.box.second);
    }
  }

  void appendCoverBoxes(std::vector<CoverBox>& boxes) const override
  {
    for (const auto& cell : mCells) {
      boxes.push_back(cell.box);
    }
  }

  bool containsPointOnSurface(const Vec3& point) const override
  {
    constexpr double tolerance = 2. * kTolerance;
    return safetySq(point) <= tolerance * tolerance && closest(point).second <= tolerance * tolerance;
  }

  void appendIntersections(const Vec3& origin, const Vec3& direction, double minDistance,
                           double maxDistance, std::vector<RayHit>& hits) const override
  {
    const Vec3 a = normalized(cross(direction, std::abs(direction.zCoord) < 0.8 ? Vec3{0., 0., 1.} : Vec3{1., 0., 0.}));
    const Vec3 b = cross(direction, a);
    const Ray ray{origin, direction, a, b, minDistance, maxDistance};
    const size_t start = hits.size();
    for (const auto& cell : mCells) {
      if (intersectsBox(ray, cell.box)) {
        search(cell.patch, ray, 0, start, hits);
      }
    }
  }

  /// A conservative lower bound from a union of control hull enclosures.
  double safetySq(const Vec3& point) const override
  {
    double best = std::numeric_limits<double>::infinity();
    for (const auto& cell : mCells) {
      const double box = boxGapSq(point, cell.box);
      if (box >= best) {
        continue;
      }
      const double h = dot(point, cell.normal);
      const double normalGap = std::max({0., cell.minProjection - h, h - cell.maxProjection});
      best = std::min(best, std::max(box, normalGap * normalGap));
    }
    return best;
  }

  double distanceSqToPatch(const Vec3& point) const override { return closest(point).second; }
  Vec3 normalAt(const Vec3& point) const override { return normalized(closest(point).first); }

  Vec3 pointAt(const Vec2& where) const
  {
    const auto& patch = getSpan(where);
    return evaluate(patch, std::clamp((where.uCoord - patch.u0) / (patch.u1 - patch.u0), 0., 1.),
                    std::clamp((where.vCoord - patch.v0) / (patch.v1 - patch.v0), 0., 1.)).p;
  }

  void parametricMetric(const Vec2& uv, double& uu, double& uvTerm, double& vv) const override
  {
    const auto& span = getSpan(uv);
    const auto jet = evaluate(span, (uv.uCoord - span.u0) / (span.u1 - span.u0),
                              (uv.vCoord - span.v0) / (span.v1 - span.v0));
    const Vec3 u = jet.u * (1. / (span.u1 - span.u0));
    const Vec3 v = jet.v * (1. / (span.v1 - span.v0));
    uu = dot(u, u);
    uvTerm = dot(u, v);
    vv = dot(v, v);
  }

  double capacityContribution() const override { return mVolume; }
  bool capacityIsExact() const override { return false; }

  void appendDisplayMesh(std::vector<Vec3>& vertices, std::vector<std::array<int, 3>>& triangles) const override
  {
    constexpr int n = 3;
    for (const auto& cell : mCells) {
      const auto& patch = cell.patch;
      const int first = static_cast<int>(vertices.size());
      for (int i = 0; i <= n; ++i) {
        for (int j = 0; j <= n; ++j) {
          vertices.push_back(evaluate(patch, static_cast<double>(i) / n, static_cast<double>(j) / n).p);
        }
      }
      for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
          const auto where = toFace(patch, (i + 0.5) / n, (j + 0.5) / n);
          if (!inTrim(where)) {
            continue;
          }
          const int a = first + i * (n + 1) + j;
          const int b = a + n + 1;
          if (mOrientation > 0.) {
            triangles.push_back({a, b, b + 1});
            triangles.push_back({a, b + 1, a + 1});
          } else {
            triangles.push_back({a, b + 1, b});
            triangles.push_back({a, a + 1, b + 1});
          }
        }
      }
    }
  }

  void appendDirectedEdges(std::vector<std::pair<Vec3, Vec3>>& edges) const override
  {
    const auto append = [&](std::vector<Vec2> loop) {
      if (mOrientation < 0.) {
        std::reverse(loop.begin(), loop.end());
      }
      for (size_t i = 1; i < loop.size(); ++i) {
        edges.emplace_back(pointAt(loop[i - 1]), pointAt(loop[i]));
      }
    };
    if (!mTrimmed) {
      std::vector<Vec2> rim;
      for (int side = 0; side < 4; ++side) {
        for (int i = 0; i < 32; ++i) {
          const double t = i / 32.;
          constexpr std::array<Vec2, 4> corners{{{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}}};
          const Vec2 a = corners[side];
          const Vec2 b = corners[(side + 1) % 4];
          rim.push_back({a.uCoord + t * (b.uCoord - a.uCoord), a.vCoord + t * (b.vCoord - a.vCoord)});
        }
      }
      rim.push_back(rim.front());
      append(std::move(rim));
    } else {
      append(mOuter.sampledBoundary());
      for (const auto& hole : mInner) {
        append(hole.sampledBoundary());
      }
    }
  }

  bool sampleTrimCurve(size_t index, std::vector<Vec3>& samples) const override
  {
    samples.clear();
    const size_t source = index;
    const Curve2D* curve = [&]() -> const Curve2D* {
      if (!mTrimmed) {
        return nullptr;
      }
      if (index < mOuter.curves.size()) {
        return &mOuter.curves[mOuter.storedIndexOfSource(static_cast<int>(index))];
      }
      index -= mOuter.curves.size();
      for (const auto& hole : mInner) {
        if (index < hole.curves.size()) {
          return &hole.curves[hole.storedIndexOfSource(static_cast<int>(index))];
        }
        index -= hole.curves.size();
      }
      return nullptr;
    }();
    if (!curve || source >= boundaryEdges().size()) {
      return false;
    }
    for (int i = 0; i <= 64; ++i) {
      samples.push_back(pointAt(curve->pointAt(i / 64.)));
    }
    return true;
  }

 private:
  static constexpr int MaxDegree = 5;
  static constexpr int MaxSide = MaxDegree + 1;

  struct NoWeights {
  };
  struct Patch {
    std::array<Vec3, MaxSide * MaxSide> poles{};
    double u0 = 0., u1 = 1., v0 = 0., v1 = 1.;
    [[no_unique_address]] std::conditional_t<Rational, std::array<double, MaxSide * MaxSide>, NoWeights> controlWeights{};
  };
  struct Cell {
    Patch patch;
    CoverBox box;
    Vec3 normal;
    double minProjection = 0., maxProjection = 0.;
  };
  struct Jet {
    Vec3 p, u, v;
  };
  struct Ray {
    Vec3 origin, direction, first, second;
    double from, to;
  };

  int mU = 0, mV = 0;
  double mOrientation = 1., mVolume = 0.;
  std::vector<double> mKnotsU, mKnotsV;
  std::vector<Patch> mSpans;
  std::vector<Cell> mCells;
  CurveWire mOuter;
  std::vector<CurveWire> mInner;
  bool mTrimmed = false;

  size_t width() const { return (mU + 1) * (mV + 1); }
  size_t index(int u, int v) const { return u * (mV + 1) + v; }

  static bool validKnots(const std::vector<double>& knots)
  {
    return knots.size() >= 2 && knots.front() == 0. && knots.back() == 1. &&
           std::adjacent_find(knots.begin(), knots.end(), [](double a, double b) { return !(a < b); }) == knots.end();
  }

  const Patch& getSpan(const Vec2& where) const
  {
    const auto find = [](const std::vector<double>& knots, double t) {
      const auto it = std::upper_bound(knots.begin(), knots.end(), std::clamp(t, 0., 1.));
      return std::min(static_cast<size_t>(it - knots.begin() - 1), knots.size() - 2);
    };
    return mSpans[find(mKnotsU, where.uCoord) * (mKnotsV.size() - 1) + find(mKnotsV, where.vCoord)];
  }

  static Vec2 toFace(const Patch& patch, double u, double v)
  {
    return {patch.u0 + u * (patch.u1 - patch.u0), patch.v0 + v * (patch.v1 - patch.v0)};
  }

  bool inTrim(const Vec2& where, bool* edge = nullptr) const
  {
    if (mTrimmed) {
      return curveTrimContains(mOuter, mInner, where, edge, parametricMetricOf(*this));
    }
    if (edge) {
      *edge = std::min({where.uCoord, 1. - where.uCoord, where.vCoord, 1. - where.vCoord}) < 1.e-8;
    }
    return true;
  }

  static std::array<double, MaxSide> weights(int degree, double t)
  {
    std::array<double, MaxSide> values{};
    values[0] = 1.;
    for (int d = 1; d <= degree; ++d) {
      for (int i = d; i > 0; --i) {
        values[i] = values[i - 1] * t + values[i] * (1. - t);
      }
      values[0] *= 1. - t;
    }
    return values;
  }

  Jet evaluate(const Patch& p, double u, double v) const
  {
    const auto wu = weights(mU, u);
    const auto wv = weights(mV, v);
    const auto du = weights(mU - 1, u);
    const auto dv = weights(mV - 1, v);
    Jet result;
    if constexpr (Rational) {
      // Evaluate the homogeneous numerator and denominator, then differentiate
      // their quotient. The normal uses the resulting Cartesian tangents.
      double w = 0., wU = 0., wV = 0.;
      for (int i = 0; i <= mU; ++i) {
        for (int j = 0; j <= mV; ++j) {
          const size_t id = index(i, j);
          const double weight = p.controlWeights[id];
          const Vec3 q = p.poles[id] * weight;
          const double basis = wu[i] * wv[j];
          w += weight * basis;
          result.p = result.p + q * basis;
          if (i < mU) {
            const size_t next = index(i + 1, j);
            const double dw = p.controlWeights[next] - weight;
            const double derivative = mU * du[i] * wv[j];
            wU += dw * derivative;
            result.u = result.u + (p.poles[next] * p.controlWeights[next] - q) * derivative;
          }
          if (j < mV) {
            const size_t next = index(i, j + 1);
            const double dw = p.controlWeights[next] - weight;
            const double derivative = mV * wu[i] * dv[j];
            wV += dw * derivative;
            result.v = result.v + (p.poles[next] * p.controlWeights[next] - q) * derivative;
          }
        }
      }
      const double inverseWeight = 1. / w;
      result.p = result.p * inverseWeight;
      result.u = (result.u - result.p * wU) * inverseWeight;
      result.v = (result.v - result.p * wV) * inverseWeight;
    } else {
      for (int i = 0; i <= mU; ++i) {
        for (int j = 0; j <= mV; ++j) {
          const Vec3& q = p.poles[index(i, j)];
          result.p = result.p + q * (wu[i] * wv[j]);
          if (i < mU) {
            result.u = result.u + (p.poles[index(i + 1, j)] - q) * (mU * du[i] * wv[j]);
          }
          if (j < mV) {
            result.v = result.v + (p.poles[index(i, j + 1)] - q) * (mV * wu[i] * dv[j]);
          }
        }
      }
    }
    return result;
  }

  std::array<Patch, 2> split(const Patch& parent, bool alongU) const
  {
    // De Casteljau writes every active pole in both children. Build them in
    // the return array so the recursive search never copies either control net.
    std::array<Patch, 2> children;
    auto& a = children[0];
    auto& b = children[1];
    a.u0 = b.u0 = parent.u0;
    a.u1 = b.u1 = parent.u1;
    a.v0 = b.v0 = parent.v0;
    a.v1 = b.v1 = parent.v1;
    if (alongU) {
      a.u1 = b.u0 = (parent.u0 + parent.u1) / 2.;
    } else {
      a.v1 = b.v0 = (parent.v0 + parent.v1) / 2.;
    }
    const int degree = alongU ? mU : mV;
    const int outer = alongU ? mV : mU;
    const int alongStride = alongU ? mV + 1 : 1;
    const int acrossStride = alongU ? 1 : mV + 1;
    // Give the compiler the fixed loop bounds for the degree-five CAD spans.
    if (degree == MaxDegree) {
      splitControlNet<MaxDegree>(parent, a, b, degree, outer, alongStride, acrossStride);
    } else {
      splitControlNet(parent, a, b, degree, outer, alongStride, acrossStride);
    }
    return children;
  }

  template <int FixedDegree = 0>
  static void splitControlNet(const Patch& parent, Patch& a, Patch& b, int degree, int outer,
                              int alongStride, int acrossStride)
  {
    const int lineDegree = FixedDegree == 0 ? degree : FixedDegree;
    for (int j = 0; j <= outer; ++j) {
      const int first = j * acrossStride;
      const auto key = [&](int i) { return first + i * alongStride; };
      std::array<Vec3, MaxSide> points{};
      std::array<double, MaxSide> controlWeights{};
      for (int i = 0; i <= lineDegree; ++i) {
        points[i] = parent.poles[key(i)];
        if constexpr (Rational) {
          controlWeights[i] = parent.controlWeights[key(i)];
        }
      }
      for (int level = 0; level <= lineDegree; ++level) {
        a.poles[key(level)] = points[0];
        b.poles[key(lineDegree - level)] = points[lineDegree - level];
        if constexpr (Rational) {
          a.controlWeights[key(level)] = controlWeights[0];
          b.controlWeights[key(lineDegree - level)] = controlWeights[lineDegree - level];
        }
        for (int i = 0; i < lineDegree - level; ++i) {
          if constexpr (Rational) {
            // De Casteljau averages weighted coordinates and weights together.
            const double sum = controlWeights[i] + controlWeights[i + 1];
            points[i] = points[i] * (controlWeights[i] / sum) + points[i + 1] * (controlWeights[i + 1] / sum);
            controlWeights[i] = 0.5 * sum;
          } else {
            points[i] = (points[i] + points[i + 1]) * 0.5;
          }
        }
      }
    }
  }

  static void include(Vec3& lo, Vec3& hi, const Vec3& p)
  {
    lo = {std::min(lo.xCoord, p.xCoord), std::min(lo.yCoord, p.yCoord), std::min(lo.zCoord, p.zCoord)};
    hi = {std::max(hi.xCoord, p.xCoord), std::max(hi.yCoord, p.yCoord), std::max(hi.zCoord, p.zCoord)};
  }

  void addCell(const Patch& p)
  {
    constexpr double big = std::numeric_limits<double>::max();
    Cell cell{p, {{big, big, big}, {-big, -big, -big}}, {}, big, -big};
    const auto jet = evaluate(p, 0.5, 0.5);
    cell.normal = normalized(cross(jet.u, jet.v));
    for (size_t k = 0; k < width(); ++k) {
      include(cell.box.first, cell.box.second, p.poles[k]);
      const double value = dot(cell.normal, p.poles[k]);
      cell.minProjection = std::min(cell.minProjection, value);
      cell.maxProjection = std::max(cell.maxProjection, value);
    }
    cell.minProjection -= kTolerance;
    cell.maxProjection += kTolerance;
    mCells.push_back(cell);
  }

  static double boxGapSq(const Vec3& point, const CoverBox& box)
  {
    double result = 0.;
    for (int axis = 0; axis < 3; ++axis) {
      const double v = component(point, axis);
      const double gap = std::max({component(box.first, axis) - v - kTolerance, 0.,
                                   v - component(box.second, axis) - kTolerance});
      result += gap * gap;
    }
    return result;
  }

  static bool intersectsBox(const Ray& ray, const CoverBox& box)
  {
    double min = ray.from;
    double max = ray.to;
    for (int axis = 0; axis < 3; ++axis) {
      const double p = component(ray.origin, axis);
      const double d = component(ray.direction, axis);
      const double a = component(box.first, axis) - p - kTolerance;
      const double b = component(box.second, axis) - p + kTolerance;
      if (std::abs(d) < 1.e-15) {
        if (a > 0. || b < 0.) {
          return false;
        }
      } else {
        min = std::max(min, std::min(a / d, b / d));
        max = std::min(max, std::max(a / d, b / d));
        if (min > max) {
          return false;
        }
      }
    }
    return true;
  }

  void search(const Patch& p, const Ray& ray, int depth, size_t start, std::vector<RayHit>& hits) const
  {
    constexpr double big = std::numeric_limits<double>::max();
    // A Bézier patch is contained in its control hull after any linear projection.
    double xMin = big, xMax = -big, yMin = big, yMax = -big, tMin = big, tMax = -big;
    for (size_t k = 0; k < width(); ++k) {
      const Vec3 delta = p.poles[k] - ray.origin;
      const double x = dot(ray.first, delta);
      const double y = dot(ray.second, delta);
      const double t = dot(ray.direction, delta);
      xMin = std::min(xMin, x);
      xMax = std::max(xMax, x);
      yMin = std::min(yMin, y);
      yMax = std::max(yMax, y);
      tMin = std::min(tMin, t);
      tMax = std::max(tMax, t);
    }
    constexpr double eps = 1.e-11;
    if (xMin > eps || xMax < -eps || yMin > eps || yMax < -eps || tMax < ray.from - eps || tMin > ray.to + eps) {
      return;
    }
    // A ray lying in the patch surface is a tangential contact.
    if (std::min(xMax - xMin, yMax - yMin) < eps && depth == 0) {
      return;
    }
    if (depth >= 10 && polish(p, ray, start, hits)) {
      return;
    }
    if (depth < 17) {
      for (const auto& child : split(p, depth % 2 == 0)) {
        search(child, ray, depth + 1, start, hits);
      }
    }
  }

  bool polish(const Patch& p, const Ray& ray, size_t start, std::vector<RayHit>& hits) const
  {
    double u = 0.5, v = 0.5;
    for (int iteration = 0; iteration < 8; ++iteration) {
      const auto jet = evaluate(p, u, v);
      const Vec3 delta = jet.p - ray.origin;
      const double x = dot(ray.first, delta);
      const double y = dot(ray.second, delta);
      if (x * x + y * y < 1.e-22) {
        if (u < -1.e-7 || u > 1. + 1.e-7 || v < -1.e-7 || v > 1. + 1.e-7) {
          return false;
        }
        const double t = dot(delta, ray.direction);
        bool edge = false;
        const Vec3 normal = normalized(cross(jet.u, jet.v)) * mOrientation;
        if (t >= ray.from && t <= ray.to && std::abs(dot(normal, ray.direction)) > 1.e-10 &&
            inTrim(toFace(p, u, v), &edge)) {
          auto duplicate = std::find_if(hits.begin() + start, hits.end(),
                                        [t](const RayHit& h) { return std::abs(h.distance - t) < 1.e-9; });
          if (duplicate == hits.end()) {
            hits.push_back({t, normal, edge});
          }
        }
        return true;
      }
      const double xu = dot(ray.first, jet.u);
      const double xv = dot(ray.first, jet.v);
      const double yu = dot(ray.second, jet.u);
      const double yv = dot(ray.second, jet.v);
      const double det = xu * yv - xv * yu;
      if (std::abs(det) < 1.e-26) {
        return false;
      }
      u -= (x * yv - y * xv) / det;
      v -= (y * xu - x * yu) / det;
      if (u < -0.25 || u > 1.25 || v < -0.25 || v > 1.25) {
        return false;
      }
    }
    return false;
  }

  std::pair<Vec3, double> closest(const Vec3& point) const
  {
    double best = std::numeric_limits<double>::infinity();
    Vec3 normal{};
    for (const auto& cell : mCells) {
      if (boxGapSq(point, cell.box) > best) {
        continue;
      }
      const auto& p = cell.patch;
      double u = .5, v = .5;
      for (int iteration = 0; iteration < 8; ++iteration) {
        const auto jet = evaluate(p, u, v);
        const Vec3 delta = point - jet.p;
        const double sq = normSq(delta);
        if (sq < best && inTrim(toFace(p, u, v))) {
          best = sq;
          normal = cross(jet.u, jet.v) * mOrientation;
        }
        const double a = normSq(jet.u);
        const double b = dot(jet.u, jet.v);
        const double c = normSq(jet.v);
        const double det = a * c - b * b;
        if (det < 1.e-26) {
          break;
        }
        const double x = dot(delta, jet.u);
        const double y = dot(delta, jet.v);
        const double nextU = std::clamp(u + (c * x - b * y) / det, 0., 1.);
        const double nextV = std::clamp(v + (a * y - b * x) / det, 0., 1.);
        if (std::abs(u - nextU) + std::abs(v - nextV) < 1.e-10) {
          break;
        }
        u = nextU;
        v = nextV;
      }
    }
    return {normal, best};
  }

  double volumeFlux(const Patch& patch, double u, double v) const
  {
    const auto jet = evaluate(patch, u, v);
    return mOrientation * dot(jet.p, cross(jet.u, jet.v)) / 3.;
  }

  void integrateVolume()
  {
    constexpr std::array<double, 8> x{.0198550717512319, .1016667612931866, .2372337950418355, .4082826787521751,
                                       .5917173212478249, .7627662049581645, .8983332387068134, .9801449282487681};
    constexpr std::array<double, 8> w{.0506142681451881, .1111905172266872, .1568533229389437, .181341891689181,
                                       .181341891689181, .1568533229389437, .1111905172266872, .0506142681451881};
    if (mTrimmed) {
      // Green's theorem integrates the actual trim loops, including holes.
      // F(u,v) is the u-antiderivative of the signed volume flux, summed
      // over the full and partial Bezier spans at v.
      const auto primitive = [&](double u, double v) {
        u = std::clamp(u, 0., 1.);
        v = std::clamp(v, 0., 1.);
        const auto row = static_cast<std::size_t>(&getSpan({0., v}) - mSpans.data());
        const auto vSpans = mKnotsV.size() - 1;
        double flux = 0.;
        for (std::size_t i = 0; i + 1 < mKnotsU.size() && mKnotsU[i] < u; ++i) {
          const auto& patch = mSpans[i * vSpans + row];
          const double fraction = (std::min(u, patch.u1) - patch.u0) / (patch.u1 - patch.u0);
          const double vWidth = patch.v1 - patch.v0;
          const double localV = (v - patch.v0) / vWidth;
          // Local span derivatives already carry the area Jacobian. Only
          // the conversion from local V back to face V remains after the U integral.
          for (std::size_t node = 0; node < x.size(); ++node) {
            flux += w[node] * (fraction / vWidth) * volumeFlux(patch, x[node] * fraction, localV);
          }
        }
        return flux;
      };
      mVolume = integrateOverCurveTrimByParts(mOuter, mInner, primitive, {1.e-11, mKnotsU, mKnotsV});
      return;
    }

    // Within a span derivatives are with respect to local coordinates, so the
    // Jacobian of the span's domain is already included in their cross product.
    for (const auto& p : mSpans) {
      for (size_t i = 0; i < x.size(); ++i) {
        for (size_t j = 0; j < x.size(); ++j) {
          mVolume += volumeFlux(p, x[i], x[j]) * w[i] * w[j];
        }
      }
    }
  }
};

using BezierBoundedSurface = BezierSurfaceImpl<false>;
using RationalBezierBoundedSurface = BezierSurfaceImpl<true>;

} // namespace o2::cad::surface

#endif
