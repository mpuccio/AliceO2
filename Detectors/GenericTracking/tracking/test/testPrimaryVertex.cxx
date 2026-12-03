// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#define BOOST_TEST_MODULE GTrkPrimaryVertex
#define BOOST_TEST_DYN_LINK
#include "GenericTracking/Tracking/PrimaryVertexProjection.h"

#include "UniformMaterial.h"

#include <boost/test/unit_test.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <numeric>

using namespace o2::gtrk;

namespace
{
void addCollision(std::vector<PrimaryVertexTrack>& tracks, Vec3F point, std::int32_t count, TimeEstPS time)
{
  for (std::int32_t i = 0; i < count; ++i) {
    const auto cosPhi = std::cos(static_cast<Scalar>(i));
    const auto sinPhi = std::sin(static_cast<Scalar>(i));
    const Scalar cotTheta = 0.6F - 0.1F * static_cast<Scalar>(i);
    tracks.push_back({time, -sinPhi * point[0] + cosPhi * point[1],
                      point[2] - (cosPhi * point[0] + sinPhi * point[1]) * cotTheta,
                      1.e-5F, 4.e-5F, 5.e-6F, cosPhi, sinPhi, cotTheta});
  }
}

void checkSupport(const std::vector<PrimaryVertexTrack>& tracks, const std::vector<PrimaryVertex>& vertices, const std::vector<std::uint32_t>& owners)
{
  BOOST_REQUIRE_EQUAL(tracks.size(), owners.size());
  std::vector<std::uint32_t> counts(vertices.size());
  std::vector<TimeEstPS> intersections(vertices.size(), {0U, std::numeric_limits<std::uint32_t>::max()});
  for (std::size_t i = 0; i < tracks.size(); ++i) {
    if (owners[i] != kNoPrimaryVertex) {
      BOOST_REQUIRE_LT(owners[i], vertices.size());
      auto& intersection = intersections[owners[i]];
      BOOST_REQUIRE(intersection.isCompatible(tracks[i].time));
      intersection += tracks[i].time;
      ++counts[owners[i]];
    }
  }
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    BOOST_CHECK_EQUAL(vertices[i].contributors, counts[i]);
    BOOST_CHECK_EQUAL(vertices[i].time.start, intersections[i].start);
    BOOST_CHECK_EQUAL(vertices[i].time.width, intersections[i].width);
    BOOST_CHECK(primary_vertex::contains(vertices[i].time, static_cast<std::uint32_t>(psOfBC(vertices[i].bc))));
    BOOST_CHECK_LE(vertices[i].weight, static_cast<Scalar>(vertices[i].contributors));
  }
}
} // namespace

BOOST_AUTO_TEST_CASE(projectInwardToOffsetBeamLine)
{
  const Scalar origin[3] = {2.F, 0.F, 0.F};
  const auto from = radialPlane(origin, 0.F, 1.F);
  BoundTrackState state;
  state.par[kLoc0] = 0.003F;
  state.par[kLoc1] = 2.5F;
  state.par[kTheta] = std::atan2(1.F, 0.25F);
  state.par[kQOverP] = 1.F;
  for (std::int32_t i = 0; i < kNBoundParams; ++i) {
    state.variance(i) = 1.e-4F;
  }
  const Propagator prop{.bzKiloGauss = 0.F};
  const PrimaryVertexBeam beam{.x = 0.08F, .y = -0.04F, .sigmaX = 0.01F, .sigmaY = 0.01F};
  const TimeEstPS time{.start = 2'700'000'000U, .width = 35U};
  const auto at = projectPrimaryVertexTrack(prop, UniformMaterial{}, from, state, time, beam);
  BOOST_CHECK_SMALL(at.d0 - 0.043F, 1.e-6F);
  BOOST_CHECK_SMALL(at.z - 2.02F, 1.e-6F);
  BOOST_CHECK_GT(at.varianceD, state.variance(kLoc0));
  BOOST_CHECK_GT(at.varianceZ, state.variance(kLoc1));
  BOOST_CHECK_EQUAL(at.time.start, time.start);
  BOOST_CHECK_EQUAL(at.time.width, time.width);
  const auto inMaterial = projectPrimaryVertexTrack(prop, UniformMaterial{.x2X0PerCm = 0.01F}, from, state, time, beam);
  BOOST_CHECK_GT(inMaterial.varianceD, at.varianceD);
  BOOST_CHECK_GT(inMaterial.varianceZ, at.varianceZ);
}

BOOST_AUTO_TEST_CASE(spatialFitAndBoxIntersection)
{
  const PrimaryVertexBeam beam{.x = 0.08F, .y = -0.04F, .sigmaX = 0.01F, .sigmaY = 0.01F};
  const Vec3F relative{0.003F, -0.002F, -2.30F};
  std::vector<PrimaryVertexTrack> tracks;
  constexpr auto base = static_cast<std::uint32_t>(psOfBC(110'000)) - 20U;
  addCollision(tracks, relative, 12, {.start = base, .width = 49});
  tracks[0].time = {.start = base + 9, .width = 38};
  tracks[3].time = {.start = base + 14, .width = 41};
  tracks.push_back({}); // invalid time and covariance
  tracks.push_back(tracks.front());
  tracks.back().d0 += 0.5F; // displaced track

  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, beam, 2, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 1);
  BOOST_CHECK_SMALL(vertices.front().position[0] - beam.x - relative[0], 1.e-4F);
  BOOST_CHECK_SMALL(vertices.front().position[1] - beam.y - relative[1], 1.e-4F);
  BOOST_CHECK_SMALL(vertices.front().position[2] - relative[2], 1.e-4F);
  BOOST_CHECK_GT(vertices.front().covariance[0], 0.F);
  BOOST_CHECK_GT(vertices.front().covariance[2], 0.F);
  BOOST_CHECK_GT(vertices.front().covariance[5], 0.F);
  BOOST_CHECK_EQUAL(vertices.front().time.start, base + 14);
  BOOST_CHECK_EQUAL(vertices.front().time.width, 33U);
  BOOST_CHECK_EQUAL(vertices.front().contributors, 12U);
  BOOST_CHECK_EQUAL(owners[12], kNoPrimaryVertex);
  BOOST_CHECK_EQUAL(owners[13], kNoPrimaryVertex);
  checkSupport(tracks, vertices, owners);
}

BOOST_AUTO_TEST_CASE(disjointTouchingBoxesAndDistinctZ)
{
  std::vector<PrimaryVertexTrack> tracks;
  const Vec3F point{0.F, 0.F, 0.05F};
  constexpr auto t0 = static_cast<std::uint32_t>(psOfBC(100));
  constexpr auto t1 = static_cast<std::uint32_t>(psOfBC(101));
  constexpr auto t2 = static_cast<std::uint32_t>(psOfBC(102));
  // These boxes overlap in ps in the gap between the two nominal BCs.
  addCollision(tracks, point, 5, {.start = t0, .width = t1 - t0});
  addCollision(tracks, point, 7, {.start = t1 - 2, .width = t2 - t1 + 2});
  addCollision(tracks, {0.F, 0.F, -0.20F}, 6, {.start = t0, .width = t2 - t0});
  // A broad track can vote for either time but can contribute only once.
  addCollision(tracks, point, 1, {.start = t0 - 10, .width = t2 - t0 + 15});
  // A peak whose boxes miss every BC has no time support.
  addCollision(tracks, {0.F, 0.F, 1.F}, 5, {.start = t0 + 1, .width = 15});

  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 3);
  BOOST_CHECK_SMALL(vertices[0].position[2] + 0.20F, 1.e-5F);
  BOOST_CHECK_SMALL(vertices[1].position[2] - 0.05F, 1.e-5F);
  BOOST_CHECK_SMALL(vertices[2].position[2] - 0.05F, 1.e-5F);
  for (unsigned i = 0; i < 5; ++i) {
    BOOST_CHECK_EQUAL(owners[i], 1U);
  }
  for (unsigned i = 5; i < 12; ++i) {
    BOOST_CHECK_EQUAL(owners[i], 2U);
  }
  for (unsigned i = 19; i < tracks.size(); ++i) {
    BOOST_CHECK_EQUAL(owners[i], kNoPrimaryVertex);
  }
  checkSupport(tracks, vertices, owners);

  const auto expected = vertices;
  const auto expectedOwners = owners;
  findPrimaryVertices(tracks, {}, 4, vertices, owners, vertexTimes);
  BOOST_TEST(owners == expectedOwners, boost::test_tools::per_element());
  BOOST_REQUIRE_EQUAL(vertices.size(), expected.size());
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    BOOST_TEST(vertices[i].position == expected[i].position, boost::test_tools::per_element());
    BOOST_CHECK_EQUAL(vertices[i].time.start, expected[i].time.start);
    BOOST_CHECK_EQUAL(vertices[i].time.width, expected[i].time.width);
  }

  findPrimaryVertices({}, {}, 1, vertices, owners, vertexTimes);
  BOOST_CHECK(vertices.empty());
  BOOST_CHECK(owners.empty());
}

BOOST_AUTO_TEST_CASE(pairwiseOverlapDoesNotCreateACommonTime)
{
  const Vec3F point{0.F, 0.F, 0.2F};
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, point, 1, frameBox(100, 102, 0));
  addCollision(tracks, point, 1, frameBox(101, 103, 0));
  addCollision(tracks, point, 1, frameBox(102, 104, 0));
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 2, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 1);
  BOOST_CHECK_EQUAL(vertices.front().contributors, 2U);
  checkSupport(tracks, vertices, owners);
}

BOOST_AUTO_TEST_CASE(WideTracksDoNotFormASecondVertex)
{
  // Tracks of millimetre z resolution, compatible with the collision but
  // measured beyond its fit window, seed a candidate of their own.
  constexpr auto t0 = static_cast<std::uint32_t>(psOfBC(100));
  const TimeEstPS box{.start = t0 - 10U, .width = 20U};
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, 0.F}, 50, box);
  addCollision(tracks, {0.F, 0.F, 0.6F}, 40, box);
  for (std::size_t i = 50; i < tracks.size(); ++i) {
    tracks[i].varianceZ = 0.3F * 0.3F;
  }
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 1);
  BOOST_CHECK_SMALL(vertices.front().position[2], 1.e-4F);
  BOOST_CHECK_GE(vertices.front().contributors, 50U);
  checkSupport(tracks, vertices, owners);
}

BOOST_AUTO_TEST_CASE(EarlyCollisionKeepsItsTimedTracks)
{
  // A collision 300 ps before BC 100: its silicon frame starts at the BC,
  // its TOF boxes end at their hits, before it.
  constexpr auto bc = static_cast<std::uint32_t>(psOfBC(100));
  constexpr auto width = static_cast<std::uint32_t>(psOfBC(1));
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, 0.1F}, 6, frameBox(100, 110, 0));
  addCollision(tracks, {0.F, 0.F, 0.1F}, 4, {.start = bc - 300U - width, .width = width});
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes);
  for (const auto& vertex : vertices) {
    BOOST_CHECK_LT(vertex.contributors, tracks.size());
  }
  findPrimaryVertices(tracks, {.sigmaTimePS = 200.F}, 1, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 1);
  BOOST_CHECK_EQUAL(vertices.front().contributors, tracks.size());
  BOOST_CHECK_EQUAL(vertices.front().bc, 100U);
}

BOOST_AUTO_TEST_CASE(AmbiguousTrackGoesToTheLargerVertex)
{
  // A track of half-millimetre z resolution between two collisions 1 mm
  // apart, a little closer to the smaller one.
  const auto box = frameBox(100, 101, 0);
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, 0.F}, 30, box);
  addCollision(tracks, {0.F, 0.F, 0.1F}, 3, box);
  addCollision(tracks, {0.F, 0.F, 0.06F}, 1, box);
  tracks.back().varianceZ = 0.05F * 0.05F;
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 2);
  const auto larger = vertices[0].contributors > vertices[1].contributors ? 0U : 1U;
  BOOST_CHECK_SMALL(vertices[larger].position[2], 1.e-3F);
  BOOST_CHECK_EQUAL(owners.back(), larger);
  checkSupport(tracks, vertices, owners);
}

BOOST_AUTO_TEST_CASE(SameZCollisionsInAdjacentBCsStayApart)
{
  std::vector<PrimaryVertexTrack> tracks;
  const auto early = frameBox(100, 101, 0);
  const auto late = frameBox(101, 102, 0);
  addCollision(tracks, {0.F, 0.F, 0.01F}, 8, early);
  addCollision(tracks, {0.F, 0.F, 0.13F}, 9, early);
  addCollision(tracks, {0.F, 0.F, 0.01F}, 5, late);
  addCollision(tracks, {0.F, 0.F, 0.01F}, 1, frameBox(100, 102, 0));

  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 4, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 3);
  checkSupport(tracks, vertices, owners);
  BOOST_CHECK_SMALL(vertices[0].position[2] - 0.01F, 1.e-5F);
  BOOST_CHECK_SMALL(vertices[1].position[2] - 0.13F, 1.e-5F);
  BOOST_CHECK_SMALL(vertices[2].position[2] - 0.01F, 1.e-5F);
}

BOOST_AUTO_TEST_CASE(VertexTimeUsesIntervalWeightedMassHypotheses)
{
  const auto bc = static_cast<std::uint32_t>(psOfBC(15000));
  const auto epoch = static_cast<double>(bc);
  const TimeEstPS box{.start = bc, .width = 1U};
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, 0.012F}, 4, box);
  std::vector<PrimaryVertexTrackTime> times(tracks.size());
  for (std::size_t i = 0; i < 2U; ++i) {
    times[i].hypotheses[0] = {.timePS = epoch + 400., .sigmaPS = 25.F, .weight = 0.05F};
    times[i].hypotheses[1] = {.timePS = epoch + 80. + 20. * static_cast<double>(i), .sigmaPS = 25.F, .weight = 1.F};
  }
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  PrimaryVertexFitReport report;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes, {.trackTimes = times}, &report);
  BOOST_REQUIRE_EQUAL(vertexTimes.size(), 1U);
  const auto result = vertexTimes.front();
  BOOST_CHECK(result.valid());
  BOOST_CHECK_EQUAL(result.contributors, 2U);
  BOOST_CHECK_EQUAL(result.nominalBC, 15000);
  BOOST_CHECK_SMALL(result.timePS - epoch - 90., 0.05);
  BOOST_CHECK_GT(result.sigmaPS, 25. / std::sqrt(2.));

  for (std::size_t i = 0; i < 2U; ++i) {
    times[i].hypotheses[0].weight = 1.F;
  }
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes, {.trackTimes = times}, &report);
  BOOST_REQUIRE_EQUAL(vertexTimes.size(), 1U);
  BOOST_CHECK(!vertexTimes.front().valid());
  BOOST_CHECK_EQUAL(vertices.front().contributors, 4U);
}

BOOST_AUTO_TEST_CASE(TrackTimeResolvesAnAmbiguousSpatialAssignment)
{
  const auto bc = static_cast<std::uint32_t>(psOfBC(100));
  const auto epoch = static_cast<double>(bc);
  const TimeEstPS box{.start = bc, .width = 1U};
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, -0.06F}, 6, box);
  addCollision(tracks, {0.F, 0.F, 0.06F}, 6, box);
  addCollision(tracks, {0.F, 0.F, 0.05F}, 2, box);
  tracks[12].varianceZ = tracks[13].varianceZ = 0.01F;

  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 2U);
  BOOST_CHECK_EQUAL(owners[12], owners[6]);
  BOOST_CHECK_EQUAL(owners[13], owners[6]);

  std::vector<PrimaryVertexTrackTime> times(tracks.size());
  for (std::size_t i = 0; i < 12U; ++i) {
    times[i].hypotheses[0] = {.timePS = epoch + (i < 6U ? -175. : 175.), .sigmaPS = 25.F};
  }
  times[12].hypotheses[1] = {.timePS = epoch - 175., .sigmaPS = 25.F};
  PrimaryVertexFitReport report;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes, {.trackTimes = times}, &report);
  BOOST_REQUIRE_EQUAL(vertices.size(), 2U);
  BOOST_CHECK_EQUAL(report.timeSplits, 0U);
  BOOST_CHECK_EQUAL(report.timeReassignments, 1U);
  BOOST_CHECK_EQUAL(owners[12], owners[0]);
  BOOST_CHECK_EQUAL(owners[13], owners[6]);
  checkSupport(tracks, vertices, owners);
}

BOOST_AUTO_TEST_CASE(FineTimeSeparatesTwoCollisionsInOneCrossing)
{
  const auto bc = static_cast<std::uint32_t>(psOfBC(100));
  const TimeEstPS box{.start = bc, .width = 1U};
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, 0.012F}, 6, box);
  addCollision(tracks, {0.F, 0.F, 0.014F}, 6, box);
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes);
  BOOST_REQUIRE_EQUAL(vertices.size(), 1U);

  std::vector<PrimaryVertexTrackTime> times(tracks.size());
  for (std::size_t i = 0; i < times.size(); ++i) {
    const auto centrePS = static_cast<double>(bc) + (i < 6 ? -125. : 125.);
    times[i].hypotheses[i % 6 < 4 ? 0 : 1] = {.timePS = centrePS, .sigmaPS = 25.F};
  }
  PrimaryVertexFitReport report;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes, {.trackTimes = times}, &report);
  BOOST_REQUIRE_EQUAL(vertices.size(), 2U);
  BOOST_CHECK_EQUAL(report.timeSplits, 1U);
  BOOST_CHECK_NE(owners[0], owners[6]);
  for (std::size_t i = 0; i < tracks.size(); ++i) {
    BOOST_CHECK_EQUAL(owners[i], owners[(i / 6) * 6]);
  }
  checkSupport(tracks, vertices, owners);

  // Two outliers do not establish a peak. The remaining tracks have no TOF.
  for (std::size_t i = 0; i < times.size(); ++i) {
    times[i] = {};
    if (i < 8) {
      times[i].hypotheses[0] = {.timePS = static_cast<double>(bc) + (i < 6 ? 0. : 220.), .sigmaPS = 25.F};
    }
  }
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes, {.trackTimes = times}, &report);
  BOOST_CHECK_EQUAL(vertices.size(), 1U);
  BOOST_CHECK_EQUAL(report.timeSplits, 0U);
}

BOOST_AUTO_TEST_CASE(AlternativeMassDoesNotCountAsASecondCollision)
{
  const auto bc = static_cast<std::uint32_t>(psOfBC(100));
  const TimeEstPS box{.start = bc, .width = 1U};
  std::vector<PrimaryVertexTrack> tracks;
  addCollision(tracks, {0.F, 0.F, 0.012F}, 10, box);
  std::vector<PrimaryVertexTrackTime> times(tracks.size());
  for (std::size_t i = 0; i < 8U; ++i) {
    times[i].hypotheses[0] = {.timePS = static_cast<double>(bc) + (i < 4 ? 0. : 125.), .sigmaPS = 25.F};
    if (i >= 4) {
      times[i].hypotheses[1] = {.timePS = static_cast<double>(bc), .sigmaPS = 25.F};
    }
  }
  std::vector<PrimaryVertex> vertices;
  std::vector<std::uint32_t> owners;
  std::vector<PrimaryVertexTime> vertexTimes;
  PrimaryVertexFitReport report;
  findPrimaryVertices(tracks, {}, 1, vertices, owners, vertexTimes, {.trackTimes = times}, &report);
  BOOST_REQUIRE_EQUAL(vertices.size(), 1U);
  BOOST_CHECK_EQUAL(report.timeSplits, 0U);
  checkSupport(tracks, vertices, owners);
}
