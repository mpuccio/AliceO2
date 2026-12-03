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

#ifndef GTRK_WORKFLOW_PRIMARYVERTEXING_H_
#define GTRK_WORKFLOW_PRIMARYVERTEXING_H_

#include "GenericTracking/Detectors/TRKFT3TOF.h"
#include "GenericTracking/Tracking/HypothesisRefit.h"
#include "GenericTracking/Tracking/Parallel.h"
#include "GenericTracking/Tracking/PrimaryVertex.h"
#include "GenericTracking/Tracking/PrimaryVertexProjection.h"
#include "GenericTracking/Tracking/RoadFit.h"
#include "GenericTracking/Tracking/TrackTime.h"
#include "GenericTracking/Workflow/TrackerSpec.h"
#include "GenericTracking/Workflow/TrackingInterface.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace o2::gtrk::workflow
{

/// Whether the track has own hits on at least two distinct vertex-detector
/// layers: tracks that start further out carry millimetre z resolution and
/// most of the material secondaries.
template <TRKLayout Det>
[[nodiscard]] bool reachesVertexDetector(const TrackingInterface<Det>& interface, const TimeFrame<Det>& frame,
                                         std::span<const TrackReferenceRecord<Det>> chain)
{
  const auto rows = frame.measurements();
  std::uint32_t layers = 0;
  for (const auto& ref : chain) {
    if (ref.source == kOwnRows && (ref.role & static_cast<std::uint8_t>(ReferenceRole::kOutlier)) == 0U) {
      const auto layer = interface.tracking().surface(rows.surface[ref.row]).layer;
      if (layer < detectors::trkft3::kVDRadius.size()) {
        layers |= 1U << layer;
      }
    }
  }
  return std::popcount(layers) >= 2;
}

/// The track's time box for the vertexing: the intersection of its own
/// rows' boxes, without the outer TOF's. In dense events the outer TOF's
/// matches are wrong far more often than the inner one's, and a wrong hit
/// pins the box to another bunch crossing; the inner TOF's box is as narrow.
template <TRKLayout Det>
[[nodiscard]] TimeEstPS vertexingTimeBox(const TrackingInterface<Det>& interface, const TimeFrame<Det>& frame,
                                         std::span<const TrackReferenceRecord<Det>> chain)
{
  const auto rows = frame.measurements();
  TimeEstPS box{.start = 0U, .width = std::numeric_limits<std::uint32_t>::max()};
  for (const auto& ref : chain) {
    if (ref.source == kOwnRows && (ref.role & static_cast<std::uint8_t>(ReferenceRole::kOutlier)) == 0U) {
      if constexpr (requires { Det::kOuterTOFLayer; }) {
        if (interface.tracking().surface(rows.surface[ref.row]).layer == Det::kOuterTOFLayer) {
          continue;
        }
      }
      const TimeEstPS row{.start = rows.timePS[ref.row], .width = rows.widthPS[ref.row]};
      if (!box.isCompatible(row)) {
        return {};
      }
      box += row;
    }
  }
  return box;
}

/// The beam line and collision time spread the primary vertexing assumes.
template <TRKLayout Det>
[[nodiscard]] PrimaryVertexBeam primaryVertexBeam(const TrackingInterface<Det>& interface)
{
  const auto& line = interface.beamLine();
  return {
    .x = static_cast<Scalar>(line.x),
    .y = static_cast<Scalar>(line.y),
    .sigmaX = static_cast<Scalar>(line.sigmaX),
    .sigmaY = static_cast<Scalar>(line.sigmaY),
    .sigmaTimePS = static_cast<Scalar>(collisionTimeSigmaPS(line)),
  };
}

/// Each track's perigee about the beam line, in the track order: the primary
/// vertexing's input. A failed track, one without an inward state or one
/// with fewer than two vertex-detector layers keeps an empty, unusable entry.
template <TRKLayout Det>
[[nodiscard]] std::vector<PrimaryVertexTrack> projectPrimaryVertexTracks(std::span<const TrackRecord<Det>> tracks, std::span<const std::uint32_t> trackOffsets,
                                                                         std::span<const TrackReferenceRecord<Det>> references, const TimeFrame<Det>& frame,
                                                                         const TrackingInterface<Det>& interface, const PrimaryVertexBeam& beam, std::int32_t threads)
{
  const auto prop = interface.propagator();
  const auto& geometry = interface.tracking();
  const auto& material = interface.linkMaterial();
  std::vector<PrimaryVertexTrack> perigees(tracks.size());
  detail::TaskArena arena{threads};
  detail::parallelFor(arena, 0, tracks.size(), 256, [&](auto first, auto last) {
    for (auto i = first; i < last; ++i) {
      const auto& track = tracks[i];
      const auto chain = references.subspan(trackOffsets[i], trackOffsets[i + 1] - trackOffsets[i]);
      if (track.status != PropagationStatus::kOk || track.state.surface >= static_cast<SensorID>(Det::nSensors) ||
          !reachesVertexDetector(interface, frame, chain)) {
        continue;
      }
      perigees[i] = projectPrimaryVertexTrack(prop, material, geometry.planeOf(track.state), track.state, vertexingTimeBox(interface, frame, chain), beam);
    }
  });
  return perigees;
}

/// The indices of the perigees the vertexing can use, in order: the only
/// tracks whose times it reads.
[[nodiscard]] inline std::vector<std::uint32_t> usablePrimaryVertexTracks(std::span<const PrimaryVertexTrack> perigees, const PrimaryVertexBeam& beam)
{
  std::vector<std::uint32_t> indices;
  for (std::uint32_t i = 0; i < perigees.size(); ++i) {
    if (primary_vertex::usable(perigees[i], beam)) {
      indices.push_back(i);
    }
  }
  return indices;
}

namespace primary_vertex_timing
{

constexpr std::size_t kMaxAnchoredRows = 32;

/// The pion refit's anchored paths (`anchoredPath`), taken as its filtered
/// states arrive: on measurement i >= 2 the outward pass's state, else the
/// inward pass's (the outward pass runs first); on measurement 1 always the
/// inward pass's. Paths are taken up to the last timed measurement; every
/// measurement must have such a state.
template <class Det, class Chain>
struct PionPaths {
  const Propagator* pion = nullptr;
  const TrackingGeometry<Det>* geometry = nullptr;
  const Chain* chain = nullptr;
  std::int32_t lastTimed = 0;
  mutable std::array<AnchoredPath, kMaxAnchoredRows> paths{};
  mutable std::uint64_t outward = 0; ///< bit i: measurement i's path is the outward pass's
  mutable std::uint64_t seen = 0;    ///< bit i: measurement i has a state its path can take

  void operator()(PropagationDirection /*unused*/, std::int32_t /*unused*/, Scalar /*unused*/) const {}
  void state(PropagationDirection direction, std::int32_t index, const BoundParameters& parameters, const CovarianceFactors& /*unused*/) const
  {
    const auto bit = std::uint64_t{1} << index;
    const bool out = direction == PropagationDirection::kForward;
    if (out && index < 2) {
      return;
    }
    seen |= bit;
    if (index == 0 || index > lastTimed || (!out && (outward & bit) != 0U)) {
      return;
    }
    if (out) {
      outward |= bit;
    }
    paths[static_cast<std::uint32_t>(index)] = anchoredPath(*pion, *geometry, parameters, TrackingSurface(geometry->planeOf((*chain)[index - 1])));
  }

  /// Whether each of the \a n measurements after the first has a state.
  [[nodiscard]] bool complete(std::int32_t n) const
  {
    const auto all = n >= 64 ? ~std::uint64_t{0} : (std::uint64_t{1} << n) - 1U;
    return (seen | 1U) == all;
  }
};

template <class Det, class Material>
  requires std::same_as<Det, detectors::TRKFT3TOF>
[[nodiscard]] PrimaryVertexTrackTime trackTime(const Propagator& pion, const TrackingGeometry<Det>& geometry, const Material& material,
                                               const TimeFrame<Det>& frame, std::span<const std::uint32_t> trackRows,
                                               Scalar beamX, Scalar beamY, Scalar tofSigmaNS)
{
  if (trackRows.size() < 2 || trackRows.size() > kMaxAnchoredRows) {
    return {};
  }

  const auto rows = frame.measurements();
  std::uint64_t timed = 0;
  auto originPS = std::numeric_limits<std::uint32_t>::max();
  std::int32_t timedRows = 0;
  for (std::size_t i = 0; i < trackRows.size(); ++i) {
    const auto row = trackRows[i];
    const auto layer = geometry.surface(rows.surface[row]).layer;
    if (layer == Det::kInnerTOFLayer || layer == Det::kOuterTOFLayer) {
      timed |= std::uint64_t{1} << i;
      originPS = std::min(originPS, rows.timePS[row]);
      ++timedRows;
    }
  }
  if (timedRows == 0 || timedRows > kMaxTimedMeasurements) {
    return {};
  }

  const RowChain<Det> chain{.frame = &frame, .rows = trackRows.data()};
  const auto n = static_cast<std::int32_t>(trackRows.size());
  const PionPaths<Det, RowChain<Det>> observer{.pion = &pion, .geometry = &geometry, .chain = &chain, .lastTimed = 63 - std::countl_zero(timed)};
  // The anchored paths come from the pion refit itself. Its inward state is
  // carried to the perigee as in refitWithHypothesis.
  const auto fitted = fitMeasurements(pion, geometry, detail::LayerMaterial{}, chain, n, KinkBudget{}, observer);
  if (fitted.status != PropagationStatus::kOk) {
    return {};
  }
  auto perigee = fitted.state;
  const auto& innermost = geometry.planeOf(chain[0]);
  const auto plane = detail::hypothesis::perigeePlaneOf(pion, perigee, innermost, beamX, beamY);
  if (detail::hypothesis::carryStateInward(pion, material, innermost, plane, perigee) != PropagationStatus::kOk) {
    return {};
  }
  if (!observer.complete(n)) {
    return {};
  }
  std::array<TimedMeasurement, kMaxTimedMeasurements> measurements{};
  std::uint32_t k = 0;
  for (std::size_t i = 0; i < trackRows.size(); ++i) {
    if ((timed >> i) & 1U) {
      measurements[k++] = {timedMeasurementNS(rows[trackRows[i]], originPS), tofSigmaNS * tofSigmaNS};
    }
  }
  PrimaryVertexTrackTime result;
  constexpr std::array species{o2::track::PID::Pion, o2::track::PID::Kaon, o2::track::PID::Proton};
  // The paths are the pion fit's anchored ones. Each mass has
  // its own flight time and test against the measured TOF interval.
  for (std::size_t h = 0; h < species.size(); ++h) {
    auto prop = pion;
    prop.massGeV = o2::track::PID::getMass(species[h]);
    const auto flight = flightTimes(prop, geometry, material, perigee, plane, chain, n, timed, observer.paths.data());
    if (flight.status != PropagationStatus::kOk) {
      continue;
    }
    const auto estimate = estimateTrackTime(flight, measurements.data(), perigee.cov);
    if (!estimate.ok || (estimate.ndf != 0 && !(estimate.chi2 <= 9.F && estimate.intervalVarianceNS2 > 0.F))) {
      continue;
    }
    const float weight = estimate.ndf == 0 ? 1.F : std::exp(-0.5F * estimate.chi2) / std::sqrt(estimate.intervalVarianceNS2);
    result.hypotheses[h] = {static_cast<double>(originPS) + 1000. * static_cast<double>(estimate.timeNS), 1000.F * std::sqrt(estimate.varianceNS2), weight};
  }
  return result;
}

} // namespace primary_vertex_timing

/// The times of the tracks \a timedTracks, in the order of the published
/// tracks; every other track's has no hypothesis. \a tofSigmaNS is a TOF
/// hit's time resolution [ns].
template <class Det>
  requires std::same_as<Det, detectors::TRKFT3TOF>
[[nodiscard]] std::vector<PrimaryVertexTrackTime> primaryVertexTrackTimes(const TrackingInterface<Det>& interface, const TimeFrame<Det>& frame,
                                                                          std::span<const TrackRecord<Det>> tracks,
                                                                          std::span<const std::uint32_t> trackOffsets,
                                                                          std::span<const typename TrackStore<Det>::ReferenceRecord> references,
                                                                          std::span<const std::uint32_t> timedTracks, Scalar tofSigmaNS, std::int32_t threads)
{
  using namespace primary_vertex_timing;
  auto pion = interface.propagator();
  pion.massGeV = o2::track::PID::getMass(o2::track::PID::Pion);
  const auto& geometry = interface.tracking();
  const auto& material = interface.linkMaterial();
  const auto beamX = static_cast<Scalar>(interface.beamLine().x);
  const auto beamY = static_cast<Scalar>(interface.beamLine().y);

  std::vector<PrimaryVertexTrackTime> estimates(tracks.size());
  detail::TaskArena arena{threads};
  detail::parallelFor(arena, 0, timedTracks.size(), 32, [&](auto first, auto last) {
    for (auto t = first; t < last; ++t) {
      const auto i = timedTracks[t];
      if (tracks[i].status == PropagationStatus::kOk) {
        const auto chain = references.subspan(trackOffsets[i], trackOffsets[i + 1] - trackOffsets[i]);
        std::array<std::uint32_t, kMaxAnchoredRows> rows;
        std::size_t n = 0;
        for (const auto& ref : chain) {
          if (ref.source == kOwnRows && (ref.role & static_cast<std::uint8_t>(ReferenceRole::kOutlier)) == 0U) {
            if (n == rows.size()) {
              ++n;
              break;
            }
            rows[n++] = ref.row;
          }
        }
        if (n <= rows.size()) {
          estimates[i] = trackTime(pion, geometry, material, frame, std::span{rows}.first(n), beamX, beamY, tofSigmaNS);
        }
      }
    }
  });

  return estimates;
}

} // namespace o2::gtrk::workflow

#endif // GTRK_WORKFLOW_PRIMARYVERTEXING_H_
