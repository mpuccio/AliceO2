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

#ifndef GTRK_TRACKING_PRIMARYVERTEX_H_
#define GTRK_TRACKING_PRIMARYVERTEX_H_

#include "GenericTracking/Base/ElementaryMath.h"
#include "GenericTracking/Base/TimeEstPS.h"
#include "GenericTracking/Tracking/Definitions.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <limits>
#include <span>
#include <vector>

namespace o2::gtrk
{

/// Collision time inferred at a track's perigee for one mass hypothesis.
struct PrimaryVertexTimeHypothesis {
  double timePS = 0.;
  float sigmaPS = 0.F; ///< zero for an unavailable or incompatible time
  float weight = 1.F;  ///< relative likelihood of the measured TOF interval
};

struct PrimaryVertexTrackTime {
  std::array<PrimaryVertexTimeHypothesis, 3> hypotheses{}; ///< pion, kaon, proton
};

/// A timing estimate in the order of the spatial primary vertices. A
/// vertex with fewer than two usable times has no estimate. The spatial candidate supplies the nominal
/// bunch crossing relative to the TF start. An unavailable estimate has BC -1.
struct PrimaryVertexTime {
  double timePS = 0.;
  double sigmaPS = 0.; ///< estimated standard error from the supporting track likelihoods
  std::uint32_t contributors = 0;
  std::int32_t nominalBC = -1;

  [[nodiscard]] bool valid() const { return contributors >= 2U; }
};

/// Track at its beam-line perigee plane. The two residuals are transverse
/// and longitudinal, in the track's plane. x and y in the fit are relative
/// to the beam line; z is global.
struct PrimaryVertexTrack {
  TimeEstPS time;
  Scalar d0 = 0.F;
  Scalar z = 0.F;
  Scalar varianceD = 0.F;
  Scalar varianceZ = 0.F;
  Scalar covarianceDZ = 0.F;
  Scalar cosPhi = 0.F;
  Scalar sinPhi = 0.F;
  Scalar cotTheta = 0.F;
};

struct PrimaryVertex {
  Vec3F position{};
  Scalar covariance[6]{}; ///< xx, yx, yy, zx, zy, zz [cm^2]
  TimeEstPS time;         ///< intersection of the contributors' boxes, each with room above for an early collision, containing a nominal BC, ps from TF start
  Scalar chi2 = 0.F;      ///< sum of the contributors' Tukey-weighted spatial chi2
  Scalar weight = 0.F;    ///< sum of the contributors' Tukey weights
  std::uint32_t contributors = 0;
  std::uint32_t bc = 0; ///< nominal BC from the TF start, chosen by the first spatial fit
};

inline constexpr std::uint32_t kNoPrimaryVertex = std::numeric_limits<std::uint32_t>::max();

/// The beam-line position and its transverse widths [cm].
struct PrimaryVertexBeam {
  Scalar x = 0.F;
  Scalar y = 0.F;
  Scalar sigmaX = 0.002F;
  Scalar sigmaY = 0.002F;
  Scalar sigmaTimePS = 0.F; ///< spread of the collision times about their nominal BC
};

/// What happened to one candidate, for the diagnostics: its seed, its first
/// fit, why it was dropped, and the output vertex it became. A child with
/// a parent has no independent spatial seed or first fit.
struct PrimaryVertexCandidateRecord {
  Scalar seedZ = 0.F;                                                     ///< [cm]
  std::uint32_t seedBC = 0;                                               ///< nominal BC from the timeframe start
  std::uint32_t seedTracks = 0;                                           ///< tracks voting in the seed's z bin and BC interval
  double seedWeight = 0.;                                                 ///< their summed 1/variance [1/cm^2]
  double plateau = 0.;                                                    ///< the larger weight it shares with a time neighbour [1/cm^2]
  std::uint32_t round = 0;                                                ///< the peeling round that seeded it
  Scalar firstZ = 0.F;                                                    ///< after the first fit [cm]
  Scalar firstVarianceZ = 0.F;                                            ///< [cm^2]
  std::uint32_t firstContributors = 0;                                    ///< 0 when the fit failed or was captured
  std::uint32_t firstSeedTracks = 0;                                      ///< the seed's tracks among the first fit's contributors
  std::uint32_t firstBC = 0;                                              ///< the BC its first fit's tracks support best
  std::uint32_t suppressedBy = std::numeric_limits<std::uint32_t>::max(); ///< the kept candidate it duplicated
  std::uint32_t parent = std::numeric_limits<std::uint32_t>::max();       ///< the candidate a time split came from
  std::uint32_t finalContributors = 0;
  std::uint32_t output = std::numeric_limits<std::uint32_t>::max(); ///< output vertex, or none
};

/// The finder's optional inputs and diagnostics.
struct PrimaryVertexFitOptions {
  std::span<const PrimaryVertexTrackTime> trackTimes;                    ///< when supplied, in the input track order
  std::ostream* seedDensity = nullptr;                                   ///< optional CSV of the occupied z and BC intervals and selected seeds
  std::ostream* fineSeedDensity = nullptr;                               ///< optional CSV of the fine-time anchor samples and accepted peaks
  std::vector<PrimaryVertexCandidateRecord>* candidateRecords = nullptr; ///< optional, by candidate index
};

struct PrimaryVertexFitReport {
  double seedSeconds = 0.;   ///< sweep and peaks
  double fitSeconds = 0.;    ///< first fits and duplicate suppression
  double assignSeconds = 0.; ///< ownership and final fits
  double timeSeconds = 0.;   ///< fine-time splits, vertex times and reassignment
  std::size_t seeds = 0;
  std::uint32_t rounds = 0; ///< seeding rounds run
  std::size_t candidates = 0;
  std::size_t timeSplits = 0;
  std::size_t timeReassignments = 0;
};

namespace primary_vertex
{

/// An early collision can put its hits in a readout frame ending at its nominal BC.
[[nodiscard]] inline std::uint32_t earlyCollisionMarginPS(const PrimaryVertexBeam& beam)
{
  return static_cast<std::uint32_t>(std::ceil(4.F * beam.sigmaTimePS));
}

[[nodiscard]] inline TimeEstPS effectiveTimeBox(TimeEstPS box, std::uint32_t marginPS)
{
  if (box.lower() < box.upper()) {
    box.width += std::min(marginPS, std::numeric_limits<std::uint32_t>::max() - box.upper());
  }
  return box;
}

[[nodiscard]] GPUhdi() bool contains(TimeEstPS box, std::uint32_t time) { return box.lower() <= time && time < box.upper(); }

[[nodiscard]] GPUhdi() bool usable(const PrimaryVertexTrack& track, const PrimaryVertexBeam& beam)
{
  if (track.time.lower() >= track.time.upper() || !isFiniteOf(track.z) || !isFiniteOf(track.cotTheta) ||
      !(track.varianceD > 0.F) || !(track.varianceZ > 0.F) || !(track.varianceD * track.varianceZ > track.covarianceDZ * track.covarianceDZ)) {
    return false;
  }
  const auto sx = beam.sigmaX * track.sinPhi;
  const auto sy = beam.sigmaY * track.cosPhi;
  const auto variance = track.varianceD + sx * sx + sy * sy;
  return isFiniteOf(variance) && isFiniteOf(track.varianceZ) && track.d0 * track.d0 < 25.F * variance;
}

} // namespace primary_vertex

/// Host driver. The output association has one entry per input track and
/// indexes the time- and z-sorted output vertices, or kNoPrimaryVertex. With
/// track times, \a vertexTimes has one time per output vertex; it is empty
/// otherwise. The tracks are taken over: their time boxes are widened in place.
void findPrimaryVertices(std::vector<PrimaryVertexTrack> tracks, const PrimaryVertexBeam& beam, std::int32_t threads,
                         std::vector<PrimaryVertex>& vertices, std::vector<std::uint32_t>& trackToVertex, std::vector<PrimaryVertexTime>& vertexTimes,
                         const PrimaryVertexFitOptions& options = {}, PrimaryVertexFitReport* report = nullptr);

} // namespace o2::gtrk

#endif // GTRK_TRACKING_PRIMARYVERTEX_H_
