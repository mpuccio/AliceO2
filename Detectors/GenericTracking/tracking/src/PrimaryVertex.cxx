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

#include "GenericTracking/Tracking/PrimaryVertex.h"

#include "GenericTracking/Base/DenseSolve.h"
#include "GenericTracking/Tracking/Parallel.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace o2::gtrk
{
namespace
{

using namespace primary_vertex;

/// PVertexer's local straight-line model, evaluated in the perigee frame.
/// Express z around the seed to keep the information sums centred.
struct Residual {
  // NOLINTBEGIN(cppcoreguidelines-use-default-member-init,modernize-use-default-member-init): initialised from the constructor's arguments
  Scalar a[2][3];
  Scalar measurement[2];
  // NOLINTEND(cppcoreguidelines-use-default-member-init,modernize-use-default-member-init)
  Scalar yy, yz, zz;

  Residual(const PrimaryVertexTrack& track, Scalar seedZ)
    : a{{-track.sinPhi, track.cosPhi, 0.F}, {-track.cosPhi * track.cotTheta, -track.sinPhi * track.cotTheta, 1.F}},
      measurement{track.d0, track.z - seedZ}
  {
    const Scalar determinant = track.varianceD * track.varianceZ - track.covarianceDZ * track.covarianceDZ;
    yy = track.varianceZ / determinant;
    yz = -track.covarianceDZ / determinant;
    zz = track.varianceD / determinant;
  }

  [[nodiscard]] Scalar chi2(const Vec3F& point) const
  {
    const Scalar dy = measurement[0] - (a[0][0] * point[0] + a[0][1] * point[1]);
    const Scalar dz = measurement[1] - (a[1][0] * point[0] + a[1][1] * point[1] + point[2]);
    return dy * (yy * dy + yz * dz) + dz * (yz * dy + zz * dz);
  }
};

inline constexpr Scalar kTukeyChi2 = 2.F * 4.685F * 4.685F; ///< PVertexer's cutoff for a two-component residual

[[nodiscard]] Scalar tukeyWeight(Scalar chi2, Scalar cutoff)
{
  if (!(chi2 >= 0.F) || !(chi2 < cutoff)) {
    return 0.F;
  }
  const Scalar weight = 1.F - chi2 / cutoff;
  return weight * weight;
}

/// The fit is a reduction of independent track contributions followed by one
/// 3x3 solve per vertex. The prior constrains x and y.
struct FitSums {
  Scalar matrix[6]{};
  Scalar rhs[3]{};

  void add(const Residual& residual, Scalar weight)
  {
    for (std::int32_t row = 0; row < 3; ++row) {
      const auto ay = weight * (residual.yy * residual.a[0][row] + residual.yz * residual.a[1][row]);
      const auto az = weight * (residual.yz * residual.a[0][row] + residual.zz * residual.a[1][row]);
      rhs[row] += ay * residual.measurement[0] + az * residual.measurement[1];
      for (std::int32_t column = 0; column <= row; ++column) {
        matrix[covIndex(row, column)] += ay * residual.a[0][column] + az * residual.a[1][column];
      }
    }
  }

  [[nodiscard]] bool solve(const PrimaryVertexBeam& beam, Vec3F& point, Scalar* covariance = nullptr)
  {
    matrix[0] += 1.F / (beam.sigmaX * beam.sigmaX);
    matrix[2] += 1.F / (beam.sigmaY * beam.sigmaY);
    const dense::PackedView<Scalar> factor{matrix};
    if (!dense::choleskyFactor(factor, 3)) {
      return false;
    }
    dense::choleskySolve(factor, 3, rhs);
    if (covariance != nullptr) {
      dense::choleskyInverse(factor, 3, dense::PackedView<Scalar>{covariance});
    }
    point = {rhs[0], rhs[1], rhs[2]};
    return isFiniteOf(point[0]) && isFiniteOf(point[1]) && isFiniteOf(point[2]) &&
           (covariance == nullptr || (isFiniteOf(covariance[5]) && covariance[5] > 0.F));
  }
};

constexpr Scalar kSeedBinCM = 0.05F; ///< O2 PVertexer's z-bin width
constexpr Scalar kFitWindowCM = 4.F * kSeedBinCM;
constexpr Scalar kSeedSigmaFloorCM = 0.003F;
/// A peak must hold, beyond the tracks it shares with either time neighbour,
/// at least the weight of one track that resolves a seed bin: tracks of
/// millimetre z resolution do not locate a vertex.
constexpr double kMinSeedExcess = 1. / static_cast<double>(kSeedBinCM * kSeedBinCM);
constexpr std::uint32_t kMinContributors = 2;

struct Endpoint {
  std::int32_t bin;
  std::uint32_t bc;
  std::uint32_t track;
  bool begin;
};

/// Half-bin index of a z; seed bin b of either grid covers half-bins b and b+1.
std::int32_t halfBinOf(Scalar z) { return static_cast<std::int32_t>(std::floor(2.F * z / kSeedBinCM)); }

struct Seed {
  Scalar z;
  std::uint32_t time;
  std::int32_t bin = 0;
  std::uint32_t tracks = 0;
  double weight = 0.;
  double plateau = 0.;
};

struct BinVote {
  std::int32_t bin;
  std::uint32_t bc;
  std::int32_t count;
  double weight;
  double weightedZ;
  double sharedWithPrevious;
};

/// Sweep sparse z bins in both grids, offset by half a bin. The box votes
/// for the nominal bunch crossings it contains. Its first and past-last BC
/// are the two sparse events, even for boxes that cover many crossings.
std::vector<Seed> makeSeeds(std::span<const PrimaryVertexTrack> tracks, const std::vector<std::uint32_t>& selected, std::ostream* density)
{
  std::vector<Endpoint> endpoints;
  endpoints.reserve(4 * selected.size());
  for (const auto index : selected) {
    const auto& track = tracks[index];
    const auto firstBC = static_cast<std::uint32_t>(bcOfPS(track.time.lower()));
    const auto endBC = static_cast<std::uint32_t>(bcOfPS(track.time.upper()));
    if (firstBC >= endBC) {
      continue;
    }
    const std::int32_t bin = halfBinOf(track.z);
    for (const std::int32_t shiftedBin : {bin & ~1, bin % 2 == 0 ? bin - 1 : bin}) {
      endpoints.push_back({shiftedBin, firstBC, index, true});
      endpoints.push_back({shiftedBin, endBC, index, false});
    }
  }
  std::ranges::sort(endpoints, [](const Endpoint& a, const Endpoint& b) {
    return std::tie(a.bin, a.bc, a.track) < std::tie(b.bin, b.bc, b.track);
  });

  std::vector<BinVote> votes;
  std::int32_t count = 0;
  double weight = 0.;
  double weightedZ = 0.;
  for (auto it = endpoints.begin(); it != endpoints.end();) {
    const auto bin = it->bin;
    const auto bc = it->bc;
    double shared = weight;
    while (it != endpoints.end() && it->bin == bin && it->bc == bc) {
      const auto& track = tracks[it->track];
      const double w = (it->begin ? 1. : -1.) / static_cast<double>(track.varianceZ + kSeedSigmaFloorCM * kSeedSigmaFloorCM);
      count += it->begin ? 1 : -1;
      weight += w;
      shared += it->begin ? 0. : w;
      weightedZ += w * static_cast<double>(track.z);
      ++it;
    }
    if (count == 0) {
      weight = weightedZ = 0.;
    }
    votes.push_back({bin, bc, count, weight, weightedZ, shared});
  }

  // Bins separated by two are neighbours on the same z grid. Read their
  // support at the candidate BC, irrespective of their time endpoints.
  const auto weightAt = [&](std::int32_t bin, std::uint32_t bc) {
    const auto key = std::make_pair(bin, bc);
    auto vote = std::ranges::upper_bound(votes, key, std::less{}, [](const BinVote& v) { return std::make_pair(v.bin, v.bc); });
    return vote != votes.begin() && std::prev(vote)->bin == bin ? std::prev(vote)->weight : 0.;
  };
  std::vector<Seed> seeds;
  for (std::size_t i = 0; i + 1 < votes.size(); ++i) {
    const auto& vote = votes[i];
    const auto& next = votes[i + 1];
    if (next.bin != vote.bin || vote.count == 0) {
      continue;
    }
    // A change of time interval can replace the population of a z bin.
    // Compare adjacent heights only where most of this peak's weight is shared.
    const bool higherTimeNeighbour = (next.weight > vote.weight && next.sharedWithPrevious > 0.5 * vote.weight) ||
                                     (i > 0 && votes[i - 1].bin == vote.bin && votes[i - 1].weight > vote.weight && vote.sharedWithPrevious > 0.5 * vote.weight);
    const auto peakBC = vote.bc + (next.bc - vote.bc - 1U) / 2U;
    // The plateau is the part of the peak's weight that continues into a time
    // neighbour: tracks whose boxes extend beyond this interval.
    const auto plateau = std::max(i > 0 && votes[i - 1].bin == vote.bin ? vote.sharedWithPrevious : 0., next.sharedWithPrevious);
    const bool peak = std::cmp_greater_equal(vote.count, kMinContributors) && !higherTimeNeighbour && vote.weight - plateau >= kMinSeedExcess &&
                      weightAt(vote.bin - 2, peakBC) <= vote.weight && weightAt(vote.bin + 2, peakBC) <= vote.weight;
    if (peak) {
      seeds.push_back({static_cast<Scalar>(vote.weightedZ / vote.weight), static_cast<std::uint32_t>(psOfBC(peakBC)),
                       vote.bin, static_cast<std::uint32_t>(vote.count), vote.weight, plateau});
    }
    if (density != nullptr) {
      *density << vote.bin << ',' << kSeedBinCM / 2.F << ',' << vote.bc << ',' << next.bc << ',' << vote.count << ',' << vote.weight << ',';
      if (peak) {
        *density << peakBC << ',' << seeds.back().z;
      } else {
        *density << ',';
      }
      *density << '\n';
    }
  }
  return seeds;
}

struct Candidate {
  Seed seed{};
  Vec3F point{}; ///< relative to the beam and the seed z
  PrimaryVertex vertex{};
  PrimaryVertexTime time{};
  double timeSeedPS = std::numeric_limits<double>::quiet_NaN();
  bool kept = false;
  std::uint32_t seedTracksHeld = 0;        ///< seed tracks among the first fit's contributors
  std::uint32_t round = 0;                 ///< the peeling round that seeded it
  std::uint32_t parent = kNoPrimaryVertex; ///< the candidate a time split came from
};

bool inSeedBin(const PrimaryVertexTrack& track, const Seed& seed)
{
  const auto halfBin = halfBinOf(track.z);
  return (halfBin == seed.bin || halfBin == seed.bin + 1) && contains(track.time, seed.time);
}

/// How a fit starts: from the seed's own tracks (the first fit of a seed),
/// from the candidate's point with wide weights, or from its point with the
/// final weights (tracks assigned to it, or the first fit's tracks gated at
/// another BC).
enum class FitStart : std::uint8_t { SeedTracks,
                                     Point,
                                     Assigned };

/// The first fit of a seed starts from the seed's own tracks, then sees a
/// fixed z-range of the sorted tracks; it is captured, and dropped, when it
/// ends holding fewer than half of the seed's tracks. Every fit enforces the
/// anchor time and recomputes the support at the final point.
void fit(std::span<const PrimaryVertexTrack> tracks, std::span<const std::uint32_t> indices,
         const PrimaryVertexBeam& beam, Candidate& candidate, FitStart start)
{
  const bool anchored = start == FitStart::SeedTracks;
  auto& vertex = candidate.vertex;
  auto& point = candidate.point;
  const auto seed = candidate.seed;
  vertex = {};
  if (anchored) {
    candidate.seedTracksHeld = 0;
  }
  const Scalar scales[] = {16.F, 4.F, 1.F, 1.F, 1.F, 1.F};
  for (std::size_t step = start == FitStart::Assigned ? 2U : 0U; step < std::size(scales); ++step) {
    FitSums sums;
    std::uint32_t used = 0;
    for (const auto index : indices) {
      const auto& track = tracks[index];
      if (!contains(track.time, seed.time) || (anchored && step == 0U && !inSeedBin(track, seed))) {
        continue;
      }
      const Residual residual{track, seed.z};
      const auto weight = tukeyWeight(residual.chi2(point), kTukeyChi2 * scales[step]);
      if (weight > 0.F) {
        sums.add(residual, weight);
        ++used;
      }
    }
    if (used < kMinContributors || !sums.solve(beam, point, vertex.covariance)) {
      return;
    }
  }

  vertex.time = {.start = 0U, .width = std::numeric_limits<std::uint32_t>::max()};
  for (const auto index : indices) {
    const auto& track = tracks[index];
    if (!contains(track.time, seed.time)) {
      continue;
    }
    const auto chi2 = Residual{track, seed.z}.chi2(point);
    const auto weight = tukeyWeight(chi2, kTukeyChi2);
    if (weight > 0.F) {
      vertex.time += track.time;
      vertex.chi2 += weight * chi2;
      vertex.weight += weight;
      ++vertex.contributors;
      candidate.seedTracksHeld += anchored && inSeedBin(track, seed) ? 1U : 0U;
    }
  }
  vertex.position = {beam.x + point[0], beam.y + point[1], seed.z + point[2]};
  vertex.bc = static_cast<std::uint32_t>(bcOfPS(seed.time));
  if (anchored && 2U * candidate.seedTracksHeld < seed.tracks) {
    vertex.contributors = 0;
  }
}

/// Whether the candidate's fit accepts the track in space. The two-component
/// chi2 is at least the longitudinal one alone, which rejects most tracks of
/// a window without the full residual.
bool acceptsInSpace(const PrimaryVertexTrack& track, const Candidate& candidate)
{
  const auto& point = candidate.point;
  const auto dz = track.z - candidate.seed.z - (point[2] - track.cotTheta * (track.cosPhi * point[0] + track.sinPhi * point[1]));
  return dz * dz < kTukeyChi2 * track.varianceZ && tukeyWeight(Residual{track, candidate.seed.z}.chi2(point), kTukeyChi2) > 0.F;
}

/// How far in z a vertex can be from a track whose chi2 to it is below the
/// cutoff: the chi2 is at least the longitudinal one, whose residual adds the
/// vertex's transverse offset from the beam projected along the track, at
/// most `transverse`.
Scalar reachOf(const PrimaryVertexTrack& track, Scalar transverse)
{
  return std::sqrt(kTukeyChi2 * track.varianceZ) + std::abs(track.cotTheta) * transverse;
}

/// The nominal BC that the tracks the fit accepts in space support best: the
/// largest sum of the seeder's weights, times the Tukey weights, of the boxes
/// containing it. Only tracks resolving a seed bin vote: precise tracks
/// decide, not the wide ones a neighbour's fit also accepts. Silicon boxes
/// span many BCs alike, so the timed tracks decide among BCs; on a tie the
/// seed's BC stays. The weights are summed as fixed point so that ties are
/// exact.
std::uint32_t bestSupportedBC(std::span<const PrimaryVertexTrack> tracks, std::span<const std::uint32_t> indices, const Candidate& candidate,
                              std::vector<std::pair<std::uint32_t, std::int64_t>>& edges)
{
  constexpr double kScale = 1 << 8;
  const auto seedBC = static_cast<std::uint32_t>(bcOfPS(candidate.seed.time));
  edges.clear();
  for (const auto index : indices) {
    const auto& track = tracks[index];
    if (track.varianceZ > kSeedBinCM * kSeedBinCM || !acceptsInSpace(track, candidate)) {
      continue;
    }
    const auto weight = tukeyWeight(Residual{track, candidate.seed.z}.chi2(candidate.point), kTukeyChi2);
    const auto firstBC = static_cast<std::uint32_t>(bcOfPS(track.time.lower()));
    const auto endBC = static_cast<std::uint32_t>(bcOfPS(track.time.upper()));
    if (weight > 0.F && firstBC < endBC) {
      const auto units = std::llround(kScale * static_cast<double>(weight) / static_cast<double>(track.varianceZ + kSeedSigmaFloorCM * kSeedSigmaFloorCM));
      edges.emplace_back(firstBC, units);
      edges.emplace_back(endBC, -units);
    }
  }
  std::ranges::sort(edges);
  std::int64_t sum = 0;
  std::int64_t best = 0;
  std::int64_t atSeed = 0;
  std::uint32_t bestBC = seedBC;
  for (std::size_t i = 0; i < edges.size();) {
    const auto bc = edges[i].first;
    for (; i < edges.size() && edges[i].first == bc; ++i) {
      sum += edges[i].second;
    }
    const auto end = i < edges.size() ? edges[i].first : bc;
    if (bc <= seedBC && seedBC < end) {
      atSeed = sum;
    }
    if (sum > best) {
      best = sum;
      bestBC = bc;
    }
  }
  return atSeed >= best ? seedBC : bestBC;
}

std::uint32_t requiredShared(std::uint32_t contributors) { return (3U * contributors + 3U) / 4U; }

/// Whether three quarters of the candidate's contributors are also accepted,
/// in time and in chi2, by the other candidate. The acceptance is wide, so
/// two collisions a few resolutions apart share many of their tracks.
bool sameSupport(std::span<const PrimaryVertexTrack> tracks, std::span<const std::uint32_t> indices,
                 const Candidate& candidate, const Candidate& other)
{
  const auto required = requiredShared(candidate.vertex.contributors);
  std::uint32_t shared = 0;
  for (const auto index : indices) {
    const auto& track = tracks[index];
    if (contains(track.time, candidate.seed.time) && contains(track.time, other.seed.time) &&
        acceptsInSpace(track, candidate) && acceptsInSpace(track, other) && ++shared >= required) {
      return true;
    }
  }
  return false;
}

template <class ZOf>
auto zRange(std::span<const std::uint32_t> indices, Scalar z, Scalar radius, ZOf zOf)
{
  const auto first = std::lower_bound(indices.begin(), indices.end(), z - radius,
                                      [&](std::uint32_t index, Scalar bound) { return zOf(index) < bound; });
  const auto last = std::upper_bound(first, indices.end(), z + radius,
                                     [&](Scalar bound, std::uint32_t index) { return bound < zOf(index); });
  return std::span<const std::uint32_t>{first, last};
}

/// The largest transverse offset from the beam of the candidates' points.
Scalar maxTransverse(std::span<const Candidate> candidates, std::span<const std::uint32_t> ids)
{
  Scalar transverse = 0.F;
  for (const auto id : ids) {
    const auto& point = candidates[id].point;
    transverse = std::max(transverse, std::hypot(point[0], point[1]));
  }
  return transverse;
}

constexpr std::size_t kMinTimeAnchors = 3;
constexpr double kPeakSeparationPS = 100.;
constexpr float kTimeSearchCM = 0.10F;
constexpr double kBCWidthPS = static_cast<double>(kPSPerBCNumerator) / kPSPerBCDenominator;
constexpr std::uint32_t kDensityBins = (psOfBC(1) + 24) / 25;
constexpr double kBinWidthPS = kBCWidthPS / kDensityBins;

bool usableTime(const PrimaryVertexTimeHypothesis& hypothesis)
{
  return hypothesis.sigmaPS > 0.F && std::isfinite(hypothesis.sigmaPS) && std::isfinite(hypothesis.timePS) &&
         hypothesis.weight > 0.F && std::isfinite(hypothesis.weight);
}

double densitySigma(const PrimaryVertexTimeHypothesis& hypothesis)
{
  return std::max(25., static_cast<double>(hypothesis.sigmaPS));
}

struct TimeDensity {
  double firstPS;
  std::array<double, kDensityBins> votes{};
  double boxVote = 0.;

  [[nodiscard]] double centre(std::uint32_t bin) const { return firstPS + (bin + 0.5) * kBinWidthPS; }

  void addGaussian(double timePS, double sigmaPS, double weight)
  {
    const auto bin = [&](double t) { return static_cast<std::uint32_t>(std::clamp(std::floor((t - firstPS) / kBinWidthPS), 0., static_cast<double>(kDensityBins))); };
    const std::uint32_t first = bin(timePS - 4. * sigmaPS);
    const std::uint32_t end = std::min(kDensityBins, bin(timePS + 4. * sigmaPS) + 1);
    const auto cdf = [&](std::uint32_t edge) {
      const auto pull = (firstPS + edge * kBinWidthPS - timePS) / sigmaPS;
      return std::erf(std::clamp(pull, -4., 4.) * 0.7071067811865475);
    };
    const double scale = weight / (2. * std::erf(4. * 0.7071067811865475));
    double previous = cdf(first);
    for (std::uint32_t i = first; i < end; ++i) {
      const auto next = cdf(i + 1);
      votes[i] += scale * (next - previous);
      previous = next;
    }
  }

  /// A time-independent box contribution adds equal height to every bin
  /// in this crossing. Find time peaks on the excess over that pedestal.
  [[nodiscard]] double value(std::uint32_t bin) const { return votes[bin] + boxVote; }

  [[nodiscard]] std::vector<std::uint32_t> peaks() const
  {
    std::vector<std::uint32_t> maxima;
    for (std::uint32_t i = 0; i < kDensityBins; ++i) {
      if (value(i) > (i == 0 ? boxVote : value(i - 1)) &&
          value(i) >= (i + 1 == kDensityBins ? boxVote : value(i + 1))) {
        maxima.push_back(i);
      }
    }
    std::ranges::stable_sort(maxima, [&](std::uint32_t a, std::uint32_t b) { return votes[a] > votes[b]; });
    return maxima;
  }
};

double hypothesisWeight(const PrimaryVertexTrackTime& timing)
{
  double weight = 0.;
  for (const auto& hypothesis : timing.hypotheses) {
    if (usableTime(hypothesis)) {
      weight += static_cast<double>(hypothesis.weight);
    }
  }
  return weight;
}

// A broad background keeps one outlying or wrongly matched TOF hit
// from excluding an otherwise compatible vertex.
constexpr double kTimeBackground = 0.011108996538242306; // exp(-9/2)

struct TimeLikelihood {
  double density = 0.;
  double peakBound = 0.;
  double precision = 0.;
  double shift = 0.;

  [[nodiscard]] double background() const { return kTimeBackground * peakBound; }
  [[nodiscard]] bool supports() const { return peakBound > 0. && density >= background(); }
};

TimeLikelihood evaluateTime(const PrimaryVertexTrackTime& timing, double centrePS, double vertexVariancePS2 = 0.)
{
  TimeLikelihood sum;
  for (const auto& hypothesis : timing.hypotheses) {
    if (!usableTime(hypothesis)) {
      continue;
    }
    const auto sigmaPS = densitySigma(hypothesis);
    const auto variance = sigmaPS * sigmaPS + vertexVariancePS2;
    const auto difference = hypothesis.timePS - centrePS;
    const auto density = static_cast<double>(hypothesis.weight) / std::sqrt(variance) * std::exp(-0.5 * difference * difference / variance);
    sum.density += density;
    sum.peakBound += static_cast<double>(hypothesis.weight) / sigmaPS;
    sum.precision += density / variance;
    sum.shift += density * difference / variance;
  }
  return sum;
}

double timeCost(const PrimaryVertexTrackTime& timing, double centrePS, double vertexVariancePS2)
{
  const auto value = evaluateTime(timing, centrePS, vertexVariancePS2);
  return value.peakBound > 0. ? -2. * std::log((value.density + value.background()) / (value.peakBound + value.background())) : 0.;
}

// A broad time can make a track compatible with two peaks, even when
// it is too weak to establish either peak on its own.
std::pair<bool, bool> supportAt(const PrimaryVertexTrackTime& timing, double timePS)
{
  bool compatible = false;
  bool precise = false;
  for (const auto& hypothesis : timing.hypotheses) {
    if (usableTime(hypothesis) && std::abs(hypothesis.timePS - timePS) <= 2.5 * densitySigma(hypothesis)) {
      compatible = true;
      precise |= hypothesis.sigmaPS <= 80.F;
    }
  }
  return {compatible, precise};
}

bool splitTimeDensity(const TimeDensity& density, std::span<const std::uint32_t> timed,
                      std::span<const PrimaryVertexTrackTime> times, std::array<double, 2>& centres,
                      std::array<std::vector<std::uint32_t>, 2>& cores)
{
  const auto peaks = density.peaks();
  if (peaks.size() < 2U) {
    return false;
  }
  const std::uint32_t main = peaks.front();
  for (const std::uint32_t other : std::span{peaks}.subspan(1)) {
    const std::uint32_t left = std::min(main, other);
    const std::uint32_t right = std::max(main, other);
    if ((right - left) * kBinWidthPS < kPeakSeparationPS) {
      continue;
    }
    const auto valley = *std::min_element(density.votes.begin() + left, density.votes.begin() + right + 1);
    if (valley > 0.75 * density.votes[other]) {
      continue;
    }
    centres = {density.centre(left), density.centre(right)};
    cores[0].clear();
    cores[1].clear();
    std::size_t compatible = 0;
    for (const auto i : timed) {
      const auto [leftSupport, leftPrecise] = supportAt(times[i], centres[0]);
      const auto [rightSupport, rightPrecise] = supportAt(times[i], centres[1]);
      compatible += static_cast<std::size_t>(leftSupport || rightSupport);
      if (leftPrecise && !rightSupport) {
        cores[0].push_back(i);
      }
      if (rightPrecise && !leftSupport) {
        cores[1].push_back(i);
      }
    }
    const auto need = std::max(kMinTimeAnchors, (compatible + 4U) / 5U);
    if (cores[0].size() >= need && cores[1].size() >= need) {
      return true;
    }
  }
  return false;
}

/// Refine nominal-BC candidates with fine TOF times. Recover compatible
/// tracks left unassigned by the spatial fit without stealing tracks from
/// its other accepted candidates.
std::size_t refineTimeSeeds(std::span<const PrimaryVertexTrack> tracks, const PrimaryVertexBeam& beam,
                            std::span<const std::uint32_t> selected, std::span<const std::uint32_t> members,
                            std::span<const std::size_t> offsets, std::span<const PrimaryVertexTrackTime> times,
                            std::vector<Candidate>& candidates, std::vector<std::uint32_t>& byZ,
                            std::vector<std::uint32_t>& owners, std::ostream* density)
{
  const auto spatiallyAccepted = [&](auto i, auto id) {
    const auto& candidate = candidates[id];
    return tukeyWeight(Residual{tracks[i], candidate.seed.z}.chi2(candidate.point), kTukeyChi2) > 0.F;
  };
  const auto vertexZ = [&](auto id) { return candidates[id].vertex.position[2]; };
  const auto trackOrder = [&](auto a, auto b) { return std::tie(tracks[a].z, a) < std::tie(tracks[b].z, b); };
  std::ranges::sort(byZ, [&](auto a, auto b) { return std::make_tuple(vertexZ(a), a) < std::make_tuple(vertexZ(b), b); });
  std::vector<std::uint8_t> unowned(tracks.size());
  std::vector<std::vector<std::uint32_t>> extra(candidates.size());
  for (const auto i : selected) {
    const auto owner = owners[i];
    if (owner != kNoPrimaryVertex && candidates[owner].vertex.contributors >= kMinContributors && spatiallyAccepted(i, owner)) {
      continue;
    }
    unowned[i] = 1;
    owners[i] = kNoPrimaryVertex;
    const auto& track = tracks[i];
    auto closest = kNoPrimaryVertex;
    Scalar best = 16.F * kTukeyChi2;
    for (const auto id : zRange(byZ, track.z, kTimeSearchCM, vertexZ)) {
      const auto& candidate = candidates[id];
      if (contains(track.time, candidate.seed.time)) {
        const auto chi2 = Residual{track, candidate.seed.z}.chi2(candidate.point);
        if (chi2 >= 0.F && chi2 < best) {
          best = chi2;
          closest = id;
        }
      }
    }
    if (closest != kNoPrimaryVertex) {
      extra[closest].push_back(i);
    }
  }

  std::vector<std::uint32_t> local;
  std::vector<std::uint32_t> timed;
  std::array<std::vector<std::uint32_t>, 2> cores;
  std::array<std::vector<std::uint32_t>, 2> assigned;
  std::vector<std::uint32_t> children;
  for (const auto id : byZ) {
    // A copy: a split appends to candidates.
    const auto parentSeed = candidates[id].seed;
    const auto parentZ = candidates[id].vertex.position[2];
    const auto parentPoint = candidates[id].point;
    const auto owned = members.subspan(offsets[id], offsets[id + 1U] - offsets[id]);
    local.clear();
    std::ranges::copy_if(owned, std::back_inserter(local), [&](auto i) { return !unowned[i]; });
    local.insert(local.end(), extra[id].begin(), extra[id].end());
    if (local.size() < 2U * kMinTimeAnchors && density == nullptr) {
      continue;
    }
    const auto bc = bcOfPS(parentSeed.time);
    TimeDensity timeDensity{.firstPS = static_cast<double>(parentSeed.time) - 0.5 * kBCWidthPS};
    timed.clear();
    for (const auto i : local) {
      const auto& time = times[i];
      const auto totalWeight = hypothesisWeight(time);
      if (exactlyEqual(totalWeight, 0.)) {
        const auto coverage = bcOfPS(tracks[i].time.upper()) - bcOfPS(tracks[i].time.lower());
        const auto weight = 1. / static_cast<double>(coverage);
        timeDensity.boxVote += weight / kDensityBins;
        if (density != nullptr) {
          *density << id << ',' << bc << ",box," << parentSeed.time << ',' << tracks[i].z << ",0," << weight << '\n';
        }
        continue;
      }
      timed.push_back(i);
      for (const auto& hypothesis : time.hypotheses) {
        if (!usableTime(hypothesis)) {
          continue;
        }
        const auto sigma = densitySigma(hypothesis);
        const double weight = static_cast<double>(hypothesis.weight) / totalWeight;
        timeDensity.addGaussian(hypothesis.timePS, sigma, weight);
        if (density != nullptr) {
          *density << id << ',' << bc << ",gaussian," << hypothesis.timePS << ',' << tracks[i].z << ',' << sigma << ',' << weight << '\n';
        }
      }
    }
    std::array<double, 2> centres;
    if (timed.size() < 2U * kMinTimeAnchors || !splitTimeDensity(timeDensity, timed, times, centres, cores)) {
      continue;
    }
    std::array<Candidate, 2> split;
    bool valid = true;
    for (std::size_t side = 0; side < split.size(); ++side) {
      auto& core = cores[side];
      std::ranges::sort(core, trackOrder);
      auto& candidate = split[side];
      candidate.seed = {.z = parentZ, .time = parentSeed.time};
      candidate.point = {parentPoint[0], parentPoint[1], 0.F};
      candidate.timeSeedPS = centres[side];
      fit(tracks, core, beam, candidate, FitStart::Point);
      valid &= candidate.vertex.contributors >= kMinTimeAnchors;
    }
    if (!valid) {
      continue;
    }

    std::ranges::sort(local, trackOrder);
    assigned[0].clear();
    assigned[1].clear();
    for (const auto i : local) {
      std::array<double, 2> costs;
      for (std::size_t side = 0; side < split.size(); ++side) {
        const auto& candidate = split[side];
        const auto chi2 = Residual{tracks[i], candidate.seed.z}.chi2(candidate.point);
        const bool otherCore = std::ranges::binary_search(cores[1U - side], i, trackOrder);
        costs[side] = !otherCore && chi2 >= 0.F && chi2 < kTukeyChi2 ? static_cast<double>(chi2) + timeCost(times[i], centres[side], 20. * 20.) : std::numeric_limits<double>::infinity();
      }
      const auto side = static_cast<std::size_t>(costs[1] < costs[0]);
      if (std::isfinite(costs[side])) {
        assigned[side].push_back(i);
      }
    }
    for (std::size_t side = 0; side < split.size(); ++side) {
      auto& candidate = split[side];
      fit(tracks, assigned[side], beam, candidate, FitStart::Assigned);
      const auto kept = std::ranges::count_if(assigned[side], [&](auto i) {
        return std::ranges::binary_search(cores[side], i, trackOrder) &&
               tukeyWeight(Residual{tracks[i], candidate.seed.z}.chi2(candidate.point), kTukeyChi2) > 0.F;
      });
      valid &= candidate.vertex.contributors >= kMinTimeAnchors && std::cmp_greater_equal(kept, kMinTimeAnchors);
    }
    if (!valid) {
      continue;
    }

    const auto child = static_cast<std::uint32_t>(candidates.size());
    for (const auto i : local) {
      owners[i] = kNoPrimaryVertex;
    }
    candidates[id] = split[0];
    split[1].parent = id;
    candidates.push_back(split[1]);
    children.push_back(child);
    for (std::size_t side = 0; side < split.size(); ++side) {
      for (const auto i : assigned[side]) {
        owners[i] = side == 0U ? id : child;
      }
      if (density != nullptr) {
        *density << id << ',' << bc << ",peak," << centres[side] << ',' << split[side].vertex.position[2] << ",0,0\n";
      }
    }
  }
  byZ.insert(byZ.end(), children.begin(), children.end());
  return children.size();
}

struct VertexMembers {
  std::vector<std::size_t> offsets;
  std::vector<std::uint32_t> indices;

  [[nodiscard]] std::span<const std::uint32_t> of(std::uint32_t id) const
  {
    return std::span{indices}.subspan(offsets[id], offsets[id + 1] - offsets[id]);
  }
};

VertexMembers groupMembers(std::size_t vertices, std::span<const std::uint32_t> selected, std::span<const std::uint32_t> owners)
{
  VertexMembers members{.offsets = std::vector<std::size_t>(vertices + 1U), .indices = {}};
  for (const auto i : selected) {
    if (owners[i] != kNoPrimaryVertex) {
      ++members.offsets[owners[i] + 1U];
    }
  }
  std::partial_sum(members.offsets.begin(), members.offsets.end(), members.offsets.begin());
  members.indices.resize(members.offsets.back());
  auto next = members.offsets;
  for (const auto i : selected) {
    if (owners[i] != kNoPrimaryVertex) {
      members.indices[next[owners[i]]++] = i;
    }
  }
  return members;
}

PrimaryVertexTime fitVertexTime(std::span<const PrimaryVertexTrack> tracks, std::span<const PrimaryVertexTrackTime> times,
                                std::span<const std::uint32_t> members, const Candidate& vertex)
{
  std::vector<std::uint32_t> timed;
  for (const auto i : members) {
    if (hypothesisWeight(times[i]) > 0. && tukeyWeight(Residual{tracks[i], vertex.seed.z}.chi2(vertex.point), kTukeyChi2) > 0.F) {
      timed.push_back(i);
    }
  }
  if (timed.size() < 2U) {
    return {};
  }

  const double firstPS = vertex.seed.time - 0.5 * kBCWidthPS;
  const double lastPS = vertex.seed.time + 0.5 * kBCWidthPS;
  const auto fitMode = [&](double centrePS) {
    // Update the centre with the mixture's per-hypothesis responsibilities.
    // The background component absorbs hits inconsistent with this mode.
    for (std::int32_t step = 0; step < 6; ++step) {
      double precision = 0.;
      double shift = 0.;
      for (const auto i : timed) {
        const auto value = evaluateTime(times[i], centrePS);
        const auto normalization = value.density + value.background();
        precision += value.precision / normalization;
        shift += value.shift / normalization;
      }
      if (exactlyEqual(precision, 0.) || std::abs(shift) < precision * 0.01) {
        break;
      }
      centrePS = std::clamp(centrePS + shift / precision, firstPS, lastPS);
    }
    PrimaryVertexTime estimate{.timePS = centrePS};
    double precision = 0.;
    double logLikelihood = 0.;
    for (const auto i : timed) {
      const auto value = evaluateTime(times[i], centrePS);
      logLikelihood += std::log1p(value.density / value.background());
      if (value.supports()) {
        ++estimate.contributors;
        precision += value.precision / (value.density + value.background());
      }
    }
    if (estimate.valid()) {
      estimate.sigmaPS = 1. / std::sqrt(precision);
      estimate.nominalBC = static_cast<std::int32_t>(bcOfPS(vertex.seed.time));
    }
    return std::pair{estimate, logLikelihood};
  };

  if (std::isfinite(vertex.timeSeedPS)) {
    return fitMode(vertex.timeSeedPS).first;
  }
  TimeDensity density{.firstPS = firstPS};
  for (const auto i : timed) {
    const auto weight = hypothesisWeight(times[i]);
    for (const auto& hypothesis : times[i].hypotheses) {
      if (usableTime(hypothesis)) {
        density.addGaussian(hypothesis.timePS, densitySigma(hypothesis), static_cast<double>(hypothesis.weight) / weight);
      }
    }
  }
  const auto peaks = density.peaks();
  // A single-hit mixture can give several disjoint solutions with similar
  // support. Keep the box when the best sampled modes are indistinguishable.
  constexpr std::size_t kMaxModes = 3;
  std::array<std::pair<PrimaryVertexTime, double>, kMaxModes> modes;
  const auto count = std::min(modes.size(), peaks.size());
  for (std::size_t i = 0; i < count; ++i) {
    modes[i] = fitMode(density.centre(peaks[i]));
  }
  PrimaryVertexTime best;
  double bestScore = 0.;
  for (const auto& [estimate, score] : std::span{modes}.first(count)) {
    if (estimate.valid() && score > bestScore) {
      best = estimate;
      bestScore = score;
    }
  }
  for (const auto& [estimate, score] : std::span{modes}.first(count)) {
    if (estimate.valid() && bestScore - score < std::log(3.) &&
        std::abs(best.timePS - estimate.timePS) >= kPeakSeparationPS) {
      return {};
    }
  }
  return best;
}

std::size_t reassignWithTime(std::span<const PrimaryVertexTrack> tracks, std::span<const PrimaryVertexTrackTime> times,
                             std::span<const std::uint32_t> selected, const PrimaryVertexBeam& beam,
                             std::vector<Candidate>& candidates, std::vector<std::uint32_t>& byZ,
                             std::span<std::uint32_t> owners, detail::TaskArena& arena)
{
  const auto vertexZ = [&](auto i) { return candidates[i].vertex.position[2]; };
  detail::parallelSort(arena, byZ, [&](auto a, auto b) {
    return std::make_tuple(vertexZ(a), a) < std::make_tuple(vertexZ(b), b);
  });
  const auto members = groupMembers(candidates.size(), selected, owners);
  detail::parallelFor(arena, 0, byZ.size(), 32, [&](auto first, auto last) {
    for (auto i = first; i < last; ++i) {
      const auto id = byZ[i];
      candidates[id].time = fitVertexTime(tracks, times, members.of(id), candidates[id]);
    }
  });

  std::vector<std::uint32_t> proposed(owners.begin(), owners.end());
  detail::parallelFor(arena, 0, selected.size(), 256, [&](auto first, auto last) {
    for (auto i = first; i < last; ++i) {
      const auto index = selected[i];
      const auto owner = owners[index];
      if (owner == kNoPrimaryVertex || !candidates[owner].time.valid() || exactlyEqual(hypothesisWeight(times[index]), 0.)) {
        continue;
      }
      const auto& track = tracks[index];
      const auto& current = candidates[owner];
      const auto currentChi2 = Residual{track, current.seed.z}.chi2(current.point);
      const auto currentTimeCost = timeCost(times[index], current.time.timePS, current.time.sigmaPS * current.time.sigmaPS);
      double bestCost = static_cast<double>(currentChi2) + currentTimeCost;
      for (const auto other : zRange(byZ, track.z, kFitWindowCM, vertexZ)) {
        const auto& candidate = candidates[other];
        if (other == owner || !candidate.time.valid() || !contains(track.time, candidate.seed.time)) {
          continue;
        }
        const auto chi2 = Residual{track, candidate.seed.z}.chi2(candidate.point);
        if (chi2 >= 0.F && chi2 < kTukeyChi2) {
          const auto cost = timeCost(times[index], candidate.time.timePS, candidate.time.sigmaPS * candidate.time.sigmaPS);
          if (cost < currentTimeCost && static_cast<double>(chi2) + cost < bestCost) {
            proposed[index] = other;
            bestCost = static_cast<double>(chi2) + cost;
          }
        }
      }
    }
  });

  std::vector<std::size_t> leaving(candidates.size());
  for (const auto i : selected) {
    if (owners[i] != proposed[i]) {
      ++leaving[owners[i]];
    }
  }
  std::vector<bool> changed(candidates.size());
  std::size_t moved = 0;
  for (const auto i : selected) {
    auto& owner = owners[i];
    if (owner != proposed[i] && leaving[owner] + kMinContributors <= candidates[owner].vertex.contributors) {
      changed[owner] = changed[proposed[i]] = true;
      owner = proposed[i];
      ++moved;
    }
  }
  if (moved == 0) {
    return 0;
  }
  const auto assigned = groupMembers(candidates.size(), selected, owners);
  detail::parallelFor(arena, 0, byZ.size(), 32, [&](auto first, auto last) {
    for (auto i = first; i < last; ++i) {
      const auto id = byZ[i];
      if (changed[id]) {
        auto& candidate = candidates[id];
        fit(tracks, assigned.of(id), beam, candidate, FitStart::Assigned);
        candidate.time = fitVertexTime(tracks, times, assigned.of(id), candidate);
      }
    }
  });
  std::erase_if(byZ, [&](auto id) { return candidates[id].vertex.contributors < kMinContributors; });
  return moved;
}

} // namespace

void findPrimaryVertices(std::vector<PrimaryVertexTrack> tracks, const PrimaryVertexBeam& beam, std::int32_t threads,
                         std::vector<PrimaryVertex>& vertices, std::vector<std::uint32_t>& trackToVertex, std::vector<PrimaryVertexTime>& vertexTimes,
                         const PrimaryVertexFitOptions& options, PrimaryVertexFitReport* report)
{
  if (report != nullptr) {
    *report = {};
  }
  vertices.clear();
  vertexTimes.clear();
  trackToVertex.assign(tracks.size(), kNoPrimaryVertex);
  auto* const records = options.candidateRecords;
  if (records != nullptr) {
    records->clear();
  }
  if (options.seedDensity != nullptr) {
    *options.seedDensity << "z_half_bin,z_half_bin_width_cm,first_bc,end_bc,tracks,weight_inv_cm2,peak_bc,peak_z_cm\n";
  }
  if (!options.trackTimes.empty() && options.trackTimes.size() != tracks.size()) {
    throw std::invalid_argument("primary vertex times must use the input track order");
  }
  if (options.fineSeedDensity != nullptr) {
    *options.fineSeedDensity << "candidate,bc,kind,time_ps,z_cm,sigma_ps,weight\n";
  }
  if (!std::isfinite(beam.x) || !std::isfinite(beam.y) || !std::isfinite(beam.sigmaX) || !std::isfinite(beam.sigmaY) ||
      beam.sigmaX <= 0.F || beam.sigmaY <= 0.F || !std::isfinite(beam.sigmaTimePS) || beam.sigmaTimePS < 0.F) {
    throw std::invalid_argument("invalid primary vertex beam line");
  }
  if (tracks.size() < kMinContributors) {
    return;
  }
  const auto marginPS = earlyCollisionMarginPS(beam);
  for (auto& track : tracks) {
    track.time = effectiveTimeBox(track.time, marginPS);
  }
  if (tracks.size() >= kNoPrimaryVertex / 4U) {
    throw std::length_error("too many input tracks for primary vertexing");
  }

  std::vector<std::uint32_t> selected;
  selected.reserve(tracks.size());
  for (std::uint32_t i = 0; i < tracks.size(); ++i) {
    // A real detector's perigee z is well inside this integer binning range.
    constexpr std::int32_t maxBin = std::numeric_limits<std::int32_t>::max() / 4;
    constexpr Scalar maxZ = static_cast<Scalar>(maxBin) * kSeedBinCM;
    if (usable(tracks[i], beam) && std::abs(tracks[i].z) < maxZ) {
      selected.push_back(i);
    }
  }
  if (selected.size() < kMinContributors) {
    return;
  }

  detail::TaskArena arena{threads};
  using Clock = std::chrono::steady_clock;
  auto stageStart = Clock::now();
  const auto lap = [&](double PrimaryVertexFitReport::* seconds) {
    const auto now = Clock::now();
    if (report != nullptr) {
      report->*seconds += std::chrono::duration<double>(now - stageStart).count();
    }
    stageStart = now;
  };
  const auto trackZ = [&](auto index) { return tracks[index].z; };
  detail::parallelSort(arena, selected, [&](auto a, auto b) {
    return std::make_tuple(trackZ(a), a) < std::make_tuple(trackZ(b), b);
  });
  // Peeling: each round seeds on the tracks no kept candidate accepts yet, so
  // a small collision under a larger one's plateau gets its own peak. A round
  // that keeps a candidate removes at least its contributors from the pool.
  std::vector<Candidate> candidates;
  std::vector<std::uint32_t> byZ; ///< kept candidates by z
  const auto vertexZ = [&](auto index) { return candidates[index].vertex.position[2]; };
  const auto accepts = [&](const Candidate& candidate, std::uint32_t index) {
    const auto& track = tracks[index];
    return contains(track.time, candidate.seed.time) && acceptsInSpace(track, candidate);
  };
  auto pool = selected;
  for (std::uint32_t round = 0; pool.size() >= kMinContributors; ++round) {
    const auto seeds = makeSeeds(tracks, pool, round == 0 ? options.seedDensity : nullptr);
    if (report != nullptr) {
      report->seeds += seeds.size();
      report->rounds = round + 1;
    }
    lap(&PrimaryVertexFitReport::seedSeconds);
    const auto first = static_cast<std::uint32_t>(candidates.size());
    candidates.resize(first + seeds.size());
    detail::parallelFor(arena, 0, seeds.size(), 32, [&](auto begin, auto end) {
      std::vector<std::pair<std::uint32_t, std::int64_t>> edges;
      for (auto i = begin; i < end; ++i) {
        auto& candidate = candidates[first + i];
        candidate.seed = seeds[i];
        candidate.round = round;
        const auto window = zRange(pool, seeds[i].z, kFitWindowCM, trackZ);
        fit(tracks, window, beam, candidate, FitStart::SeedTracks);
        if (candidate.vertex.contributors >= kMinContributors) {
          const auto bc = bestSupportedBC(tracks, window, candidate, edges);
          if (psOfBC(bc) != candidate.seed.time) {
            candidate.seed.time = static_cast<std::uint32_t>(psOfBC(bc));
            fit(tracks, window, beam, candidate, FitStart::Assigned);
          }
        }
      }
    });
    if (records != nullptr) {
      records->resize(candidates.size());
      for (auto i = first; i < candidates.size(); ++i) {
        const auto& seed = seeds[i - first]; // the BC of the candidate's may have moved
        const auto& vertex = candidates[i].vertex;
        (*records)[i] = {
          .seedZ = seed.z,
          .seedBC = static_cast<std::uint32_t>(bcOfPS(seed.time)),
          .seedTracks = seed.tracks,
          .seedWeight = seed.weight,
          .plateau = seed.plateau,
          .round = round,
          .firstZ = vertex.position[2],
          .firstVarianceZ = vertex.covariance[5],
          .firstContributors = vertex.contributors,
          .firstSeedTracks = candidates[i].seedTracksHeld,
          .firstBC = vertex.bc,
        };
      }
    }
    std::vector<std::uint32_t> fresh;
    for (auto i = first; i < candidates.size(); ++i) {
      if (candidates[i].vertex.contributors >= kMinContributors) {
        fresh.push_back(i);
      }
    }
    detail::parallelSort(arena, fresh, [&](auto a, auto b) {
      const auto& lhs = candidates[a].vertex;
      const auto& rhs = candidates[b].vertex;
      return std::make_tuple(rhs.contributors, lhs.chi2, a) < std::make_tuple(lhs.contributors, rhs.chi2, b);
    });
    // Every candidate of this round in z order, beside the earlier rounds'
    // kept ones; the strongest of this round decide first.
    auto neighbourhood = byZ;
    neighbourhood.insert(neighbourhood.end(), fresh.begin(), fresh.end());
    detail::parallelSort(arena, neighbourhood, [&](auto a, auto b) {
      return std::make_tuple(vertexZ(a), a) < std::make_tuple(vertexZ(b), b);
    });
    const auto transverse = maxTransverse(candidates, neighbourhood);
    Scalar maxVarianceZ = 0.F;
    for (const auto j : neighbourhood) {
      maxVarianceZ = std::max(maxVarianceZ, candidates[j].vertex.covariance[5]);
    }
    // The neighbours that can pass a test below: compatible positions, the
    // fit window, or three quarters of the contributors shared, each within
    // its reach of both. Tracks of millimetre z resolution reach well beyond
    // the window.
    std::vector<Scalar> radii(fresh.size());
    detail::parallelFor(arena, 0, fresh.size(), 32, [&](auto begin, auto end) {
      std::vector<Scalar> reaches;
      for (auto f = begin; f < end; ++f) {
        const auto& candidate = candidates[fresh[f]];
        reaches.clear();
        for (const auto index : zRange(pool, candidate.seed.z, kFitWindowCM, trackZ)) {
          if (contains(tracks[index].time, candidate.seed.time) && acceptsInSpace(tracks[index], candidate)) {
            reaches.push_back(reachOf(tracks[index], transverse));
          }
        }
        auto& radius = radii[f];
        radius = std::max(kFitWindowCM, 3.F * std::sqrt(candidate.vertex.covariance[5] + maxVarianceZ));
        const auto shared = std::min<std::size_t>(reaches.size(), requiredShared(candidate.vertex.contributors));
        if (shared > 0U) {
          std::ranges::nth_element(reaches, reaches.begin() + static_cast<std::ptrdiff_t>(shared - 1U), std::greater{});
          radius = std::max(radius, 2.F * reaches[shared - 1U]);
        }
      }
    });
    bool anyKept = false;
    for (std::size_t f = 0; f < fresh.size(); ++f) {
      const auto i = fresh[f];
      auto& candidate = candidates[i];
      const auto& vertex = candidate.vertex;
      // A weaker candidate goes when, at a common BC, its position is
      // compatible with a kept one or three quarters of its tracks are that
      // one's too: two fits to largely the same tracks can differ by much more
      // than their errors. Without a common BC, shared tracks only say that
      // their boxes span both. A later round's candidate whose box contains
      // the BC of an earlier one, within its fit window, is made of the tracks
      // that one rejected: silicon-only debris takes a BC of its box at random.
      // Collisions that close in z and time are the fine time's.
      const auto neighbours = zRange(neighbourhood, vertexZ(i), radii[f], vertexZ);
      const auto duplicate = std::ranges::find_if(neighbours, [&](auto j) {
        const auto& other = candidates[j];
        const auto lo = std::max(vertex.time.lower(), other.vertex.time.lower());
        const auto hi = std::min(vertex.time.upper(), other.vertex.time.upper());
        if (!other.kept || bcOfPS(lo) >= bcOfPS(hi)) {
          return false;
        }
        const auto dz = vertexZ(i) - vertexZ(j);
        if (dz * dz <= 9.F * (vertex.covariance[5] + other.vertex.covariance[5]) ||
            (other.round < round && contains(vertex.time, other.seed.time) && std::abs(dz) <= kFitWindowCM)) {
          return true;
        }
        return sameSupport(tracks, zRange(pool, candidate.seed.z, kFitWindowCM, trackZ), candidate, other);
      });
      candidate.kept = duplicate == neighbours.end();
      anyKept |= candidate.kept;
      if (!candidate.kept && records != nullptr) {
        (*records)[i].suppressedBy = *duplicate;
      }
    }
    lap(&PrimaryVertexFitReport::fitSeconds);
    if (!anyKept) {
      break;
    }
    // Suppression moves no candidate: the survivors stay in z order.
    std::vector<std::uint32_t> kept;
    byZ.clear();
    for (const auto j : neighbourhood) {
      if (candidates[j].kept) {
        byZ.push_back(j);
        if (candidates[j].round == round) {
          kept.push_back(j);
        }
      }
    }
    std::vector<char> claimed(pool.size(), 0);
    detail::parallelFor(arena, 0, pool.size(), 256, [&](auto begin, auto end) {
      for (auto i = begin; i < end; ++i) {
        const auto neighbours = zRange(kept, tracks[pool[i]].z, kFitWindowCM, vertexZ);
        claimed[i] = std::ranges::any_of(neighbours, [&](auto j) { return accepts(candidates[j], pool[i]); });
      }
    });
    std::size_t out = 0;
    for (std::size_t i = 0; i < pool.size(); ++i) {
      if (claimed[i] == 0) {
        pool[out++] = pool[i];
      }
    }
    pool.resize(out);
  }

  if (byZ.empty()) {
    return;
  }
  if (report != nullptr) {
    report->candidates = byZ.size();
  }
  // A track compatible with several candidates goes to the most probable:
  // its likelihood times the candidate's share of the tracks, its weight.
  // Where the chi2 hardly differs, as for two candidates a few resolutions
  // apart, the larger one takes the track.
  std::vector<Scalar> logWeight(candidates.size());
  for (const auto j : byZ) {
    logWeight[j] = 2.F * std::log(candidates[j].vertex.weight);
  }
  detail::parallelFor(arena, 0, selected.size(), 256, [&](auto first, auto last) {
    for (auto i = first; i < last; ++i) {
      const auto index = selected[i];
      const auto& track = tracks[index];
      auto best = std::numeric_limits<Scalar>::infinity();
      for (const auto j : zRange(byZ, track.z, kFitWindowCM, vertexZ)) {
        const auto& candidate = candidates[j];
        if (contains(track.time, candidate.seed.time)) {
          const auto chi2 = Residual{track, candidate.seed.z}.chi2(candidate.point);
          if (chi2 >= 0.F && chi2 < kTukeyChi2 && chi2 - logWeight[j] < best) {
            best = chi2 - logWeight[j];
            trackToVertex[index] = j;
          }
        }
      }
    }
  });

  // Preserve track order within each group for a deterministic fit.
  const auto members = groupMembers(candidates.size(), selected, trackToVertex);
  detail::parallelFor(arena, 0, byZ.size(), 32, [&](auto first, auto last) {
    for (auto i = first; i < last; ++i) {
      const auto id = byZ[i];
      fit(tracks, members.of(id), beam, candidates[id], FitStart::Assigned);
    }
  });

  std::erase_if(byZ, [&](auto index) { return candidates[index].vertex.contributors < kMinContributors; });
  lap(&PrimaryVertexFitReport::assignSeconds);
  if (!options.trackTimes.empty()) {
    const auto splits = refineTimeSeeds(tracks, beam, selected, members.indices, members.offsets, options.trackTimes,
                                        candidates, byZ, trackToVertex, options.fineSeedDensity);
    const auto moved = reassignWithTime(tracks, options.trackTimes, selected, beam, candidates, byZ, trackToVertex, arena);
    if (report != nullptr) {
      report->timeSplits = splits;
      report->timeReassignments = moved;
    }
  }
  lap(&PrimaryVertexFitReport::timeSeconds);
  detail::parallelSort(arena, byZ, [&](auto a, auto b) {
    const auto& lhs = candidates[a].vertex;
    const auto& rhs = candidates[b].vertex;
    return std::tie(lhs.time.start, lhs.position[2], a) < std::tie(rhs.time.start, rhs.position[2], b);
  });
  std::vector<std::uint32_t> outputIndex(candidates.size(), kNoPrimaryVertex);
  vertices.reserve(byZ.size());
  if (!options.trackTimes.empty()) {
    vertexTimes.reserve(byZ.size());
  }
  for (const auto index : byZ) {
    outputIndex[index] = static_cast<std::uint32_t>(vertices.size());
    vertices.push_back(candidates[index].vertex);
    if (!options.trackTimes.empty()) {
      vertexTimes.push_back(candidates[index].time);
    }
  }
  for (const auto index : selected) {
    auto& owner = trackToVertex[index];
    if (owner != kNoPrimaryVertex) {
      const auto& candidate = candidates[owner];
      const auto chi2 = Residual{tracks[index], candidate.seed.z}.chi2(candidate.point);
      owner = tukeyWeight(chi2, kTukeyChi2) > 0.F ? outputIndex[owner] : kNoPrimaryVertex;
    }
  }
  if (records != nullptr) {
    records->resize(candidates.size());
    for (std::size_t i = 0; i < candidates.size(); ++i) {
      auto& record = (*records)[i];
      record.parent = candidates[i].parent;
      record.finalContributors = record.suppressedBy == kNoPrimaryVertex ? candidates[i].vertex.contributors : 0U;
      record.output = outputIndex[i];
    }
  }
}

} // namespace o2::gtrk
