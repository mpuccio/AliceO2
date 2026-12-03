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

/// \file TrackTime.h
/// \brief A track's time under a mass hypothesis, from its precisely timed
///        measurements, on its fixed spatial fit.
///
/// The tracking's state has no time (BoundTrackState.h): a readout frame's
/// box says nothing about where in the frame a particle passed, and the
/// tracking fits every track as a pion, under which a kaon's or a proton's
/// time is off by up to many times a TOF hit's resolution. This is the time
/// after the tracking, under a hypothesis supplied from outside: the mass hypotheses
/// share one pion spatial refit.
///
/// The model. A track's time at a reference surface R is t; a timed
/// measurement k reads
///
///     t_k = t + tau_k(x_R) + e_k,      e_k ~ N(0, sigma_k^2)
///
/// with tau_k the flight from R to k under the hypothesis -- the integral of
/// ds / (beta c) along the propagation, the momentum stepping down with the
/// hypothesis's energy loss -- and x_R the fitted parameters at R, of
/// covariance C. Linearised about the fit, tau_k(x_R + dx) = tau_k + G_k dx,
/// with G_k the time row a step's Jacobian carries (`flightTimes`).
/// Marginalising dx, the residuals r_k = t_k - tau_k are t plus a Gaussian of
/// covariance V = diag(sigma_k^2) + G C G^T: the time is their generalised
/// least-squares mean (`estimateTrackTime`). This is exactly the time, its
/// variance and its chi2 that the six-parameter Kalman filter with time as a
/// diffuse sixth parameter would give; what it does not give is that
/// filter's update of x_R, which under the wrong hypothesis would be a
/// momentum bias. Space never depends on time (the step's Jacobian is block
/// triangular), so nothing else of that filter is missing.
///
/// The path change from multiple scattering is second order in its angle.
/// The model omits that contribution to the time variance. The mass enters only as `Propagator::
/// massGeV`; a unit charge is assumed.

#ifndef GTRK_TRACKING_TRACKTIME_H_
#define GTRK_TRACKING_TRACKTIME_H_

#include "GenericTracking/Base/ElementaryMath.h"
#include "GenericTracking/Tracking/BoundTrackState.h"
#include "GenericTracking/Tracking/CovarianceTransport.h"
#include "GenericTracking/Tracking/Definitions.h"
#include "GenericTracking/Tracking/Measurement.h"
#include "GenericTracking/Tracking/Propagator.h"
#include "GenericTracking/Tracking/TrackFitterUtils.h"
#include "GenericTracking/Tracking/TrackingSurface.h"

#include "CommonConstants/PhysicsConstants.h"
#include "GPUCommonMath.h"

#include <cstdint>

namespace o2::gtrk
{

/// The most timed measurements one track carries into the time (the iTOF
/// and the oTOF today, and room for an overlap or a precise TRK layer).
inline constexpr std::int32_t kMaxTimedMeasurements = 4;

/// 1 / beta at \a qOverP for a particle of mass \a massGeV and unit charge.
GPUhdi() GPUAlwaysInline() ExactScalar inverseBeta(ExactScalar qOverP, ExactScalar massGeV)
{
  const ExactScalar mq = massGeV * qOverP;
  return sqrtOf(ExactScalar(1) + (mq * mq));
}

/// d(1 / beta) / d(q/p).
GPUhdi() GPUAlwaysInline() ExactScalar inverseBetaDerivative(ExactScalar qOverP, ExactScalar massGeV)
{
  return massGeV * massGeV * qOverP / inverseBeta(qOverP, massGeV);
}

/// The path of a step into measurement k held by a state on k's own surface
/// (an anchor): the signed path [cm] from the plane of measurement k - 1 to
/// the anchor, along the anchor's helix, and that crossing's status. An
/// out-of-bounds crossing still has its path.
struct AnchoredPath {
  Scalar pathCM = 0.F;
  PropagationStatus status = PropagationStatus::kOk;
};

/// \a anchor's path from \a previous, the plane of the measurement before
/// its own (`AnchoredPath`).
template <DetectorLayout Det>
GPUdi() AnchoredPath anchoredPath(const Propagator& prop, const TrackingGeometry<Det>& geometry, const BoundParameters& anchor, const TrackingSurface& previous)
{
  BoundParameters back = anchor;
  const auto pathed = propagate(prop, back, TrackingSurface(geometry.planeOf(anchor)), previous, PropagationDirection::kBackward);
  return {.pathCM = -pathed.pathLength, .status = pathed.status == PropagationStatus::kOutOfBounds ? PropagationStatus::kOk : pathed.status};
}

/// The flight under one hypothesis from a reference state to each timed
/// measurement of a chain (`flightTimes`), in chain order.
struct FlightTimes {
  Scalar flightNS[kMaxTimedMeasurements]{};                ///< tau_k [ns]
  Scalar pathCM[kMaxTimedMeasurements]{};                  ///< the signed path from the reference [cm]
  Scalar gradient[kMaxTimedMeasurements][kNBoundParams]{}; ///< G_k = d tau_k / d x_R [ns per parameter unit]
  /// The momentum on arrival at each timed measurement [GeV]: after the
  /// hypothesis's energy loss on the way.
  Scalar momentumGeV[kMaxTimedMeasurements]{};
  std::int32_t count = 0;
  PropagationStatus status = PropagationStatus::kNotFinite;
  std::int32_t failedMeasurement = -1; ///< the chain index the walk stopped at
};

/// The flights from \a reference on \a referencePlane, along the momentum,
/// through \a chain's \a n measurements in path order (an array or a
/// `RowChain`) -- every one of them,
/// so that the material and the energy loss are the fit's steps -- to the
/// measurements \a timed names (bit i: chain[i]), under the hypothesis
/// `prop.massGeV`.
///
/// The reference lies before chain[0] (the perigee plane, typically), and
/// the first step's material is \a material's along the straight segment
/// (as `refitWithHypothesis` carries the state there); every later step's is
/// the fit's (`stepMaterial`). The parameters are propagated, never updated:
/// the flight is the fitted trajectory's, and its error through G and C.
///
/// Per step of path s, the flight is s (1/beta_0 + 1/beta_1) / (2 c), at the
/// momenta before and after the step's mean energy loss (the fit applies the
/// loss once per step); its derivatives with respect to the step's start are
/// (1/beta) / c ds/dx, plus the momentum's through 1/beta. The chain rule over
/// the steps' Jacobians (the theta row the identity, q/p's the energy loss's
/// derivative dq1/dq0) carries them back to the reference. The loss's
/// dependence on the path through the material is left out: a second-order
/// change of a small correction.
///
/// With \a anchored -- each step's path from an anchor, the fit's filtered
/// state on the measurement's own surface (`anchoredPath`; anchored[0] is not
/// read) -- each step's *path* into measurement k is the anchor's, not the
/// reference's extrapolation: the scattering the extrapolation
/// cannot know moves a crossing across a plane the track meets at an angle,
/// which changes the path to it at first order. The momentum, and so
/// 1/beta, stays the hypothesis's walk. The anchors hold an anchored step's
/// path, so its time row is its momentum's alone: the extrapolation's path
/// derivative is what the anchors take out. Past the first step only the
/// q/p column of the chain survives, d(q/p) / d(q/p at the reference), so an
/// anchored flight carries that one product and propagates without a
/// Jacobian.
template <DetectorLayout Det, typename Material, typename Chain>
GPUdi() FlightTimes flightTimes(const Propagator& prop, const TrackingGeometry<Det>& geometry, const Material& material, const BoundParameters& reference, const TrackingSurface& referencePlane, const Chain& chain, std::int32_t n, std::uint64_t timed, const AnchoredPath* anchored = nullptr)
{
  FlightTimes out;
  out.status = PropagationStatus::kOk;
  const ExactScalar mass = prop.massGeV;
  const ExactScalar invC = ExactScalar(1) / static_cast<ExactScalar>(o2::constants::physics::LightSpeedCm2NS);

  BoundParameters state = reference;
  // d(state) / d(reference), row-major.
  ExactScalar jac[kNBoundParams][kNBoundParams]{};
  for (std::int32_t i = 0; i < kNBoundParams; ++i) {
    jac[i][i] = 1.;
  }
  // With anchored paths, jac stays the identity of the first step and this carries
  // its q/p row for the anchored ones.
  ExactScalar qOverPScale = 1.;
  ExactScalar flight = 0.;
  ExactScalar path = 0.;
  ExactScalar gradient[kNBoundParams]{};

  for (std::int32_t i = 0; i < n && i < 64 && (timed >> i) != 0U; ++i) {
    const Measurement measurement = chain[i];
    const TrackingSurface from = i == 0 ? referencePlane : TrackingSurface(geometry.planeOf(state));
    const TrackingSurface to = geometry.planeOf(measurement);

    Scalar start[3]{};
    surfaceToGlobal(from, state.loc0(), state.loc1(), start);
    const ExactScalar qOverP0 = state.qOverP();
    const bool held = anchored != nullptr && i > 0;
    SolenoidJacobian step;
    PropagationResult result;
    Scalar dsdx[kNBoundParams]{};
    PropagationStatus status;
    if (held) {
      // The crossing jacobianAnalytic takes: an out-of-bounds one, past the
      // same incidence test.
      result = propagate(prop, state, from, to, PropagationDirection::kForward);
      status = result.status == PropagationStatus::kOutOfBounds ? PropagationStatus::kOk : result.status;
    } else {
      status = jacobianAnalytic(prop, state, from, to, PropagationDirection::kForward, step, &state, &result, dsdx);
    }
    if (status != PropagationStatus::kOk) {
      out.status = status;
      out.failedMeasurement = i;
      return out;
    }
    Scalar end[3]{};
    surfaceToGlobal(to, state.loc0(), state.loc1(), end);
    const auto stepped = i > 0 && from.layer == to.layer
                           ? LinkStep{.found = true}
                           : material.segment(from.layer, start, to.layer, end);
    if (!stepped.found) {
      out.status = PropagationStatus::kNoMaterial;
      out.failedMeasurement = i;
      return out;
    }
    Scalar lossQOverP = state.qOverP();
    Scalar straggling = 0.F;
    if (!detail::applyEnergyLoss(prop, stepped.xRho, PropagationDirection::kForward, lossQOverP, state, straggling)) {
      out.status = PropagationStatus::kStopped;
      out.failedMeasurement = i;
      return out;
    }
    const ExactScalar qOverP1 = state.qOverP();
    // dq1/dq0: the loss's own momentum dependence (dE/dx ~ 1/beta^2 for a
    // slow particle), by a central difference of the same loss.
    ExactScalar scale = qOverP1 / qOverP0;
    if (o2::gpu::GPUCommonMath::Abs(stepped.xRho) > 0.F) {
      constexpr Scalar kDelta = 1e-3F;
      const Scalar up = static_cast<Scalar>(qOverP0) * (1.F + kDelta);
      const Scalar down = static_cast<Scalar>(qOverP0) * (1.F - kDelta);
      const auto lossUp = energyLoss(up, lossMassGeV(prop), prop.absCharge, -stepped.xRho);
      const auto lossDown = energyLoss(down, lossMassGeV(prop), prop.absCharge, -stepped.xRho);
      if (lossUp.ok && lossDown.ok) {
        scale = (static_cast<ExactScalar>(up) * static_cast<ExactScalar>(lossUp.momentumScale) - static_cast<ExactScalar>(down) * static_cast<ExactScalar>(lossDown.momentumScale)) / (static_cast<ExactScalar>(up) - static_cast<ExactScalar>(down));
      }
    }

    ExactScalar s = result.pathLength;
    if (held) {
      if (anchored[i].status != PropagationStatus::kOk) {
        out.status = anchored[i].status;
        out.failedMeasurement = i;
        return out;
      }
      s = anchored[i].pathCM;
    }
    const ExactScalar invBetaMean = ExactScalar(0.5) * (inverseBeta(qOverP0, mass) + inverseBeta(qOverP1, mass));
    flight += s * invBetaMean * invC;
    path += s;

    // d(flight of this step) / d(the step's start), then to the reference.
    ExactScalar local[kNBoundParams]{};
    if (!held) {
      for (std::int32_t x = 0; x < kNBoundParams; ++x) {
        local[x] = invBetaMean * invC * static_cast<ExactScalar>(dsdx[x]);
      }
    }
    local[kQOverP] += s * invC * ExactScalar(0.5) * (inverseBetaDerivative(qOverP0, mass) + (inverseBetaDerivative(qOverP1, mass) * scale));
    if (held) {
      gradient[kQOverP] += local[kQOverP] * qOverPScale;
    } else {
      for (std::int32_t x = 0; x < kNBoundParams; ++x) {
        for (std::int32_t k = 0; k < kNBoundParams; ++k) {
          gradient[x] += local[k] * jac[k][x];
        }
      }
    }

    // The step's Jacobian times the running one: rows loc0, loc1, phi from
    // the transport, theta conserved, q/p scaled by the energy loss.
    if (anchored != nullptr) {
      qOverPScale *= scale;
    } else {
      ExactScalar next[kNBoundParams][kNBoundParams]{};
      const Scalar* rows[3] = {step.loc0, step.loc1, step.phi};
      for (std::int32_t r = 0; r < 3; ++r) {
        for (std::int32_t x = 0; x < kNBoundParams; ++x) {
          for (std::int32_t k = 0; k < kNBoundParams; ++k) {
            next[r][x] += static_cast<ExactScalar>(rows[r][k]) * jac[k][x];
          }
        }
      }
      for (std::int32_t x = 0; x < kNBoundParams; ++x) {
        next[kTheta][x] = jac[kTheta][x];
        next[kQOverP][x] = scale * jac[kQOverP][x];
      }
      for (std::int32_t r = 0; r < kNBoundParams; ++r) {
        for (std::int32_t x = 0; x < kNBoundParams; ++x) {
          jac[r][x] = next[r][x];
        }
      }
    }

    if (((timed >> i) & 1U) != 0U) {
      if (out.count == kMaxTimedMeasurements) {
        out.status = PropagationStatus::kNotFinite;
        out.failedMeasurement = i;
        return out;
      }
      out.flightNS[out.count] = static_cast<Scalar>(flight);
      out.pathCM[out.count] = static_cast<Scalar>(path);
      out.momentumGeV[out.count] = static_cast<Scalar>(ExactScalar(1) / o2::gpu::GPUCommonMath::Abs(qOverP1));
      for (std::int32_t x = 0; x < kNBoundParams; ++x) {
        out.gradient[out.count][x] = static_cast<Scalar>(gradient[x]);
      }
      ++out.count;
    }
  }
  return out;
}

/// One timed measurement as the time takes it: its time [ns] from the
/// track's own origin (`timedMeasurementNS`), the layer's offset subtracted,
/// and its variance [ns^2].
struct TimedMeasurement {
  Scalar timeNS = 0.F;
  Scalar varianceNS2 = 0.F;
};

/// The time [ns] of a measurement timed per hit, from \a originPS: its box's
/// upper edge, where a hit-timed layer's producer puts the hit's time
/// (TRKFT3TOF: the box is the bunch crossing ending at the hit). Formed in
/// 64-bit integer picoseconds, so that a float never holds a time from the
/// timeframe's start.
template <typename Row>
[[nodiscard]] GPUhdi() GPUAlwaysInline() Scalar timedMeasurementNS(const Row& row, std::uint32_t originPS)
{
  const std::int64_t ps = static_cast<std::int64_t>(row.timePS) + static_cast<std::int64_t>(row.widthPS) - static_cast<std::int64_t>(originPS);
  return static_cast<Scalar>(ps) * 1e-3F;
}

/// A track's time at the reference under one hypothesis (`estimateTrackTime`).
struct TrackTime {
  Scalar timeNS = 0.F;      ///< t at the reference [ns from the origin]
  Scalar varianceNS2 = 0.F; ///< its variance [ns^2]
  /// The residuals' chi2 about it, n - 1 degrees of freedom (n with a prior):
  /// the hypothesis's test. A single measurement is all t and tests nothing.
  Scalar chi2 = 0.F;
  std::int32_t ndf = -1;
  Scalar intervalVarianceNS2 = 0.F; ///< variance of the measured time difference when two hits are used
  /// cov(t, x_R): the time's covariance with the reference parameters it was
  /// formed on, which the time does not update [ns per parameter unit]. A
  /// four-dimensional vertex fit taking (x_R, t) needs it.
  Scalar covState[kNBoundParams]{};
  bool ok = false;
};

/// The time at the reference of a track whose \a flight (`flightTimes`) and
/// fitted covariance \a cov at the reference are given, from its
/// \a flight.count timed \a measurements, and optionally a \a prior time at
/// the reference itself (a vertex's, the flight to it already taken off):
/// the generalised least-squares mean of the residuals t_k - tau_k under
/// V = diag(sigma_k^2) + G C G^T, which correlates the measurements through
/// the shared path and momentum. Not ok if nothing is measured or V is not
/// positive definite.
GPUhdi() TrackTime estimateTrackTime(const FlightTimes& flight, const TimedMeasurement* measurements, const Scalar (&cov)[kBoundCovSize], const TimedMeasurement* prior = nullptr)
{
  constexpr std::int32_t kMax = kMaxTimedMeasurements + 1;
  TrackTime out;
  const std::int32_t n = flight.count + (prior != nullptr ? 1 : 0);
  if (n == 0) {
    return out;
  }
  ExactScalar residual[kMax]{};
  ExactScalar gradient[kMax][kNBoundParams]{};
  ExactScalar variance[kMax]{};
  for (std::int32_t k = 0; k < flight.count; ++k) {
    residual[k] = static_cast<ExactScalar>(measurements[k].timeNS) - static_cast<ExactScalar>(flight.flightNS[k]);
    variance[k] = measurements[k].varianceNS2;
    for (std::int32_t x = 0; x < kNBoundParams; ++x) {
      gradient[k][x] = flight.gradient[k][x];
    }
  }
  if (prior != nullptr) {
    residual[n - 1] = prior->timeNS;
    variance[n - 1] = prior->varianceNS2;
  }

  // GC = G C, then V = diag + GC G^T.
  ExactScalar gc[kMax][kNBoundParams]{};
  for (std::int32_t k = 0; k < n; ++k) {
    for (std::int32_t x = 0; x < kNBoundParams; ++x) {
      for (std::int32_t y = 0; y < kNBoundParams; ++y) {
        gc[k][x] += gradient[k][y] * static_cast<ExactScalar>(cov[covIndex(y, x)]);
      }
    }
  }
  ExactScalar v[kMax][kMax]{};
  for (std::int32_t a = 0; a < n; ++a) {
    for (std::int32_t b = 0; b <= a; ++b) {
      ExactScalar sum = a == b ? variance[a] : ExactScalar(0);
      for (std::int32_t x = 0; x < kNBoundParams; ++x) {
        sum += gc[a][x] * gradient[b][x];
      }
      v[a][b] = sum;
      v[b][a] = sum;
    }
  }

  // Cholesky V = L L^T, then u = V^-1 1 and w = V^-1 r.
  ExactScalar l[kMax][kMax]{};
  for (std::int32_t a = 0; a < n; ++a) {
    for (std::int32_t b = 0; b <= a; ++b) {
      ExactScalar sum = v[a][b];
      for (std::int32_t k = 0; k < b; ++k) {
        sum -= l[a][k] * l[b][k];
      }
      if (a == b) {
        if (!(sum > ExactScalar(0))) {
          return out;
        }
        l[a][a] = sqrtOf(sum);
      } else {
        l[a][b] = sum / l[b][b];
      }
    }
  }
  auto solve = [&](const ExactScalar* rhs, ExactScalar* x) {
    ExactScalar y[kMax]{};
    for (std::int32_t a = 0; a < n; ++a) {
      ExactScalar sum = rhs[a];
      for (std::int32_t k = 0; k < a; ++k) {
        sum -= l[a][k] * y[k];
      }
      y[a] = sum / l[a][a];
    }
    for (std::int32_t a = n - 1; a >= 0; --a) {
      ExactScalar sum = y[a];
      for (std::int32_t k = a + 1; k < n; ++k) {
        sum -= l[k][a] * x[k];
      }
      x[a] = sum / l[a][a];
    }
  };
  ExactScalar ones[kMax]{};
  for (std::int32_t a = 0; a < n; ++a) {
    ones[a] = 1.;
  }
  ExactScalar u[kMax]{};
  ExactScalar w[kMax]{};
  solve(ones, u);
  solve(residual, w);
  ExactScalar sumU = 0.;
  ExactScalar sumW = 0.;
  ExactScalar rw = 0.;
  for (std::int32_t a = 0; a < n; ++a) {
    sumU += u[a];
    sumW += w[a];
    rw += residual[a] * w[a];
  }
  if (!(sumU > ExactScalar(0))) {
    return out;
  }
  const ExactScalar time = sumW / sumU;
  out.timeNS = static_cast<Scalar>(time);
  out.varianceNS2 = static_cast<Scalar>(ExactScalar(1) / sumU);
  const ExactScalar chi2 = rw - (sumW * sumW / sumU);
  out.chi2 = static_cast<Scalar>(chi2 > ExactScalar(0) ? chi2 : ExactScalar(0));
  out.ndf = n - 1;
  if (flight.count == 2 && prior == nullptr) {
    const auto delta = l[1][0] - l[0][0];
    out.intervalVarianceNS2 = static_cast<Scalar>(delta * delta + l[1][1] * l[1][1]);
  }
  // t - t_true = sum_k (u_k / sumU) (e_k - G_k dx): cov with x_R is -(u/sumU)^T G C.
  for (std::int32_t x = 0; x < kNBoundParams; ++x) {
    ExactScalar sum = 0.;
    for (std::int32_t a = 0; a < n; ++a) {
      sum -= u[a] * gc[a][x];
    }
    out.covState[x] = static_cast<Scalar>(sum / sumU);
  }
  out.ok = true;
  return out;
}

} // namespace o2::gtrk

#endif // GTRK_TRACKING_TRACKTIME_H_
