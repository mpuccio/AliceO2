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

#ifndef GTRK_TRACKING_PRIMARYVERTEXPROJECTION_H_
#define GTRK_TRACKING_PRIMARYVERTEXPROJECTION_H_

#include "GenericTracking/Tracking/HypothesisRefit.h"
#include "GenericTracking/Tracking/PrimaryVertex.h"

namespace o2::gtrk
{

/// Carry a successful inward fit and its covariance through the material
/// to the perigee plane. The caller supplies the time box used for vertexing.
template <class Material>
[[nodiscard]] GPUdi() PrimaryVertexTrack projectPrimaryVertexTrack(const Propagator& prop, const Material& material, const TrackingSurface& from,
                                                                   BoundTrackState state, TimeEstPS time, const PrimaryVertexBeam& beam)
{
  if (time.lower() >= time.upper()) {
    return {};
  }
  const auto plane = detail::hypothesis::perigeePlaneOf(prop, state, from, beam.x, beam.y);
  if (detail::hypothesis::carryStateInward(prop, material, from, plane, state) != PropagationStatus::kOk) {
    return {};
  }
  Scalar sinTheta = 0.F;
  Scalar cosTheta = 0.F;
  sincosOf(state.theta(), sinTheta, cosTheta);
  return {
    .time = time,
    .d0 = state.loc0(),
    .z = state.loc1(),
    .varianceD = state.variance(kLoc0),
    .varianceZ = state.variance(kLoc1),
    .covarianceDZ = state.covAt(kLoc0, kLoc1),
    .cosPhi = plane.normal[0],
    .sinPhi = plane.normal[1],
    .cotTheta = cosTheta / sinTheta,
  };
}

} // namespace o2::gtrk

#endif // GTRK_TRACKING_PRIMARYVERTEXPROJECTION_H_
