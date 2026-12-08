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

#ifndef ALICEO2_CADSUPPORT_IRISBOUNDEDVACUUM_H
#define ALICEO2_CADSUPPORT_IRISBOUNDEDVACUUM_H

#include <TGeoCompositeShape.h>

#include <memory>
#include <mutex>

class TGeoSubtraction;

/// Vacuum bore with a transient index over the CAD cutouts.
/// Keep the global class name and ROOT version for existing IRIS fixtures.
/// Directional queries and normals use the stored TGeo subtraction.
class IrisBoundedVacuum final : public TGeoCompositeShape
{
 public:
  IrisBoundedVacuum();
  explicit IrisBoundedVacuum(const TGeoCompositeShape& original);
  ~IrisBoundedVacuum() override;

  Bool_t Contains(const Double_t* point) const override;
  Double_t Safety(const Double_t* point, Bool_t inside = kTRUE) const override;
  int CutCount() const;

 private:
  struct Tree;
  const Tree* cuts(const TGeoSubtraction& subtraction) const;
  mutable std::once_flag mBuildOnce;         //!
  mutable std::unique_ptr<const Tree> mTree; //!

  ClassDefOverride(IrisBoundedVacuum, 1);
};

#endif
