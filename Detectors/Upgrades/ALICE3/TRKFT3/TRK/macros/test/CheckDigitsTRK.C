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

/// \file CheckDigits.C
/// \brief Simple macro to check TRK digits

#include <TCanvas.h>
#include <TFile.h>
#include <TH2F.h>
#include <TNtuple.h>
#include <TString.h>
#include <TTree.h>
#include <TLine.h>
#include <TStyle.h>

#include "TRKBase/SegmentationChip.h"
#include "TRKBase/GeometryTGeo.h"
#include "DataFormatsTRKFT3/Digit.h"
#include "DataFormatsTRKFT3/Hit.h"
#include "MathUtils/Utils.h"
#include "SimulationDataFormat/ConstMCTruthContainer.h"
#include "SimulationDataFormat/IOMCTruthContainerView.h"
#include "SimulationDataFormat/MCCompLabel.h"
#include "ITSMFTSimulation/AlpideSimResponse.h"

#include "DataFormatsTRKFT3/ROFRecord.h"

#if !defined(__CLING__) || defined(__ROOTCLING__)
#include "CCDB/BasicCCDBManager.h"
#include "DetectorsBase/GeometryManager.h"
#endif

#include <TH1D.h>
#include <TEllipse.h>
#include <TGeoBBox.h>
#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoTube.h>
#include <TGeoVolume.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMCProcess.h>
#include <TMath.h>
#include <TNamed.h>
#include <TPolyLine.h>
#include "SimulationDataFormat/MCTrack.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <unordered_map>

namespace
{
using Segmentation = o2::trk::SegmentationChip;
using VDPoint = o2::math_utils::Point3D<float>;
constexpr double cmToMicrons = 1.e4;

struct VDZCrossing {
  int layer;
  float hitZ;
  bool ambiguous = false;
  std::vector<uint32_t> firedPixels;
  double binaryResidual = 0.;
  double chargeResidual = 0.;
  double charge = 0.;
};

// On a folded sensor, find the reference on the physical chord before unrolling.
bool getVDReference(int layer, const VDPoint& start, const VDPoint& end, double depth, VDPoint& flatPoint)
{
  auto localDepth = [layer](const VDPoint& p) {
    return Segmentation::curvedToFlat(layer, p.X(), p.Y()).Y();
  };
  const double a = localDepth(start), b = localDepth(end);
  if (a == b || depth < std::min(a, b) || depth > std::max(a, b)) {
    return false;
  }
  double fraction = (depth - a) / (b - a);
  if (Segmentation::isFoldedVD(layer)) {
    double low = 0., high = 1.;
    for (int i = 0; i < 32; ++i) {
      fraction = (low + high) / 2.;
      if ((localDepth(VDPoint(start + fraction * (end - start))) < depth) == (a < b)) {
        low = fraction;
      } else {
        high = fraction;
      }
    }
  }
  const VDPoint onChord(start + fraction * (end - start));
  const auto flat = Segmentation::curvedToFlat(layer, onChord.X(), onChord.Y());
  flatPoint.SetCoordinates(flat.X(), depth, onChord.Z());
  return true;
}

struct ZSeries {
  const TH1D* histogram;
  TString label;
  int colour;
  int style = 1;
};

void drawZPanel(const std::vector<ZSeries>& series, const char* title, double min, double max, int legendColumns = 1)
{
  gPad->SetLeftMargin(0.13);
  gPad->SetBottomMargin(0.14);
  gPad->SetTicks(1, 1);
  std::vector<std::unique_ptr<TH1D>> curves;
  double peak = 0.;
  for (const auto& source : series) {
    auto& curve = curves.emplace_back(static_cast<TH1D*>(source.histogram->Clone()));
    curve->SetDirectory(nullptr);
    curve->SetStats(false);
    curve->SetLineColor(source.colour);
    curve->SetLineStyle(source.style);
    curve->SetLineWidth(3);
    curve->GetXaxis()->SetRangeUser(min, max);
    if (curve->GetEntries() > 0.) {
      curve->Scale(1. / curve->GetEntries());
    }
    peak = std::max(peak, curve->GetMaximum());
  }
  auto* legend = new TLegend(legendColumns == 1 ? 0.58 : 0.40, 0.71, 0.9, 0.88);
  legend->SetNColumns(legendColumns);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetBit(TObject::kCanDelete);
  for (size_t i = 0; i < curves.size(); ++i) {
    curves[i]->SetTitle(title);
    curves[i]->SetMinimum(0.);
    curves[i]->SetMaximum(peak > 0. ? 1.5 * peak : 1.);
    auto* drawn = curves[i]->DrawCopy(i == 0 ? "HIST" : "HIST SAME");
    legend->AddEntry(drawn, series[i].label, "l");
  }
  legend->Draw();
}

using XYPoint = std::array<double, 2>;
using XYOutline = std::vector<XYPoint>;
double readTrackingRadius(const std::string& hitFile)
{
  const auto path = std::filesystem::path(hitFile).parent_path() / "o2sim_configuration.ini";
  std::ifstream config(path);
  constexpr std::string_view key = "maxRTracking=";
  bool simCuts = false;
  for (std::string line; std::getline(config, line);) {
    if (line.starts_with('[')) {
      simCuts = line == "[SimCutParams]";
    } else if (simCuts && line.starts_with(key)) {
      double radius = 0.;
      if ((std::istringstream(line.substr(key.size())) >> radius) && std::isfinite(radius) && radius >= 0.) {
        return 10. * radius; // cm to mm
      }
      break;
    }
  }
  Warning("CheckDigitsTRK", "Could not read SimCutParams.maxRTracking from %s", path.c_str());
  return 0.;
}

std::vector<XYOutline> getLayerOutline(const o2::trk::GeometryTGeo& geometry, int layer)
{
  std::set<std::array<double, 4>> planar;
  std::vector<XYOutline> outlines;
  if (layer < 0) {
    return outlines;
  }
  gGeoManager->PushPath();
  for (int chip = 0; chip < geometry.getNumberOfChips(); ++chip) {
    if (geometry.getLayerTRK(chip) != layer || !gGeoManager->cd(geometry.getMatrixPath(chip))) {
      continue;
    }
    const auto* shape = gGeoManager->GetCurrentVolume()->GetShape();
    const auto* matrix = gGeoManager->GetCurrentMatrix();
    auto xy = [matrix](const std::array<double, 3>& local) -> XYPoint {
      double global[3]{};
      matrix->LocalToMaster(local.data(), global);
      return {10. * global[0], 10. * global[1]};
    };
    if (geometry.getSubDetID(chip) == 0 && Segmentation::isFoldedVD(layer)) {
      const double width = Segmentation::getWidthVD(layer);
      auto& outline = outlines.emplace_back();
      for (int i = 0; i <= 360; ++i) {
        const auto position = Segmentation::flatToCurved(layer, width * (i / 360. - 0.5), 0.);
        outline.push_back(xy({position.X(), position.Y(), 0.}));
      }
    } else if (shape->IsA() == TGeoBBox::Class()) {
      const auto* box = static_cast<const TGeoBBox*>(shape);
      const auto* origin = box->GetOrigin();
      const auto a = xy({origin[0] - box->GetDX(), origin[1], origin[2]});
      const auto b = xy({origin[0] + box->GetDX(), origin[1], origin[2]});
      planar.insert({a[0], a[1], b[0], b[1]});
    } else if (shape->IsA() == TGeoTube::Class() || shape->IsA() == TGeoTubeSeg::Class()) {
      const auto* tube = static_cast<const TGeoTube*>(shape);
      const auto* segment = dynamic_cast<const TGeoTubeSeg*>(tube);
      const double firstPhi = segment ? segment->GetPhi1() : 0.;
      const double lastPhi = segment ? segment->GetPhi2() : 360.;
      const double radius = 0.5 * (tube->GetRmin() + tube->GetRmax());
      auto& arc = outlines.emplace_back();
      for (int i = 0; i <= 360; ++i) {
        const double phi = (firstPhi + i * (lastPhi - firstPhi) / 360.) * TMath::DegToRad();
        arc.push_back(xy({radius * std::cos(phi), radius * std::sin(phi), 0.}));
      }
    }
  }
  gGeoManager->PopPath();
  for (const auto& segment : planar) {
    outlines.push_back({{segment[0], segment[1]}, {segment[2], segment[3]}});
  }
  return outlines;
}

void drawXYPanel(const std::vector<XYPoint>& hits, const std::vector<XYPoint>& digits,
                 const std::vector<XYOutline>& outlines, int outlineLayer, double trackingRadius, const char* title)
{
  double limit = 1.;
  auto include = [&limit](const auto& points) {
    for (const auto& [x, y] : points) {
      limit = std::max({limit, std::abs(x), std::abs(y)});
    }
  };
  include(hits);
  include(digits);
  for (const auto& outline : outlines) {
    include(outline);
  }
  limit = std::ceil(1.06 * limit);
  gPad->SetLeftMargin(0.13);
  gPad->SetRightMargin(0.10);
  gPad->SetBottomMargin(0.22);
  gPad->SetTopMargin(0.08);
  gPad->SetTicks(1, 1);
  auto* frame = gPad->DrawFrame(-limit, -limit, limit, limit, Form("%s;x (mm);y (mm)", title));
  frame->GetXaxis()->CenterTitle();
  frame->GetYaxis()->CenterTitle();
  auto* legend = new TLegend(0.12, 0.02, 0.94, 0.12);
  legend->SetBorderSize(0);
  legend->SetNColumns(2);
  legend->SetBit(TObject::kCanDelete);
  if (trackingRadius > 0. && trackingRadius <= limit) {
    auto* boundary = new TEllipse(0., 0., trackingRadius, trackingRadius);
    boundary->SetFillStyle(0);
    boundary->SetLineStyle(2);
    boundary->SetLineColor(kGray + 2);
    boundary->SetBit(TObject::kCanDelete);
    boundary->Draw();
    legend->AddEntry(boundary, Form("Transport limit (%.1f mm)", trackingRadius), "l");
  }
  bool firstOutline = true;
  for (const auto& points : outlines) {
    auto* outline = new TPolyLine(points.size());
    for (size_t i = 0; i < points.size(); ++i) {
      outline->SetPoint(i, points[i][0], points[i][1]);
    }
    outline->SetLineColor(kGray + 1);
    outline->SetLineWidth(2);
    outline->SetBit(TObject::kCanDelete);
    outline->Draw();
    if (firstOutline) {
      legend->AddEntry(outline, Form("L%d active geometry", outlineLayer), "l");
      firstOutline = false;
    }
  }
  auto drawPoints = [legend, limit](const auto& points, int colour, int style, const char* label) {
    if (points.empty()) {
      legend->AddEntry(static_cast<TObject*>(nullptr), Form("%s (0)", label), "");
      return;
    }
    auto* graph = new TGraph;
    graph->SetName(label);
    graph->SetBit(TObject::kCanDelete);
    graph->SetMarkerColor(colour);
    graph->SetMarkerStyle(style);
    graph->SetMarkerSize(0.35);
    std::set<std::pair<long, long>> cells;
    const double scale = 700. / limit;
    for (const auto& [x, y] : points) {
      if (cells.emplace(std::lround(x * scale), std::lround(y * scale)).second) {
        graph->SetPoint(graph->GetN(), x, y);
      }
    }
    graph->Draw("P SAME");
    legend->AddEntry(graph, Form("%s (%zu)", label, points.size()), "p");
  };
  drawPoints(digits, kOrange + 7, 24, "Signal digits in first TF");
  drawPoints(hits, kAzure + 2, 7, "Hits in represented events");
  legend->Draw();
}
} // namespace

void addTLines(float pitch)
{
  // Add grid lines at multiples of pitch on the current pad
  if (!gPad)
    return;

  gPad->Update();

  Double_t xmin = gPad->GetUxmin();
  Double_t xmax = gPad->GetUxmax();
  Double_t ymin = gPad->GetUymin();
  Double_t ymax = gPad->GetUymax();

  // Calculate the first vertical line position (multiple of pitch)
  int nLinesX = 0;
  for (float x = xmin; x <= xmax && nLinesX < 1000; x += pitch, nLinesX++) {
    TLine* line = new TLine(x, ymin, x, ymax);
    line->SetLineStyle(2);
    line->SetLineColor(kGray);
    line->Draw("same");
  }

  // Calculate the first horizontal line position (multiple of pitch)
  int nLinesY = 0;
  for (float y = ymin; y <= ymax && nLinesY < 1000; y += pitch, nLinesY++) {
    TLine* line = new TLine(xmin, y, xmax, y);
    line->SetLineStyle(2);
    line->SetLineColor(kGray);
    line->Draw("same");
  }

  gPad->Modified();
  gPad->Update();
}

void CheckDigitsTRK(std::string digifile = "trkdigits.root", std::string hitfile = "o2sim_HitsTRK.root", std::string inputGeom = "o2sim_geometry.root",
                    std::string localRespFile = "", std::string zReferenceFile = "", std::string kineFile = "", int outlineLayer = 4)

{
  gStyle->SetPalette(55);

  using namespace o2::base;
  using namespace o2::trk;

  using o2::trkft3::Digit;
  using o2::trkft3::Hit;

  using o2::trk::SegmentationChip;

  std::error_code pathError;
  if (!zReferenceFile.empty() && std::filesystem::equivalent(zReferenceFile, "CheckDigits.root", pathError)) {
    throw std::runtime_error("CheckDigitsTRK: run in a separate directory to preserve the reference CheckDigits.root");
  }
  TFile* f = TFile::Open("CheckDigits.root", "recreate");

  TNtuple* nt = new TNtuple("ntd", "digit ntuple", "id:x:y:z:rowD:colD:rowH:colH:xlH:zlH:xlcH:zlcH:dx:dz");
  TNtuple* nt2 = new TNtuple("ntd2", "digit ntuple", "id:z:dxH:dzH"); /// maximum number of elements in a tuple = 15: doing a new tuple to store more variables

  // Geometry
  o2::base::GeometryManager::loadGeometry(inputGeom);
  auto* gman = o2::trk::GeometryTGeo::Instance();
  gman->fillMatrixCache(o2::math_utils::bit2Mask(o2::math_utils::TransformType::L2G));

  const int nVDLayers = gman->extractNumberOfLayersVD();
  const int nMLOTLayers = gman->getNumberOfLayersMLOT();
  const int nTotalLayers = nVDLayers + nMLOTLayers;

  // Chip-ID range of each sub-detector, taken from the geometry: these boundaries
  // move with every layout change, so they must not be written into the cuts.
  // getLayerTRK returns a global layer index only for the barrels; the forward discs
  // fall outside [0, nTotalLayers) and occupy the highest chip IDs, so the OT range
  // has to be closed at the top or the OT cuts would sweep the discs in as well.
  const int nChips = gman->getNumberOfChips();
  const int firstOTLayer = nTotalLayers - o2::trk::constants::OT::nLayers;
  auto isBarrel = [&](int chip) {
    const int l = gman->getLayerTRK(chip);
    return l >= 0 && l < nTotalLayers;
  };
  int firstChipML = nChips, firstChipOT = nChips;
  for (int i = 0; i < nChips; ++i) {
    if (!isBarrel(i)) {
      continue;
    }
    const int l = gman->getLayerTRK(i);
    if (l >= nVDLayers && i < firstChipML) {
      firstChipML = i;
    }
    if (l >= firstOTLayer && i < firstChipOT) {
      firstChipOT = i;
      break;
    }
  }
  int lastChipOT = nChips - 1;
  for (int i = firstChipOT; i < nChips; ++i) {
    if (!isBarrel(i) || gman->getLayerTRK(i) < firstOTLayer) {
      lastChipOT = i - 1;
      break;
    }
  }
  const TString cutVD = TString::Format("id < %d", firstChipML);
  const TString cutML = TString::Format("id >= %d && id < %d", firstChipML, firstChipOT);
  const TString cutOT = TString::Format("id >= %d && id <= %d", firstChipOT, lastChipOT);
  Info("CheckDigitsTRK", "%d chips: VD 0-%d, ML %d-%d, OT %d-%d%s",
       nChips, firstChipML - 1, firstChipML, firstChipOT - 1, firstChipOT, lastChipOT,
       lastChipOT + 1 < nChips
         ? TString::Format(", forward discs %d-%d (not plotted here)", lastChipOT + 1, nChips - 1).Data()
         : "");

  SegmentationChip seg;
  // seg.Print();

  // Chip response: same choice as the digitizer (TRKDigitizerSpec): APTS from CCDB by default
  const o2::itsmft::AlpideSimResponse* alpResp = nullptr;
  if (localRespFile.empty()) {
    auto& ccdbMgr = o2::ccdb::BasicCCDBManager::instance();
    ccdbMgr.setURL("http://alice-ccdb.cern.ch");
    alpResp = ccdbMgr.get<o2::itsmft::AlpideSimResponse>("IT3/Calib/APTSResponse");
  } else {
    TFile* respFile = TFile::Open(localRespFile.data());
    alpResp = respFile ? (const o2::itsmft::AlpideSimResponse*)respFile->Get("response1") : nullptr;
  }
  if (!alpResp) {
    LOG(fatal) << "Cannot load the chip response from " << (localRespFile.empty() ? "CCDB IT3/Calib/APTSResponse" : localRespFile);
  }

  const float depthMax = alpResp->getDepthMax();
  // Reference plane for the hits: middle of the 10 um epitaxial layer.
  // Epi in response depth coordinates (y_resp): APTS +10..0 um, ALICE3 (local response file) 0..-10 um.
  // Local y (flat frame for VD) = y_resp - shift, with the digitizer shifts (Digitizer::init):
  // depthMax for VD, depthMax - SiliconThicknessMLOT/2 for ML/OT.
  const float halfThicknessMLOT = o2::trk::SegmentationChip::SiliconThicknessMLOT / 2.f;
  const float yEpiMidResp = localRespFile.empty() ? 5e-4f : -5e-4f;
  const float yPlaneVD = yEpiMidResp - depthMax;
  const float yPlaneMLOT = yEpiMidResp - (depthMax - halfThicknessMLOT);

  Info("CheckDigitsTRK", "Response %s: depthMax = %.2f um | VD y-plane = %.2f um | ML/OT y-plane = %.2f um",
       localRespFile.empty() ? "APTS (CCDB)" : localRespFile.data(), depthMax * 1e4, yPlaneVD * 1e4, yPlaneMLOT * 1e4);
  // Hits
  TFile* hitFile = TFile::Open(hitfile.data());
  TTree* hitTree = (TTree*)hitFile->Get("o2sim");
  int nevH = hitTree->GetEntries(); // hits are stored as one event per entry
  std::vector<std::vector<o2::trkft3::Hit>*> hitArray(nevH, nullptr);
  std::vector<std::unordered_map<uint64_t, int>> mc2hitVec(nevH);
  std::vector<std::unordered_map<uint64_t, VDZCrossing>> vdZCrossings(nevH);
  std::vector<XYPoint> barrelHitsXY, barrelDigitsXY;
  std::set<int> coverageEvents;
  auto hasMatchingHitEvent = [nevH](const o2::MCCompLabel& label) {
    return label.isValid() && label.getSourceID() == 0 && label.getEventID() >= 0 && label.getEventID() < nevH;
  };
  std::unique_ptr<TFile> kineInput;
  TTree* kineTree = nullptr;
  std::vector<o2::MCTrack> kineTracks;
  auto* tracks = &kineTracks;
  if (!kineFile.empty()) {
    kineInput.reset(TFile::Open(kineFile.c_str(), "READ"));
    kineTree = kineInput ? kineInput->Get<TTree>("o2sim") : nullptr;
    if (!kineTree || kineTree->GetEntries() != nevH || kineTree->SetBranchAddress("MCTrack", &tracks) < 0) {
      throw std::runtime_error("CheckDigitsTRK: kinematics must match the hit events");
    }
  }

  auto makeVDHistograms = [nVDLayers](const char* name, int bins, double min, double max) {
    std::vector<std::unique_ptr<TH1D>> histograms;
    for (int layer = 0; layer < nVDLayers; ++layer) {
      auto& hist = histograms.emplace_back(std::make_unique<TH1D>(Form("%sL%d", name, layer), "", bins, min, max));
      hist->SetDirectory(nullptr);
      hist->SetStatOverflows(TH1::kConsider);
    }
    return histograms;
  };
  auto vdPixelZ = makeVDHistograms("vdZPixel", 257, -64.25, 64.25);
  auto vdBinaryZ = makeVDHistograms("vdZBinaryCentroid", 257, -64.25, 64.25);
  auto vdChargeZ = makeVDHistograms("vdZSimChargeCentroid", 257, -64.25, 64.25);
  auto vdPhase = makeVDHistograms("vdZColumnPhase", 20, 0., 1.);

  // Digits — per-layer branches
  TFile* digFile = TFile::Open(digifile.data());
  TTree* digTree = (TTree*)digFile->Get("o2sim");

  // The digitiser writes one branch per barrel layer and then one per forward disc.
  // Only the barrel branches are read here; the discs need their own segmentation and
  // are outside the scope of this macro.
  int nDigitLayers = 0;
  std::vector<std::vector<o2::trkft3::Digit>*> digArr(nTotalLayers, nullptr);
  std::vector<std::vector<o2::trkft3::ROFRecord>*> rofRecordsArr(nTotalLayers, nullptr);
  std::vector<o2::dataformats::IOMCTruthContainerView*> plabelsArr(nTotalLayers, nullptr);

  for (int iLayer = 0; iLayer < nTotalLayers; ++iLayer) {
    if (!digTree->GetBranch(Form("TRKDigit_%i", iLayer))) {
      break;
    }
    digTree->SetBranchAddress(Form("TRKDigit_%i", iLayer), &digArr[iLayer]);
    digTree->SetBranchAddress(Form("TRKDigitROF_%i", iLayer), &rofRecordsArr[iLayer]);
    digTree->SetBranchAddress(Form("TRKDigitMCTruth_%i", iLayer), &plabelsArr[iLayer]);
    ++nDigitLayers;
  }

  if (digTree->GetEntries() > 1) {
    Warning("CheckDigitsTRK", "Reading the first digit time frame from %s", digifile.c_str());
  }
  digTree->GetEntry(0);

  // Load all MC hit events upfront and build the hit lookup map.
  for (int im = 0; im < nevH; ++im) {
    if (kineTree && kineTree->GetEntry(im) <= 0) {
      throw std::runtime_error("CheckDigitsTRK: could not read the primary tracks");
    }
    hitTree->SetBranchAddress("TRKHit", &hitArray[im]);
    hitTree->GetEntry(im);
    auto& mc2hit = mc2hitVec[im];
    for (int ih = hitArray[im]->size(); ih--;) {
      const auto& hit = (*hitArray[im])[ih];
      const int chip = hit.GetDetectorID(), track = hit.GetTrackID();
      const uint64_t key = (uint64_t(track) << 32) + chip;
      mc2hit.emplace(key, ih);
      if (chip < 0 || chip >= nChips || gman->getSubDetID(chip) != 0 || gman->getDisk(chip) >= 0 ||
          (kineTree && (track < 0 || static_cast<size_t>(track) >= tracks->size() || !(*tracks)[track].isPrimary()))) {
        continue;
      }
      const int layer = gman->getLayer(chip);
      const auto& matrix = gman->getMatrixL2G(chip);
      VDPoint flatHit;
      if (getVDReference(layer, matrix ^ hit.GetPosStart(), matrix ^ hit.GetPos(), yPlaneVD, flatHit)) {
        auto [crossing, inserted] = vdZCrossings[im].try_emplace(key, VDZCrossing{layer, flatHit.Z()});
        crossing->second.ambiguous = !inserted;
      }
    }
  }

  // LOOP over layers, then ROFRecords within each layer
  for (int iLayer = 0; iLayer < nDigitLayers; ++iLayer) {
    auto& rofArr = *rofRecordsArr[iLayer];
    o2::dataformats::ConstMCTruthContainer<o2::MCCompLabel> labels;
    plabelsArr[iLayer]->copyandflatten(labels);

    // LOOP on : ROFRecord array
    for (unsigned int iROF = 0; iROF < rofArr.size(); ++iROF) {

      const unsigned int rofIndex = rofArr[iROF].getFirstEntry();
      const unsigned int rofNEntries = rofArr[iROF].getNEntries();

      // LOOP on : digits array
      for (unsigned int iDigit = rofIndex; iDigit < rofIndex + rofNEntries; iDigit++) {
        if (iDigit % 1000 == 0)
          std::cout << "Layer " << iLayer << ": reading digit " << iDigit << " / " << digArr[iLayer]->size() << std::endl;

        Int_t ix = (*digArr[iLayer])[iDigit].getRow(), iz = (*digArr[iLayer])[iDigit].getColumn();
        Int_t iDetID = (*digArr[iLayer])[iDigit].getChipIndex();
        if (iDetID < 0 || iDetID >= nChips || !isBarrel(iDetID)) {
          continue;
        }
        Int_t layer = gman->getLayer(iDetID);
        Int_t disk = gman->getDisk(iDetID);
        Int_t subDetID = gman->getSubDetID(iDetID);

        Float_t x = 0.f, y = 0.f, z = 0.f;
        Float_t x_flat = 0.f, z_flat = 0.f;

        if (subDetID != 0) {
          if (!seg.detectorToLocal(ix, iz, x, z, subDetID, layer, disk)) {
            continue;
          }
        } else {
          if (!seg.detectorToLocal(ix, iz, x_flat, z_flat, subDetID, layer, disk)) {
            continue;
          }
          o2::math_utils::Vector2D<float> xyCurved = seg.flatToCurved(layer, x_flat, 0.);
          x = xyCurved.X();
          y = xyCurved.Y();
          z = z_flat;
        }

        const VDPoint locD(x, y, z);
        const int chipID = iDetID;
        const auto gloD = gman->getMatrixL2G(chipID)(locD); // convert to global
        const auto contributors = labels.getLabels(iDigit);
        bool signalDigit = false;
        for (const auto& label : contributors) {
          if (hasMatchingHitEvent(label)) {
            coverageEvents.insert(label.getEventID());
            signalDigit = true;
          }
        }
        if (signalDigit) {
          barrelDigitsXY.push_back({10. * gloD.X(), 10. * gloD.Y()});
        }
        if (contributors.empty() || !hasMatchingHitEvent(contributors.front())) {
          continue;
        }
        const auto& lab = contributors.front();
        int trID = lab.getTrackID();

        std::unordered_map<uint64_t, int>* mc2hit = &mc2hitVec[lab.getEventID()];

        // get MC info
        uint64_t key = (uint64_t(trID) << 32) + chipID;
        if (subDetID == 0 && contributors.size() == 1) {
          auto& crossings = vdZCrossings[lab.getEventID()];
          auto match = crossings.find(key);
          if (match != crossings.end() && !match->second.ambiguous) {
            auto& cross = match->second;
            const double dz = (static_cast<double>(cross.hitZ) - z_flat) * cmToMicrons;
            vdPixelZ[layer]->Fill(dz);
            const auto pixel = (static_cast<uint32_t>(ix) << 16) | static_cast<uint32_t>(iz);
            if (std::find(cross.firedPixels.begin(), cross.firedPixels.end(), pixel) == cross.firedPixels.end()) {
              cross.firedPixels.push_back(pixel);
              cross.binaryResidual += dz;
            }
            const auto charge = (*digArr[iLayer])[iDigit].getCharge();
            if (charge > 0) {
              cross.charge += charge;
              cross.chargeResidual += charge * dz;
            }
          }
        }
        auto hitEntry = mc2hit->find(key);

        if (hitEntry == mc2hit->end()) {
          LOG(error) << "Failed to find MC hit entry for Tr" << trID << " chipID" << chipID;
          continue;
        }

        ////// HITS
        Hit& hit = (*hitArray[lab.getEventID()])[hitEntry->second];

        auto xyzLocE = gman->getMatrixL2G(chipID) ^ (hit.GetPos()); // inverse conversion from global to local
        auto xyzLocS = gman->getMatrixL2G(chipID) ^ (hit.GetPosStart());

        VDPoint locH; // Reference hit at the response plane in the flat frame.
        const auto& locHS = xyzLocS;
        const auto& locHE = xyzLocE;
        const bool folded = subDetID == 0 && seg.isFoldedVD(layer);
        if (folded) {
          if (!getVDReference(layer, locHS, locHE, yPlaneVD, locH)) {
            continue;
          }
        } else if (subDetID == 0) {
          // VD: Interpolate to VD reference plane in flat frame; apply same r to X and Z
          auto flatSta = seg.curvedToFlat(layer, locHS.X(), locHS.Y());
          auto flatEnd = seg.curvedToFlat(layer, locHE.X(), locHE.Y());
          float x0 = flatSta.X(), y0 = flatSta.Y(), z0 = locHS.Z();
          float dltx = flatEnd.X() - x0, dlty = flatEnd.Y() - y0, dltz = locHE.Z() - z0;
          float r = (std::abs(dlty) > 1e-9f) ? (yPlaneVD - y0) / dlty : 0.5f;
          locH.SetCoordinates(x0 + r * dltx, yPlaneVD, z0 + r * dltz);
        } else {
          // MLOT: Interpolate to response plane
          float x0 = locHS.X(), y0 = locHS.Y(), z0 = locHS.Z();
          float dltx = locHE.X() - x0, dlty = locHE.Y() - y0, dltz = locHE.Z() - z0;
          float r = (std::abs(dlty) > 1e-9f) ? (yPlaneMLOT - y0) / dlty : 0.5f;
          locH.SetCoordinates(x0 + r * dltx, yPlaneMLOT, z0 + r * dltz);
        }

        int row = 0, col = 0;
        float xlc = 0., zlc = 0.;

        if (!seg.localToDetector(locH.X(), locH.Z(), row, col, subDetID, layer, disk) && folded) {
          continue;
        }

        seg.detectorToLocal(row, col, xlc, zlc, subDetID, layer, disk);

        if (subDetID == 0) {
          const float digitRow = folded ? x_flat : seg.curvedToFlat(layer, locD.X(), locD.Y()).X();
          nt->Fill(chipID,                                                           /// detector ID
                   gloD.X(), gloD.Y(), gloD.Z(),                                     /// global position retrieved from the digit: digit (row, col) ->local position -> global potision
                   ix, iz,                                                           /// row and column of the digit
                   row, col,                                                         /// row and col retrieved from the hit: hit global position -> hit local position -> detector position (row, col)
                   locH.X(), locH.Z(),                                               /// x and z of the hit in the local reference frame: hit global position -> hit local position
                   xlc, zlc,                                                         /// x and z of the hit in the local frame: hit global position -> hit local position -> detector position (row, col) -> local position
                   locH.X() - digitRow, locH.Z() - z_flat);                         /// difference in x and z between the hit and the digit in the local frame
          nt2->Fill(chipID, gloD.Z(), locHS.X() - locHE.X(), locHS.Z() - locHE.Z()); /// differences between local hit start and hit end positions
        } else {
          nt->Fill(chipID,                                                           /// detector ID
                   gloD.X(), gloD.Y(), gloD.Z(),                                     /// global position retrieved from the digit: digit (row, col) ->local position -> global potision
                   ix, iz,                                                           /// row and column of the digit
                   row, col,                                                         /// row and col retrieved from the hit: hit global position -> hit local position -> detector position (row, col)
                   locH.X(), locH.Z(),                                               /// x and z of the hit in the local reference frame: hit global position -> hit local position
                   xlc, zlc,                                                         /// x and z of the hit in the local frame: hit global position -> hit local position -> detector position (row, col) -> local position
                   locH.X() - locD.X(), locH.Z() - locD.Z());                        /// difference in x and z between the hit and the digit in the local frame
          nt2->Fill(chipID, gloD.Z(), locHS.X() - locHE.X(), locHS.Z() - locHE.Z()); /// differences between local hit start and hit end positions
        }

      } // end loop on digits array

    } // end loop on ROFRecords

  } // end loop on layers

  // TRK does not write an MC-event-to-ROF map. Use source-0 labels to identify
  // events represented by the first time frame, then keep all barrel hits in those events.
  for (int event : coverageEvents) {
    for (const auto& hit : *hitArray[event]) {
      const int chip = hit.GetDetectorID();
      if (chip >= 0 && chip < nChips && isBarrel(chip)) {
        barrelHitsXY.push_back({5. * (hit.GetStartX() + hit.GetX()), 5. * (hit.GetStartY() + hit.GetY())});
      }
    }
  }
  const auto layerOutline = getLayerOutline(*gman, outlineLayer);
  const double trackingRadius = readTrackingRadius(hitfile);
  auto* xyReadout = new TCanvas("trkXYReadout", "TRK transverse readout", 820, 900);
  xyReadout->cd();
  drawXYPanel(barrelHitsXY, barrelDigitsXY, layerOutline, outlineLayer, trackingRadius, "TRK barrel hit and digit coverage");
  xyReadout->SaveAs("trkdigits_hits_and_digits_xy.pdf");
  xyReadout->SaveAs("trkdigits_hits_and_digits_xy.png");
  {
    TDirectory::TContext output(f);
    xyReadout->Write();
  }
  Info("CheckDigitsTRK", "Barrel x-y: %zu hits in %zu events, %zu first-frame signal digits, %zu sensor outlines",
       barrelHitsXY.size(), coverageEvents.size(), barrelDigitsXY.size(), layerOutline.size());

  // digit maps in the xy and yz planes
  auto canvXY = new TCanvas("canvXY", "", 1600, 2400);
  canvXY->Divide(2, 3);
  canvXY->cd(1);
  nt->Draw("y:x >>h_y_vs_x_VD(1000, -3, 3, 1000, -3, 3)", cutVD, "colz");
  canvXY->cd(2);
  nt->Draw("y:z>>h_y_vs_z_VD(1000, -26, 26, 1000, -3, 3)", cutVD, "colz");
  canvXY->cd(3);
  nt->Draw("y:x>>h_y_vs_x_ML(1000, -25, 25, 1000, -25, 25)", cutML, "colz");
  canvXY->cd(4);
  nt->Draw("y:z>>h_y_vs_z_ML(1000, -70, 70, 1000, -25, 25)", cutML, "colz");
  canvXY->cd(5);
  nt->Draw("y:x>>h_y_vs_x_OT(1000, -85, 85, 1000, -85, 85)", cutOT + " && z > 0", "colz");
  canvXY->cd(6);
  nt->Draw("y:z>>h_y_vs_z_OT(1000, -85, 85, 1000, -130, 130)", cutOT, "colz");
  canvXY->SaveAs("trkdigits_y_vs_x_vs_z.pdf");

  auto canvXY_OT = new TCanvas("canvXY_OT", "", 4000, 2000);
  canvXY_OT->Divide(2, 1);
  canvXY_OT->cd(1);
  nt->Draw("y:x>>h_y_vs_x_OT_pos(2000, -85, 85, 2000, -85, 85)", cutOT + " && z > 0", "colz");
  canvXY_OT->cd(2);
  nt->Draw("y:x>>h_y_vs_x_OT_neg(2000, -85, 85, 2000, -85, 85)", cutOT + " && z < 0", "colz");
  canvXY_OT->SaveAs("trkdigits_y_vs_x_OT.pdf");
  // z distributions
  auto canvZ = new TCanvas("canvZ", "", 800, 2400);
  canvZ->Divide(1, 3);
  canvZ->cd(1);
  nt->Draw("z>>h_z_VD(500, -26, 26)", cutVD);
  canvZ->cd(2);
  nt->Draw("z>>h_z_ML(500, -70, 70)", cutML);
  canvZ->cd(3);
  nt->Draw("z>>h_z_OT(500, -85, 85)", cutOT);
  canvZ->SaveAs("trkdigits_z.pdf");

  // dz distributions (difference between local position of digits and hits in x and z)
  auto canvdZ = new TCanvas("canvdZ", "", 800, 2400);
  canvdZ->Divide(1, 3);
  canvdZ->cd(1);
  nt->Draw("dz>>h_dz_VD(500, -0.05, 0.05)", cutVD);
  canvdZ->cd(2);
  nt->Draw("dz>>h_dz_ML(500, -0.05, 0.05)", cutML);
  canvdZ->cd(3);
  nt->Draw("dz>>h_dz_OT(500, -0.05, 0.05)", cutOT);
  canvdZ->SaveAs("trkdigits_dz.pdf");
  canvdZ->SaveAs("trkdigits_dz.root");

  // distributions of differences between local positions of digits and hits in x and z
  auto canvdXdZ = new TCanvas("canvdXdZ", "", 1600, 2400);
  canvdXdZ->Divide(2, 3);
  canvdXdZ->cd(1);
  nt->Draw("dx:dz>>h_dx_vs_dz_VD(500, -0.005, 0.005, 500, -0.005, 0.005)", cutVD, "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowVD);
  auto h = (TH2F*)gPad->GetPrimitive("h_dx_vs_dz_VD");
  LOG(info) << "dx, dz";
  Info("VD", "RMS(dx)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("VD", "RMS(dz)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZ->cd(2);
  nt->Draw("dx:dz>>h_dx_vs_dz_VD_z(500, -0.005, 0.005, 500, -0.005, 0.005)", cutVD + " && abs(z)<0.5", "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowVD);
  h = (TH2F*)gPad->GetPrimitive("h_dx_vs_dz_VD_z");
  Info("VD |z|<1", "RMS(dx)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("VD |z|<1", "RMS(dz)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZ->cd(3);
  nt->Draw("dx:dz>>h_dx_vs_dz_ML(600, -0.03, 0.03, 600, -0.03, 0.03)", cutML, "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dx_vs_dz_ML");
  Info("ML", "RMS(dx)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("ML", "RMS(dz)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZ->cd(4);
  nt->Draw("dx:dz>>h_dx_vs_dz_ML_z(600, -0.03, 0.03, 600, -0.03, 0.03)", cutML + " && abs(z)<2", "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dx_vs_dz_ML_z");
  Info("ML |z|<2", "RMS(dx)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("ML |z|<2", "RMS(dz)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZ->SaveAs("trkdigits_dx_vs_dz.pdf");
  canvdXdZ->cd(5);
  nt->Draw("dx:dz>>h_dx_vs_dz_OT(600, -0.03, 0.03, 600, -0.03, 0.03)", cutOT, "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dx_vs_dz_OT");
  Info("OT", "RMS(dx)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("OT", "RMS(dz)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZ->cd(6);
  nt->Draw("dx:dz>>h_dx_vs_dz_OT_z(600, -0.03, 0.03, 600, -0.03, 0.03)", cutOT + " && abs(z)<2", "colz");
  h = (TH2F*)gPad->GetPrimitive("h_dx_vs_dz_OT_z");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  Info("OT |z|<2", "RMS(dx)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("OT |z|<2", "RMS(dz)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZ->SaveAs("trkdigits_dx_vs_dz.pdf");
  canvdXdZ->SaveAs("trkdigits_dx_vs_dz.root");

  // distribution of differences between hit start and hit end in local coordinates
  auto canvdXdZHit = new TCanvas("canvdXdZHit", "", 1600, 2400);
  canvdXdZHit->Divide(2, 3);
  canvdXdZHit->cd(1);
  nt2->Draw("dxH:dzH>>h_dxH_vs_dzH_VD(300, -0.03, 0.03, 300, -0.03, 0.03)", cutVD, "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowVD);
  LOG(info) << "dxH, dzH";
  h = (TH2F*)gPad->GetPrimitive("h_dxH_vs_dzH_VD");
  Info("VD", "RMS(dxH)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("VD", "RMS(dzH)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZHit->cd(2);
  nt2->Draw("dxH:dzH>>h_dxH_vs_dzH_VD_z(300, -0.03, 0.03, 300, -0.03, 0.03)", cutVD + " && abs(z)<2", "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowVD);
  h = (TH2F*)gPad->GetPrimitive("h_dxH_vs_dzH_VD_z");
  Info("VD |z|<2", "RMS(dxH)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("VD |z|<2", "RMS(dzH)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZHit->cd(3);
  nt2->Draw("dxH:dzH>>h_dxH_vs_dzH_ML(300, -0.03, 0.03, 300, -0.03, 0.03)", cutML, "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dxH_vs_dzH_ML");
  Info("ML", "RMS(dxH)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("ML", "RMS(dzH)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZHit->cd(4);
  nt2->Draw("dxH:dzH>>h_dxH_vs_dzH_ML_z(300, -0.03, 0.03, 300, -0.03, 0.03)", cutML + " && abs(z)<2", "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dxH_vs_dzH_ML_z");
  Info("ML |z|<2", "RMS(dxH)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("ML |z|<2", "RMS(dzH)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZHit->SaveAs("trkdigits_dxH_vs_dzH.pdf");
  canvdXdZHit->cd(5);
  nt2->Draw("dxH:dzH>>h_dxH_vs_dzH_OT(300, -0.03, 0.03, 300, -0.03, 0.03)", cutOT, "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dxH_vs_dzH_OT");
  Info("OT", "RMS(dxH)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("OT", "RMS(dzH)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZHit->cd(6);
  nt2->Draw("dxH:dzH>>h_dxH_vs_dzH_OT_z(300, -0.03, 0.03, 300, -0.03, 0.03)", cutOT + " && abs(z)<2", "colz");
  addTLines(o2::trk::SegmentationChip::PitchRowMLOT);
  h = (TH2F*)gPad->GetPrimitive("h_dxH_vs_dzH_OT_z");
  Info("OT |z|<2", "RMS(dxH)=%.1f mu", h->GetRMS(2) * 1e4);
  Info("OT |z|<2", "RMS(dzH)=%.1f mu", h->GetRMS(1) * 1e4);
  canvdXdZHit->SaveAs("trkdigits_dxH_vs_dzH.pdf");

  if (nVDLayers > 0) {
    for (const auto& event : vdZCrossings) {
      for (const auto& [key, cross] : event) {
        if (cross.firedPixels.empty()) {
          continue;
        }
        const int layer = cross.layer;
        vdBinaryZ[layer]->Fill(cross.binaryResidual / cross.firedPixels.size());
        if (cross.charge > 0.) {
          vdChargeZ[layer]->Fill(cross.chargeResidual / cross.charge);
        }
        const double phase = (cross.hitZ + 0.5 * SegmentationChip::getLengthVD(layer)) / SegmentationChip::PitchColVD;
        vdPhase[layer]->Fill(phase - std::floor(phase));
      }
    }

    std::unique_ptr<TFile> reference;
    const TH1D* referenceL0 = nullptr;
    const TNamed vdZSelection("vdZSelection", kineTree ? "v1:primary" : "v1:all-tracks");
    if (!zReferenceFile.empty()) {
      reference.reset(TFile::Open(zReferenceFile.c_str(), "READ"));
      if (reference && !reference->IsZombie()) {
        const auto* selection = reference->Get<TNamed>(vdZSelection.GetName());
        if (selection && std::string_view(selection->GetTitle()) == vdZSelection.GetTitle()) {
          referenceL0 = reference->Get<TH1D>("vdZPixelL0");
        }
      }
      if (!referenceL0 || referenceL0->GetEntries() == 0) {
        Warning("CheckDigitsTRK", "No L0 residuals with selection %s in %s; regenerate the reference with the same track selection",
                vdZSelection.GetTitle(), zReferenceFile.c_str());
        referenceL0 = nullptr;
      }
    }

    constexpr std::array colours{kBlue + 2, kOrange + 7, kTeal + 3, kMagenta + 2};
    std::vector<ZSeries> l0{{vdPixelZ.front().get(), "Current sample", colours.front()}};
    if (referenceL0) {
      l0.insert(l0.begin(), {referenceL0, "Reference sample", kGray + 2});
    }
    std::vector<ZSeries> pixel, centroid, phase;
    f->cd();
    vdZSelection.Write();
    for (int layer = 0; layer < nVDLayers; ++layer) {
      const int colour = colours[layer % colours.size()];
      pixel.push_back({vdPixelZ[layer].get(), Form("L%d", layer), colour});
      centroid.push_back({vdBinaryZ[layer].get(), Form("L%d binary", layer), colour});
      if (vdChargeZ[layer]->GetEntries() > 0) {
        centroid.push_back({vdChargeZ[layer].get(), Form("L%d sim. charge", layer), colour, 2});
      }
      phase.push_back({vdPhase[layer].get(), Form("L%d", layer), colour});
      for (auto* hist : {vdPixelZ[layer].get(), vdBinaryZ[layer].get(), vdChargeZ[layer].get(), vdPhase[layer].get()}) {
        hist->Write();
      }
      Info("CheckDigitsTRK", "VD L%d z: %.0f digits, %.0f binary centroids (sigma %.3f um), %.0f sim-charge centroids (sigma %.3f um)",
           layer, vdPixelZ[layer]->GetEntries(), vdBinaryZ[layer]->GetEntries(), vdBinaryZ[layer]->GetStdDev(),
           vdChargeZ[layer]->GetEntries(), vdChargeZ[layer]->GetStdDev());
    }
    auto* canvas = new TCanvas("vdZReadout", "VD longitudinal readout", 1250, 875);
    canvas->Divide(2, 2, 0.012, 0.015);
    canvas->cd(1);
    drawZPanel(l0, "L0 pixel residual;Hit z #minus pixel z (#mum);Fraction per bin", -17., 17.);
    canvas->cd(2);
    drawZPanel(pixel, "VD pixel residual;Hit z #minus pixel z (#mum);Fraction per bin", -28., 28.);
    canvas->cd(3);
    drawZPanel(centroid, "VD centroid residual;Hit z #minus centroid z (#mum);Fraction per bin", -24., 24., 2);
    canvas->cd(4);
    drawZPanel(phase, "Truth hit position within a column;Column phase (0 = edge, 0.5 = centre);Fraction per bin", 0., 1.);
    canvas->SaveAs("trkdigits_vd_z_readout.pdf");
    f->cd();
    canvas->Write();
  }

  f->Write();
  f->Close();
}
