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

/// \file TrackerDevice.h
/// \brief The tracking device's task, instantiated by each detector's unit
///        (TrackerITS.cxx, TrackerMFT.cxx, TrackerTRKFT3.cxx).
///
/// Per timeframe: the conditions; the trackers built on the first timeframe
/// and when the shipped beam line changes; the input's checks; the vertices
/// (the input seeds or the own vertexer's); the tracking; the products. The
/// timeframe ends on every way out (`endTimeframeOnExit`), and every product
/// is published, empty when there is nothing: an empty input, or a timeframe
/// dropped out of memory with `dropTFUponFailure` (its vertices too). It computes no truth and
/// observes no stage.

#ifndef GTRK_WORKFLOW_TRACKERDEVICE_H_
#define GTRK_WORKFLOW_TRACKERDEVICE_H_

#include "GenericTracking/Tracking/Measurement.h"
#include "GenericTracking/Tracking/PairCut.h"
#include "GenericTracking/Tracking/TimeFrame.h"
#include "GenericTracking/Workflow/Conditions.h"
#include "GenericTracking/Workflow/DataSpecs.h"
#include "GenericTracking/Workflow/FrameSelection.h"
#include "GenericTracking/Workflow/GPURecoTracking.h"
#include "GenericTracking/Workflow/GridConfig.h"
#include "GenericTracking/Workflow/PrimaryVertexing.h"
#include "GenericTracking/Workflow/RecoParam.h"
#include "GenericTracking/Workflow/TrackerSpec.h"
#include "GenericTracking/Workflow/TrackingInterface.h"

#include "CommonConstants/LHCConstants.h"
#include "Framework/ConcreteDataMatcher.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/DataProcessorSpec.h"
#include "Framework/DeviceSpec.h"
#include "Framework/EndOfStreamContext.h"
#include "Framework/InitContext.h"
#include "Framework/Logger.h"
#include "Framework/ProcessingContext.h"
#include "Framework/Task.h"
#include "Framework/TimingInfo.h"
#include "Framework/TypeTraits.h"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace o2::gtrk::workflow
{

/// The tracking device's products made in \a pc's outputs, empty, published on
/// every way out: (tracks, track offsets, track references, vertices,
/// contributors, selectedROFs), DPL's vectors.
template <DetectorLayout Det>
[[nodiscard]] auto makeTrackerProducts(o2::framework::ProcessingContext& pc)
{
  using o2::framework::Output;
  static_assert(o2::framework::is_messageable<TrackRecord<Det>>::value, "a track record goes as its bytes: trivially copyable, no pointer");
  static_assert(o2::framework::is_messageable<TrackReferenceRecord<Det>>::value, "a track reference goes as its bytes");
  static_assert(o2::framework::is_messageable<VertexSeed>::value, "a vertex seed goes as its bytes");
  auto& tracks = pc.outputs().make<std::vector<TrackRecord<Det>>>(Output{gDataOrigin, description<Det>(kTracks), 0});
  auto& offsets = pc.outputs().make<std::vector<std::uint32_t>>(Output{gDataOrigin, description<Det>(kTrackOffsets), 0});
  auto& references = pc.outputs().make<std::vector<TrackReferenceRecord<Det>>>(Output{gDataOrigin, description<Det>(kTrackReferences), 0});
  auto& vertices = pc.outputs().make<std::vector<VertexSeed>>(Output{gDataOrigin, description<Det>(kVertexSeeds), 0});
  auto& contributors = pc.outputs().make<std::vector<std::uint32_t>>(Output{gDataOrigin, description<Det>(kVertexContributors), 0});
  auto& selectedROFs = pc.outputs().make<std::vector<std::uint8_t>>(Output{gDataOrigin, description<Det>(kSelectedROFs), 0});
  return std::tie(tracks, offsets, references, vertices, contributors, selectedROFs);
}

/// The products' output specs.
template <DetectorLayout Det>
[[nodiscard]] std::vector<o2::framework::OutputSpec> trackerOutputs()
{
  using o2::framework::Lifetime;
  return {{gDataOrigin, description<Det>(kTracks), 0, Lifetime::Timeframe}, {gDataOrigin, description<Det>(kTrackOffsets), 0, Lifetime::Timeframe}, {gDataOrigin, description<Det>(kTrackReferences), 0, Lifetime::Timeframe}, {gDataOrigin, description<Det>(kVertexSeeds), 0, Lifetime::Timeframe}, {gDataOrigin, description<Det>(kVertexContributors), 0, Lifetime::Timeframe}, {gDataOrigin, description<Det>(kSelectedROFs), 0, Lifetime::Timeframe}};
}

/// One timeframe of \a Det's tracking, on \a interface's host or device
/// (its block set): the conditions, the input's checks, the vertices, the
/// tracks, the products. The tracking device's run, and the GPU
/// reconstruction's (GPURecoTracking.h).
template <DetectorLayout Det, class RunConditions>
void trackTimeframe(o2::framework::ProcessingContext& pc, TrackingInterface<Det>& interface, RunConditions& conditions, bool withVertices,
                    bool primaryVertexing = false)
{
  // With the TOF's layers the primary vertices take the tracks' fine times.
  constexpr bool kFineTime = std::same_as<Det, detectors::TRKFT3TOF>;
  conditions.checkUpdates(pc);
  const auto orbit = pc.services().get<o2::framework::TimingInfo>().firstTForbit;
  auto [tracks, trackOffsets, trackReferences, vertices, contributors, selectedROFs] = makeTrackerProducts<Det>(pc);
  const auto [primaryVertices, primaryVertexIndices] = [&] {
    if constexpr (TRKLayout<Det>) {
      using o2::framework::Output;
      static_assert(o2::framework::is_messageable<PrimaryVertex>::value);
      auto* primary = primaryVertexing ? &pc.outputs().make<std::vector<PrimaryVertex>>(Output{gDataOrigin, description<Det>(kPrimaryVertices), 0}) : nullptr;
      auto* indices = primaryVertexing ? &pc.outputs().make<std::vector<std::uint32_t>>(Output{gDataOrigin, description<Det>(kPrimaryVertexIndices), 0}) : nullptr;
      return std::pair{primary, indices};
    } else {
      return std::pair{nullptr, nullptr};
    }
  }();
  [[maybe_unused]] auto* vertexTimes = [&] {
    if constexpr (kFineTime) {
      static_assert(o2::framework::is_messageable<PrimaryVertexTime>::value);
      return primaryVertexing ? &pc.outputs().make<std::vector<PrimaryVertexTime>>(o2::framework::Output{gDataOrigin, description<Det>(kPrimaryVertexTimes), 0}) : nullptr;
    } else {
      return static_cast<void*>(nullptr);
    }
  }();
  // The vertex cut's measurements and the tracking's seeds, alive until the
  // device work on them is synchronised on every way out.
  std::optional<SelectedMeasurements> afterVertices;
  std::vector<VertexSeed> trackingSeeds;
  const auto ended = interface.endTimeframeOnExit();

  const auto input = readTimeframe<Det>(pc, withVertices);
  interface.configureFor(conditions, input.shipped);
  // The detector's frame selection (FrameSelection.h): the mask's frames,
  // published on every way out, the vertex cut's once it has run.
  using Selection = typename FrameSelectionOf<Det>::type;
  Selection selection{Selection::receiveMask(pc), conditions.frameTiming()}; // NOLINT(misc-const-correctness): the ITS selection's cut() records the cut
  {
    const auto mask = selection.clockMask();
    selectedROFs.assign(mask.begin(), mask.end());
  }
  if (const char* invalid = TrackingInterface<Det>::checkInput(input.columns, input.offsets, interface.grid().bucketCount(), input.seeds)) {
    LOGP(fatal, "{}", invalid);
    return;
  }
  if (input.columns.loc0.empty()) {
    LOGP(info, "{}: the timeframe at orbit {}: no measurements, empty products", Det::name, orbit);
    return;
  }

  auto measurements = measurementView(input.columns);
  auto offsets = input.offsets;
  std::span<const std::uint32_t> originalRows;
  const TimeFrame<Det> vertexFrame{measurements, interface.grid(), offsets};
  const auto found = interface.vertices(vertexFrame, input.shipped.bounds, input.seeds, false);
  if (found.dropped) {
    return;
  }
  // Snapshot before a vertex-multiplicity cut can end the vertexing pass
  // and rebuild the tracking input. Publish nothing if tracking then fails.
  std::vector<VertexSeed> foundVertices;
  std::vector<std::uint32_t> foundContributors;
  trackingSeeds.assign(found.seeds.begin(), found.seeds.end());
  if (found.found != nullptr) {
    foundVertices = found.found->vertices;
    foundContributors = found.found->contributors;
  }
  if (selection.cut(foundVertices, foundContributors)) {
    afterVertices = selection.filter(measurements, offsets, [&](SensorID sensor) { return static_cast<std::int32_t>(interface.geometry().sensor(sensor).layer); });
    if (afterVertices) {
      interface.endTimeframe();
      measurements = measurementView(afterVertices->columns);
      offsets = afterVertices->offsets;
      originalRows = afterVertices->originalRows;
    }
    const auto mask = selection.clockMask();
    selectedROFs.assign(mask.begin(), mask.end());
  }
  const TimeFrame<Det> frame{measurements, interface.grid(), offsets, &input.shipped.shapes};
  // The vertex cut's frames are fewer rows than the producer bounded.
  const auto tracked = interface.track(frame, afterVertices ? frameBounds(frame) : input.shipped.bounds, trackingSeeds);
  if (tracked.dropped) {
    return;
  }
  vertices.assign(foundVertices.begin(), foundVertices.end());
  contributors.assign(foundContributors.begin(), foundContributors.end());
  tracked.result.store->flatten(tracks, trackOffsets, trackReferences);
  if constexpr (TRKLayout<Det>) {
    if (primaryVertexing) {
      std::vector<PrimaryVertex> fitted;
      std::vector<std::uint32_t> indices;
      const auto flat = std::span<const TrackRecord<Det>>{tracks.data(), tracks.size()};
      const auto threads = std::max(recoParam<Det>().threads, 0);
      const auto projecting = std::chrono::steady_clock::now();
      const auto beam = primaryVertexBeam(interface);
      auto perigees = projectPrimaryVertexTracks<Det>(flat, trackOffsets, trackReferences, frame, interface, beam, threads);
      const auto projected = std::chrono::steady_clock::now() - projecting;
      std::vector<PrimaryVertexTrackTime> trackTimes;
      if constexpr (kFineTime) {
        const auto started = std::chrono::steady_clock::now();
        trackTimes = primaryVertexTrackTimes<Det>(interface, frame, flat, trackOffsets, trackReferences, usablePrimaryVertexTracks(perigees, beam), conditions.tofTimeResolutionNS(), threads);
        LOGP(info, "{}: the timeframe at orbit {}: {:.3f} s per-track primary vertex timing", Det::name, orbit,
             std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
      }
      const auto start = std::chrono::steady_clock::now();
      std::vector<PrimaryVertexTime> times;
      PrimaryVertexFitReport report;
      findPrimaryVertices(std::move(perigees), beam, threads, fitted, indices, times, {.trackTimes = trackTimes}, &report);
      primaryVertices->assign(fitted.begin(), fitted.end());
      primaryVertexIndices->assign(indices.begin(), indices.end());
      const auto assigned = std::count_if(primaryVertexIndices->begin(), primaryVertexIndices->end(), [](auto index) { return index != kNoPrimaryVertex; });
      LOGP(info, "{}: the timeframe at orbit {}: {} primary vertices, {}/{} assigned tracks, {:.3f} s primary vertexing", Det::name, orbit, primaryVertices->size(), assigned, tracks.size(),
           std::chrono::duration<double>(std::chrono::steady_clock::now() - start + projected).count());
      if constexpr (kFineTime) {
        vertexTimes->assign(times.begin(), times.end());
        const auto timed = std::count_if(vertexTimes->begin(), vertexTimes->end(), [](const auto& time) { return time.valid(); });
        LOGP(info, "{}: the timeframe at orbit {}: {} fine-time candidate splits, {} tracks reassigned with time, {}/{} primary vertices with t0",
             Det::name, orbit, report.timeSplits, report.timeReassignments, timed, vertexTimes->size());
      }
    }
  }
  if (!originalRows.empty()) {
    for (auto& reference : trackReferences) {
      if (reference.source == kOwnRows) {
        reference.row = originalRows[reference.row];
      }
    }
  }
  LOGP(info, "{}: the timeframe at orbit {}: {} tracks, {} vertices, {:.3f} s tracking, {:.3f} s vertexing", Det::name, orbit, tracks.size(), vertices.size(), tracked.seconds, found.seconds);
}

/// At the end of the stream: the timeframes dropped, an error line.
template <DetectorLayout Det>
void reportDropped(const TrackingInterface<Det>& interface)
{
  // A validation run fails on this line: no timeframe may be dropped.
  if (const auto dropped = interface.droppedTimeframes(); dropped != 0U) {
    LOGP(error, "{}: {} timeframes dropped out of memory (GTRKReco<DET>.dropTFUponFailure)", Det::name, dropped);
  }
}

/// The configuration, once per pipeline, as O2's ITS tracking prints its own.
template <DetectorLayout Det>
void printConfiguration(o2::framework::InitContext& ic)
{
  if (ic.services().get<const o2::framework::DeviceSpec>().inputTimesliceId == 0) {
    RecoParamOf<Det>::type::Instance().printKeyValues(true, true);
  }
}

template <DetectorLayout Det>
class TrackerTask : public o2::framework::Task
{
 public:
  using RunConditions = Conditions<Det, true>;

  TrackerTask(bool withVertices, bool primaryVertexing, std::shared_ptr<RunConditions> conditions)
    : mWithVertices(withVertices),
      mPrimaryVertexing(primaryVertexing),
      mInterface(withVertices),
      mConditions(std::move(conditions))
  {
  }

  void init(o2::framework::InitContext& ic) final
  {
    mConditions->init(ic);
    printConfiguration<Det>(ic);
    mInterface.initDevice({
      .backend = ic.options().get<std::string>("gtrk-gpu-backend"),
      .device = ic.options().get<std::int32_t>("gtrk-gpu-device"),
      .arenaMB = static_cast<std::size_t>(ic.options().get<std::int32_t>("gtrk-gpu-arena-mb")),
    });
  }

  /// The GPU released here: the task itself is never destroyed at the exit.
  void stop() final { mInterface.releaseDevice(); }

  void finaliseCCDB(o2::framework::ConcreteDataMatcher& matcher, void* obj) final { mConditions->finaliseCCDB(matcher, obj); }

  void run(o2::framework::ProcessingContext& pc) final { trackTimeframe<Det>(pc, mInterface, *mConditions, mWithVertices, mPrimaryVertexing); }

  void endOfStream(o2::framework::EndOfStreamContext& /*ec*/) final { reportDropped<Det>(mInterface); }

 private:
  bool mWithVertices = false;
  bool mPrimaryVertexing = false;
  TrackingInterface<Det> mInterface;
  std::shared_ptr<RunConditions> mConditions; ///< the run's field, geometry, MeanVertex and material LUT (Conditions.h)
};

template <DetectorLayout Det>
o2::framework::DataProcessorSpec makeTrackerSpec(bool withVertices, bool primaryVertexing)
{
  using namespace o2::framework;
  auto inputs = measurementInputs<Det>(withVertices);
  FrameSelectionOf<Det>::type::addMaskInputs(inputs);
  auto conditions = std::make_shared<Conditions<Det, true>>(inputs);
  auto outputs = trackerOutputs<Det>();
  if constexpr (TRKLayout<Det>) {
    if (primaryVertexing) {
      outputs.emplace_back(gDataOrigin, description<Det>(kPrimaryVertices), 0, Lifetime::Timeframe);
      outputs.emplace_back(gDataOrigin, description<Det>(kPrimaryVertexIndices), 0, Lifetime::Timeframe);
      if constexpr (std::same_as<Det, detectors::TRKFT3TOF>) {
        outputs.emplace_back(gDataOrigin, description<Det>(kPrimaryVertexTimes), 0, Lifetime::Timeframe);
      }
    }
  }
  return DataProcessorSpec{
    .name = deviceName<Det>("tracker"),
    .inputs = inputs,
    .outputs = std::move(outputs),
    .algorithm = AlgorithmSpec{adaptFromTask<TrackerTask<Det>>(withVertices, primaryVertexing, conditions)},
    .options = Options{{"gtrk-gpu-backend", VariantType::String, "", {"the GPU backend to track on, cuda or hip; the host if empty"}}, {"gtrk-gpu-device", VariantType::Int, 0, {"the GPU backend's device index"}}, {"gtrk-gpu-arena-mb", VariantType::Int, 0, {"the device tracker's arena in O2's GPU pool [MB]; 0: the whole device"}}},
  };
}

template <DetectorLayout Det>
o2::framework::DataProcessorSpec getTrackerSpec(bool withVertices)
{
  return makeTrackerSpec<Det>(withVertices, false);
}

template <TRKLayout Det>
o2::framework::DataProcessorSpec getTrackerSpec(bool withVertices, bool primaryVertexing)
{
  return makeTrackerSpec<Det>(withVertices, primaryVertexing);
}

/// \a Det's tracking inside the GPU reconstruction (GPURecoTracking.h): the
/// tracking device's timeframe on the reconstruction's GPU, in the pool's
/// free memory after the TPC, borrowed per timeframe.
template <DetectorLayout Det>
class GPURecoTrackingOf final : public GPURecoTracking
{
 public:
  using RunConditions = Conditions<Det, true, ConditionsHolder::kGPUReco>;

  /// No native seeds: the vertex list, where an iteration needs one, is the
  /// own vertexer's.
  GPURecoTrackingOf() : mInterface(false) {}

  void appendInputs(std::vector<o2::framework::InputSpec>& inputs) final
  {
    auto own = measurementInputs<Det>(false);
    FrameSelectionOf<Det>::type::addMaskInputs(own);
    mConditions = std::make_unique<RunConditions>(own);
    inputs.insert(inputs.end(), own.begin(), own.end());
  }

  void appendOutputs(std::vector<o2::framework::OutputSpec>& outputs) final
  {
    const auto own = trackerOutputs<Det>();
    outputs.insert(outputs.end(), own.begin(), own.end());
  }

  void init(o2::framework::InitContext& ic, o2::gpu::GPUReconstruction& reconstruction) final
  {
    mConditions->init(ic);
    printConfiguration<Det>(ic);
    mInterface.initDevice(reconstruction);
  }

  bool finaliseCCDB(o2::framework::ConcreteDataMatcher& matcher, void* obj) final { return mConditions->finaliseCCDB(matcher, obj); }

  void run(o2::framework::ProcessingContext& pc, bool reconstructed) final
  {
    if (!reconstructed) {
      static_cast<void>(makeTrackerProducts<Det>(pc));
      return;
    }
    // Given back after the timeframe's end, which detaches the tracker.
    const auto borrowed = mInterface.context().borrow(tag());
    mInterface.useBlock(borrowed->block());
    trackTimeframe<Det>(pc, mInterface, *mConditions, false);
    LOGP(info, "{}: the GPU reconstruction's pool lent {:.1f} MB, the arena's peak {:.1f} MB", Det::name, static_cast<double>(borrowed->block().bytes) / 1.e6, static_cast<double>(mInterface.lastArenaPeakBytes()) / 1.e6);
  }

  void stop() final { mInterface.releaseDevice(); }

  void endOfStream() final { reportDropped<Det>(mInterface); }

 private:
  /// The pool's stack tag of the borrow, "GTRK" and the detector's origin
  /// as O2's qStr2Tag packs a tag: the first character lowest.
  [[nodiscard]] static std::uint64_t tag()
  {
    const std::string name = "GTRK" + detectorOrigin<Det>().template as<std::string>();
    std::uint64_t packed = 0U;
    for (std::size_t i = std::min<std::size_t>(name.size(), 8U); i-- > 0U;) {
      packed = (packed << 8U) | static_cast<std::uint8_t>(name[i]);
    }
    return packed;
  }

  TrackingInterface<Det> mInterface;
  std::unique_ptr<RunConditions> mConditions; ///< the detector's own conditions; the run-wide ones are the GPU reconstruction's
};

template <DetectorLayout Det>
std::unique_ptr<GPURecoTracking> makeGPURecoTrackingOf()
{
  return std::make_unique<GPURecoTrackingOf<Det>>();
}

} // namespace o2::gtrk::workflow

#endif // GTRK_WORKFLOW_TRACKERDEVICE_H_
