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

#include "CADSupport/O2BVHSurfaceSolid.h"
#include "DetectorsBase/O2Tessellated.h"

#include <RZip.h>
#include <TBufferFile.h>
#include <TFile.h>
#include <TGeoBoolNode.h>
#include <TGeoCompositeShape.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoMatrix.h>
#include <TGeoScaledShape.h>
#include <TGeoShapeAssembly.h>
#include <TGeoVolume.h>
#include <TKey.h>
#include <TMD5.h>
#include <TROOT.h>
#include <TSystem.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace
{
using json = nlohmann::json;
using Clock = std::chrono::steady_clock;
using Shape = TGeoShape;
using Mesh = o2::base::O2Tessellated;
using Exact = o2::cad::O2BVHSurfaceSolid;
using Point = std::array<double, 3>;

void require(bool condition, const std::string& message)
{
  if (!condition) {
    throw std::runtime_error(message);
  }
}

double seconds(Clock::time_point start)
{
  return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Options {
  std::string input, output, key, report, summary, allowlist;
  int compression = 206;
  bool share = false;
};

void usage()
{
  std::cout << "Usage: o2-cadsupport-reduce-geometry --input FILE --key KEY --report JSON --summary TEXT\n"
               "       [--output NEW.root] [--compression ROOT_SETTING] [--share-identical]\n"
               "       [--approximate PASSIVE_ALLOWLIST.json]\n"
               "Omit --output for an inventory. Supply a file with one TGeoVolume or TGeoManager key.\n"
               "Compression is encoded as ROOT algorithm * 100 + level (default 206, LZMA 6).\n"
               "Sharing compares CAD shape streams including names and excluding the ROOT shape index.\n";
}

Options parse(int argc, char** argv)
{
  Options options;
  std::map<std::string_view, std::string*> paths{
    {"--input", &options.input}, {"--output", &options.output}, {"--key", &options.key}, {"--report", &options.report}, {"--summary", &options.summary}, {"--approximate", &options.allowlist}};
  for (int i = 1; i < argc; ++i) {
    const std::string_view option = argv[i];
    if (option == "--share-identical") {
      options.share = true;
      continue;
    }
    require(i + 1 < argc, "Missing value for " + std::string(option));
    const std::string value = argv[++i];
    if (option == "--compression") {
      std::size_t consumed = 0;
      options.compression = std::stoi(value, &consumed);
      const int algorithm = options.compression / 100, level = options.compression % 100;
      require(consumed == value.size() &&
                (options.compression == 0 || ((algorithm == 1 || algorithm == 2 || algorithm == 4 || algorithm == 5) &&
                                              level >= 1 && level <= 9)),
              "Expected 0 or a supported ROOT compression algorithm (1, 2, 4, 5) and level (1-9)");
    } else {
      require(paths.count(option) != 0, "Unknown option " + std::string(option));
      *paths.at(option) = value;
    }
  }
  require(!options.input.empty() && !options.key.empty() && !options.report.empty() && !options.summary.empty(),
          "Input, key, report and summary are required");
  require(!options.output.empty() || (!options.share && options.allowlist.empty()), "Reductions require an output path");
  require(!options.share || options.allowlist.empty(), "Run shape sharing and approximation separately");
  std::set<std::filesystem::path> destinations;
  for (const auto& path : {options.output, options.report, options.summary}) {
    if (!path.empty()) {
      require(!std::filesystem::exists(std::filesystem::symlink_status(path)) &&
                destinations.insert(std::filesystem::weakly_canonical(path)).second,
              "Output paths must be distinct and new: " + path);
    }
  }
  return options;
}

json fileInfo(TFile& file, const TKey& key)
{
  const auto fileBytes = std::filesystem::file_size(file.GetName());
  return {{"file_bytes", fileBytes},
          {"key", key.GetName()},
          {"key_class", key.GetClassName()},
          {"key_record_bytes", key.GetNbytes()},
          {"key_header_bytes", key.GetKeylen()},
          {"key_payload_disk_bytes", key.GetNbytes() - key.GetKeylen()},
          {"key_payload_uncompressed_bytes", key.GetObjlen()},
          {"bytes_outside_key", fileBytes - key.GetNbytes()},
          {"root_compression_setting", file.GetCompressionSettings()}};
}

struct Occurrence {
  std::string path;
  TGeoVolume* volume;
  TGeoHMatrix world;
};

struct Geometry {
  std::vector<Occurrence> placements;
  std::set<TGeoVolume*> volumes;
  std::vector<Shape*> shapeOrder;
  std::map<Shape*, std::vector<std::size_t>> occurrences;
  std::map<Shape*, std::vector<Shape*>> operands;
  std::set<Shape*> usedAsOperand;

  void visitShape(Shape* shape)
  {
    if (!operands.try_emplace(shape).second) {
      return;
    }
    shapeOrder.push_back(shape);
    auto& children = operands.at(shape);
    if (auto* composite = dynamic_cast<TGeoCompositeShape*>(shape)) {
      auto* node = composite->GetBoolNode();
      require(node != nullptr, "Composite shape has no Boolean node");
      children = {node->GetLeftShape(), node->GetRightShape()};
    } else if (auto* scaled = dynamic_cast<TGeoScaledShape*>(shape)) {
      children = {scaled->GetShape()};
    }
    for (auto* child : children) {
      require(child != nullptr, "Missing shape operand");
      usedAsOperand.insert(child);
      visitShape(child);
    }
  }

  void visit(TGeoVolume* volume, const std::string& path, const TGeoHMatrix& matrix, unsigned depth = 0)
  {
    require(depth < 128 && volume && volume->GetShape(), "Invalid volume hierarchy at " + path);
    volumes.insert(volume);
    visitShape(volume->GetShape());
    occurrences[volume->GetShape()].push_back(placements.size());
    placements.push_back({path, volume, matrix});
    for (int i = 0; i < volume->GetNdaughters(); ++i) {
      auto* node = volume->GetNode(i);
      TGeoHMatrix child(matrix);
      child.Multiply(node->GetMatrix());
      visit(node->GetVolume(), path + "/" + node->GetName(), child, depth + 1);
    }
  }

  std::vector<std::string> paths(Shape* shape) const
  {
    std::vector<std::string> result;
    auto it = occurrences.find(shape);
    if (it != occurrences.end()) {
      for (auto index : it->second) {
        result.push_back(placements[index].path);
      }
    }
    return result;
  }
};

void shapeStream(TBufferFile& buffer, Shape* shape, const std::vector<Shape*>& operands = {})
{
  // Mark direct operands as prior references to exclude their bodies from this size estimate.
  unsigned offset = 2;
  std::set<Shape*> mapped;
  for (auto* child : operands) {
    if (mapped.insert(child).second) {
      buffer.MapObject(child, offset++);
    }
  }
  buffer.WriteObjectAny(shape, shape->IsA());
}

void shareStream(TBufferFile& buffer, Shape* shape)
{
  // The manager registry's index is not part of a solid's geometry.
  const int index = shape->GetId();
  shape->SetId(0);
  try {
    shapeStream(buffer, shape);
  } catch (...) {
    shape->SetId(index);
    throw;
  }
  shape->SetId(index);
}

bool shareable(Shape* shape)
{
  return shape->IsA() == Mesh::Class() || shape->IsA() == Exact::Class();
}

std::string digest(const TBufferFile& buffer)
{
  TMD5 md5;
  md5.Update(reinterpret_cast<const unsigned char*>(buffer.Buffer()), buffer.Length());
  md5.Final();
  return md5.AsString();
}

int standaloneCompressedBytes(TBufferFile& input, int setting)
{
  if (setting == 0 || input.Length() <= 256) {
    return input.Length();
  }
  const auto algorithm = static_cast<ROOT::RCompressionSetting::EAlgorithm::EValues>(setting / 100);
  std::vector<char> block(std::min(input.Length(), int(kMAXZIPBUF)));
  int compressed = 0;
  for (int offset = 0; offset < input.Length();) {
    int length = std::min(input.Length() - offset, int(kMAXZIPBUF));
    int available = block.size(), written = 0;
    R__zipMultipleAlgorithm(setting % 100, &length, input.Buffer() + offset, &available, block.data(), &written, algorithm);
    if (written <= 0 || written >= length) {
      return input.Length();
    }
    offset += length;
    compressed += written;
  }
  return compressed;
}

void increment(json& object, const char* key, long long value)
{
  auto result = object.value(key, 0LL) + value;
  object[key] = result;
}

void countExact(const Exact& shape, json& totals)
{
  for (const auto& face : shape.GetSurfaceRecords()) {
    // Field-payload estimate using ROOT primitive widths. Vector lengths and streamer envelopes
    // are included in the standalone shape measurement, outside this subdivision.
    increment(totals, "faces", 1);
    increment(totals, "surface_field_bytes_estimate", 4 + 3 * 3 * 8 + 2 + 8 * face.scalars.size());
    increment(totals, "trims_and_edge_ids_bytes_estimate",
              8 * face.polygonPoints.size() + 4 * face.wireSizes.size() +
                4 * face.boundaryEdgeIds.size() + face.boundaryEdgeFlags.size());
    for (const auto& curve : face.curves) {
      increment(totals, "trim_curves", 1);
      increment(totals, "trims_and_edge_ids_bytes_estimate",
                2 * 4 + 9 * 8 + 8 * (curve.poles.size() + curve.weights.size() + curve.knots.size()));
    }
  }
}

struct Measurement {
  json details;
  std::map<Shape*, int> bytes;
  std::map<Shape*, Shape*> duplicates;
};

Measurement measure(TGeoVolume* top, const Geometry& geometry, bool approximate)
{
  Measurement result;
  json classes = json::object(), exact = json::object(), mesh = json::object();
  long long shapeBytes = 0, repeatedShapeBytes = 0, sharedReferences = 0;
  std::map<std::string, std::vector<Shape*>> signatures;
  for (auto* shape : geometry.shapeOrder) {
    TBufferFile stream(TBuffer::kWrite);
    // An assembly shape points back into the hierarchy. Count it with the hierarchy.
    if (shape->IsAssembly()) {
      continue;
    }
    shapeStream(stream, shape, geometry.operands.at(shape));
    const auto bytes = stream.Length();
    result.bytes[shape] = bytes;
    shapeBytes += bytes;
    auto& category = classes[shape->ClassName()];
    if (category.is_null()) {
      category = json::object();
    }
    increment(category, "unique_shape_objects", 1);
    increment(category, "standalone_uncompressed_bytes_estimate", bytes);
    if (auto* solid = dynamic_cast<const Exact*>(shape)) {
      countExact(*solid, exact);
    }
    if (auto* solid = dynamic_cast<const Mesh*>(shape)) {
      increment(mesh, "vertices", solid->GetNvertices());
      increment(mesh, "facets", solid->GetNfacets());
      increment(mesh, "xyz_bytes_estimate", 24LL * solid->GetNvertices());
      increment(mesh, "facet_index_and_count_bytes_estimate", 20LL * solid->GetNfacets());
      increment(mesh, "normal_bytes_if_present_estimate", 24LL * solid->GetNfacets());
    }
    if (auto it = geometry.occurrences.find(shape); it != geometry.occurrences.end()) {
      sharedReferences += it->second.size() - 1;
    }
    if (!approximate && shareable(shape) && geometry.occurrences.count(shape) && !geometry.usedAsOperand.count(shape)) {
      TBufferFile normalized(TBuffer::kWrite);
      shareStream(normalized, shape);
      auto& matches = signatures[digest(normalized)];
      auto it = std::find_if(matches.begin(), matches.end(), [&](auto* candidate) {
        TBufferFile previous(TBuffer::kWrite);
        shareStream(previous, candidate);
        return normalized.Length() == previous.Length() &&
               std::memcmp(normalized.Buffer(), previous.Buffer(), normalized.Length()) == 0;
      });
      if (it == matches.end()) {
        matches.push_back(shape);
      } else {
        result.duplicates.emplace(shape, *it);
        repeatedShapeBytes += bytes;
      }
    }
  }
  TBufferFile hierarchy(TBuffer::kWrite);
  unsigned offset = 2;
  for (auto* shape : geometry.shapeOrder) {
    if (!shape->IsAssembly()) {
      hierarchy.MapObject(shape, offset++);
    }
  }
  hierarchy.WriteObjectAny(top, top->IsA());
  result.details = {{"shape_classes", classes},
                    {"shape_streams_uncompressed_bytes_estimate", shapeBytes},
                    {"exact_surface_fields", exact},
                    {"tessellation_fields", mesh},
                    {"hierarchy_uncompressed_bytes_estimate", hierarchy.Length()},
                    {"unique_volumes", geometry.volumes.size()},
                    {"placement_paths_including_root", geometry.placements.size()},
                    {"additional_placement_references_to_same_nonassembly_shape", sharedReferences},
                    {"additional_equivalent_leaf_shapes", result.duplicates.size()},
                    {"additional_equivalent_shape_bytes_estimate", repeatedShapeBytes}};
  std::set<const TGeoMaterial*> materials;
  for (const auto* volume : geometry.volumes) {
    if (const auto* medium = volume->GetMedium()) {
      materials.insert(medium->GetMaterial());
    }
  }
  result.details["distinct_material_objects"] = materials.size();
  return result;
}

json share(const Geometry& geometry, const Measurement& measure, int compression)
{
  json changes = json::array();
  for (auto* duplicate : geometry.shapeOrder) {
    auto it = measure.duplicates.find(duplicate);
    if (it == measure.duplicates.end()) {
      continue;
    }
    auto* canonical = it->second;
    for (auto placement : geometry.occurrences.at(duplicate)) {
      geometry.placements[placement].volume->SetShape(canonical);
    }
    TBufferFile isolated(TBuffer::kWrite);
    shapeStream(isolated, duplicate);
    changes.push_back({{"operation", "share-identical-shape"},
                       {"shape", duplicate->GetName()},
                       {"class", duplicate->ClassName()},
                       {"placement_paths", geometry.paths(duplicate)},
                       {"canonical_shape_paths", geometry.paths(canonical)},
                       {"tolerance_cm", 0.},
                       {"estimated_uncompressed_bytes_removed", measure.bytes.at(duplicate)},
                       {"standalone_compressed_bytes_estimate", standaloneCompressedBytes(isolated, compression)},
                       {"checks", {"byte-for-byte identical shape stream after neutralizing the ROOT registry index", "Boolean and scaled operands excluded", "only the volume shape pointer was changed"}}});
  }
  return changes;
}

Point coordinates(const Mesh::Vertex_t& vertex)
{
  return {vertex[0], vertex[1], vertex[2]};
}

Point normal(const Point& a, const Point& b, const Point& c)
{
  const Point u{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const Point v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
  return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
}

using TransversePoint = std::array<double, 2>;

double radialBoxClearance(const TransversePoint& lower, const TransversePoint& upper)
{
  return std::hypot(std::max({lower[0], -upper[0], 0.}), std::max({lower[1], -upper[1], 0.}));
}

double radiusLowerBound(const TGeoBBox& box, const TGeoHMatrix& transform)
{
  constexpr double infinity = std::numeric_limits<double>::infinity();
  std::array<double, 2> lower{infinity, infinity}, upper{-infinity, -infinity};
  const Point half{box.GetDX(), box.GetDY(), box.GetDZ()};
  for (int corner = 0; corner < 8; ++corner) {
    Point local, world;
    for (int axis = 0; axis < 3; ++axis) {
      local[axis] = box.GetOrigin()[axis] + ((corner & (1 << axis)) ? half[axis] : -half[axis]);
    }
    transform.LocalToMaster(local.data(), world.data());
    for (int axis = 0; axis < 2; ++axis) {
      lower[axis] = std::min(lower[axis], world[axis]);
      upper[axis] = std::max(upper[axis], world[axis]);
    }
  }
  return radialBoxClearance(lower, upper);
}

// A closed annulus can clear the beam even though its overall box covers the
// axis. Bounding individual projected facets still encloses the full surface.
double meshRadiusLowerBound(const Mesh& mesh, const TGeoHMatrix& transform, double requiredClearance)
{
  const double boxClearance = radiusLowerBound(mesh, transform);
  if (boxClearance > requiredClearance) {
    return boxClearance;
  }
  std::vector<TransversePoint> projected(mesh.GetNvertices());
  for (int i = 0; i < mesh.GetNvertices(); ++i) {
    const auto local = coordinates(mesh.GetVertex(i));
    Point world;
    transform.LocalToMaster(local.data(), world.data());
    projected[i] = {world[0], world[1]};
  }
  constexpr double infinity = std::numeric_limits<double>::infinity();
  double clearance = infinity;
  for (int i = 0; i < mesh.GetNfacets(); ++i) {
    const auto& facet = mesh.GetFacet(i);
    require(facet.GetNvert() == 3, "Grid mode requires triangular facets");
    TransversePoint lower{infinity, infinity}, upper{-infinity, -infinity};
    for (int j = 0; j < 3; ++j) {
      const int index = facet[j];
      require(index >= 0 && index < int(projected.size()), "Invalid facet index");
      for (int axis = 0; axis < 2; ++axis) {
        const auto coordinate = projected[index][axis];
        require(std::isfinite(coordinate), "Invalid projected mesh coordinate");
        lower[axis] = std::min(lower[axis], coordinate);
        upper[axis] = std::max(upper[axis], coordinate);
      }
    }
    clearance = std::min(clearance, radialBoxClearance(lower, upper));
  }
  return clearance;
}

bool protectedName(std::string name)
{
  std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) { return std::tolower(c); });
  for (std::string_view token : {"silicon", "sensor", "chip", "active", "vacuum", "aperture", "beam", "pipe", "beryllium"}) {
    if (name.find(token) != std::string::npos) {
      return true;
    }
  }
  return false;
}

json approximate(const Geometry& geometry, const Measurement& measurement, const std::string& allowlist, int compression)
{
  std::ifstream stream(allowlist);
  require(bool(stream), "Cannot open passive allowlist");
  const auto manifest = json::parse(stream);
  const auto& parts = manifest.at("passive_parts");
  require(parts.is_array() && !parts.empty(), "The passive_parts allowlist must contain explicit placement paths");
  const double beamRadius = manifest.value("protected_beam_radius_cm", 3.);
  require(std::isfinite(beamRadius) && beamRadius >= 3., "The protected beam radius must be at least 3 cm");
  const auto& protectedPaths = manifest.value("protected_paths", json::array());
  require(protectedPaths.is_array(), "protected_paths must contain placement path prefixes");

  std::map<std::string, const Occurrence*> placements;
  std::map<TGeoVolume*, std::vector<const Occurrence*>> byVolume;
  for (const auto& occurrence : geometry.placements) {
    byVolume[occurrence.volume].push_back(&occurrence);
    require(placements.emplace(occurrence.path, &occurrence).second, "Ambiguous placement path: " + occurrence.path);
  }
  std::map<TGeoVolume*, double> tolerances;
  std::set<std::string> requestedPaths;
  for (const auto& part : parts) {
    const auto path = part.at("path").get<std::string>();
    const auto tolerance = part.at("max_surface_shift_cm").get<double>();
    require(std::isfinite(tolerance) && tolerance > 0., "Expected a positive shift tolerance in cm for " + path);
    require(placements.count(path) != 0 && requestedPaths.insert(path).second, "Unknown or repeated placement: " + path);
    auto* volume = placements.at(path)->volume;
    auto [it, inserted] = tolerances.emplace(volume, tolerance);
    require(inserted || it->second == tolerance, "All instances of one logical volume need the same tolerance");
  }

  json changes = json::array();
  for (const auto& occurrence : geometry.placements) {
    auto* volume = occurrence.volume;
    auto selected = tolerances.find(volume);
    if (selected == tolerances.end() || byVolume.at(volume).front() != &occurrence) {
      continue;
    }
    const double tolerance = selected->second;
    auto* source = dynamic_cast<Mesh*>(volume->GetShape());
    const auto* medium = volume->GetMedium();
    const auto* material = medium ? medium->GetMaterial() : nullptr;
    require(volume->GetNdaughters() == 0 && source && source->IsA() == Mesh::Class() && source->IsClosedBody() &&
              !geometry.usedAsOperand.count(source) && medium && medium->GetParam(0) == 0. &&
              material && material->GetDensity() > 0. && std::abs(material->GetZ() - 14.) > 1.e-6 &&
              std::abs(material->GetZ() - 4.) > 1.e-6 && !protectedName(material->GetName()) &&
              !protectedName(source->GetName()),
            "Approximation requires a closed passive O2Tessellated leaf outside the protected set: " + occurrence.path);
    std::vector<std::string> paths;
    double clearance = std::numeric_limits<double>::infinity();
    for (const auto* placement : byVolume.at(volume)) {
      const auto& path = placement->path;
      require(requestedPaths.count(path) && !protectedName(path.substr(path.find_last_of('/') + 1)) && !placement->world.IsScale(),
              "Unlisted, protected or scaled placement: " + path);
      const double requiredClearance = beamRadius + tolerance + TGeoShape::Tolerance();
      const double placementClearance = meshRadiusLowerBound(*source, placement->world, requiredClearance);
      require(placementClearance > requiredClearance, "Cannot certify clearance from the protected beam cylinder: " + path);
      clearance = std::min(clearance, placementClearance);
      for (const auto& prefix : protectedPaths) {
        const auto name = prefix.get<std::string>();
        require(!name.empty() && path != name && !path.starts_with(name + "/"), "Protected path: " + path);
      }
      paths.push_back(path);
    }
    // Dyadic grid coordinates leave low mantissa bits at zero for the file compressor.
    // A vertex moves by at most sqrt(3) * grid / 2; the same bound holds at each
    // barycentric point on the corresponding triangles in both directions.
    const double grid = std::exp2(std::floor(std::log2(tolerance * (2. / std::sqrt(3.)))));
    require(std::isfinite(grid) && grid > 0., "Cannot form a grid for " + occurrence.path);
    std::vector<Mesh::Vertex_t> vertices;
    std::set<Point> unique;
    double maxShift = 0.;
    for (int i = 0; i < source->GetNvertices(); ++i) {
      const auto a = coordinates(source->GetVertex(i));
      Point b;
      for (int axis = 0; axis < 3; ++axis) {
        b[axis] = std::round(a[axis] / grid) * grid;
        if (b[axis] == 0.) {
          b[axis] = 0.; // use a single zero representation
        }
      }
      const double shift = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
      require(std::isfinite(shift) && shift <= tolerance && unique.insert(b).second,
              "Grid exceeds the displacement budget or merges vertices at " + occurrence.path);
      maxShift = std::max(maxShift, shift);
      vertices.emplace_back(b[0], b[1], b[2]);
    }
    require(maxShift > 0., "Grid leaves all vertices unchanged at " + occurrence.path);
    auto* candidate = new Mesh(source->GetName(), vertices);
    std::map<std::pair<int, int>, std::pair<int, int>> edges;
    for (int i = 0; i < source->GetNfacets(); ++i) {
      const auto& facet = source->GetFacet(i);
      require(facet.GetNvert() == 3, "Grid mode requires triangular facets");
      for (int j = 0; j < 3; ++j) {
        const int from = facet[j], to = facet[(j + 1) % 3];
        require(from >= 0 && to >= 0 && from < int(vertices.size()) && to < int(vertices.size()) && from != to,
                "Invalid facet index");
        auto& [count, orientation] = edges[std::minmax(from, to)];
        ++count;
        orientation += from < to ? 1 : -1;
      }
      const auto before = normal(coordinates(source->GetVertex(facet[0])), coordinates(source->GetVertex(facet[1])),
                                 coordinates(source->GetVertex(facet[2])));
      const auto after = normal(coordinates(vertices[facet[0]]), coordinates(vertices[facet[1]]),
                                coordinates(vertices[facet[2]]));
      require(before[0] * after[0] + before[1] * after[1] + before[2] * after[2] > 0. &&
                candidate->AddFacet(facet[0], facet[1], facet[2]),
              "Grid degenerates or reverses a facet at " + occurrence.path);
    }
    require(std::all_of(edges.begin(), edges.end(), [](const auto& edge) { return edge.second == std::pair{2, 0}; }),
            "Mesh lacks paired oppositely oriented edges at " + occurrence.path);
    candidate->CloseShape(true, false, false);
    require(candidate->IsClosedBody(), "Candidate failed closure at " + occurrence.path);
    volume->SetShape(candidate);
    // The default volume streamer omits voxel structures; O2 builds them when closing the detector.
    for (auto it = geometry.placements.rbegin(); it != geometry.placements.rend(); ++it) {
      if (std::any_of(paths.begin(), paths.end(), [&](const auto& path) { return path.starts_with(it->path + "/"); })) {
        if (auto* assembly = dynamic_cast<TGeoShapeAssembly*>(it->volume->GetShape())) {
          assembly->NeedsBBoxRecompute();
          assembly->ComputeBBox();
        }
      }
    }
    TBufferFile buffer(TBuffer::kWrite);
    shapeStream(buffer, candidate);
    TBufferFile reference(TBuffer::kWrite);
    shapeStream(reference, source);
    changes.push_back({{"operation", "quantize-passive-triangular-mesh"},
                       {"shape", source->GetName()},
                       {"class", source->ClassName()},
                       {"placement_paths", paths},
                       {"tolerance_cm", tolerance},
                       {"measured_max_vertex_shift_cm", maxShift},
                       {"grid_pitch_cm", grid},
                       {"protected_beam_radius_cm", beamRadius},
                       {"baseline_beam_clearance_lower_bound_cm", clearance},
                       {"baseline_shape_uncompressed_bytes_estimate", measurement.bytes.at(source)},
                       {"candidate_shape_uncompressed_bytes_estimate", buffer.Length()},
                       {"baseline_shape_standalone_compressed_bytes_estimate", standaloneCompressedBytes(reference, compression)},
                       {"candidate_shape_standalone_compressed_bytes_estimate", standaloneCompressedBytes(buffer, compression)},
                       {"checks", {"protected media, names, paths, shapes and central beam cylinder excluded", "all instances of the logical volume explicitly allowlisted", "triangle correspondence, bounded displacement, oriented edge pairing and closure", "volume, material and placement pointers retained"}},
                       {"requires_validation", {"self-intersections, overlaps, material paths, navigation and transport"}}});
  }
  return changes;
}

void writeText(const std::string& path, const std::string& value)
{
  auto* file = std::fopen(path.c_str(), "wx");
  require(file != nullptr, "Cannot create report file: " + path);
  const auto written = std::fwrite(value.data(), 1, value.size(), file);
  const int closed = std::fclose(file);
  require(written == value.size() && closed == 0, "Cannot write report file: " + path);
}

struct ImportedGeometry {
  std::unique_ptr<TGeoManager> manager;
  TGeoVolume* top = nullptr;
  double importSeconds = 0.;
};

ImportedGeometry importGeometry(const std::string& file, const std::string& key, bool managerKey)
{
  ImportedGeometry result;
  if (!managerKey) {
    result.manager = std::make_unique<TGeoManager>("cadReduction", "CAD geometry input");
  }
  const auto start = Clock::now();
  if (managerKey) {
    result.manager.reset(TGeoManager::Import(file.c_str(), key.c_str()));
    if (result.manager) {
      result.top = result.manager->GetTopVolume();
    }
  } else {
    result.top = TGeoVolume::Import(file.c_str(), key.c_str());
  }
  result.importSeconds = seconds(start);
  require(result.top != nullptr, "Cannot import geometry from " + file);
  return result;
}

void run(const Options& options)
{
  // Explicitly load the standard dictionary even on platforms where dead stripping
  // would otherwise defer loading until the first CAD object is read.
  require(gSystem->Load("libO2CADSupport") >= 0, "Cannot load standard O2 CADSupport library");
  json report{{"schema_version", 1}, {"root_version", gROOT->GetVersion()}, {"input", options.input}, {"changes", json::array()}};
  bool managerKey = false;
  {
    TFile source(options.input.c_str(), "READ");
    require(!source.IsZombie() && source.GetListOfKeys()->GetSize() == 1, "Expected one geometry key in the input ROOT file");
    const auto* key = source.GetKey(options.key.c_str());
    const auto* type = key ? TClass::GetClass(key->GetClassName()) : nullptr;
    managerKey = type == TGeoManager::Class();
    require(type && (managerKey || type->InheritsFrom(TGeoVolume::Class())),
            "The selected key must contain a TGeoManager or TGeoVolume");
    require(!managerKey || (!options.share && options.allowlist.empty()),
            "Shape changes require a single exported TGeoVolume and its placement hierarchy");
    report["baseline_file"] = fileInfo(source, *key);
  }
  {
    const auto imported = importGeometry(options.input, options.key, managerKey);
    auto* top = imported.top;
    report["baseline_import_wall_seconds"] = imported.importSeconds;
    Geometry geometry;
    geometry.visit(top, "/" + std::string(top->GetName()), TGeoHMatrix{});
    const auto measurement = measure(top, geometry, !options.allowlist.empty());
    report["baseline_breakdown"] = measurement.details;
    if (options.share) {
      report["changes"] = share(geometry, measurement, options.compression);
    } else if (!options.allowlist.empty()) {
      report["changes"] = approximate(geometry, measurement, options.allowlist, options.compression);
    }
    if (!options.output.empty()) {
      const auto writing = Clock::now();
      TFile candidate(options.output.c_str(), "CREATE", "", options.compression);
      require(!candidate.IsZombie(), "Cannot create candidate file");
      const int written = managerKey ? candidate.WriteObject(imported.manager.get(), options.key.c_str()) : candidate.WriteObject(top, options.key.c_str());
      require(written > 0, "Could not write geometry");
      candidate.Close();
      require(!candidate.TestBit(TFile::kWriteError), "ROOT reported a candidate write error");
      report["write_wall_seconds"] = seconds(writing);
    }
  }
  if (!options.output.empty()) {
    report["output"] = options.output;
    TFile candidate(options.output.c_str(), "READ");
    const auto* key = candidate.GetKey(options.key.c_str());
    require(!candidate.IsZombie() && key, "The output ROOT file did not reopen");
    report["candidate_file"] = fileInfo(candidate, *key);
    candidate.Close();
    const auto imported = importGeometry(options.output, options.key, managerKey);
    report["candidate_import_wall_seconds"] = imported.importSeconds;
    report["bytes_saved"] = report["baseline_file"]["file_bytes"].get<long long>() -
                            report["candidate_file"]["file_bytes"].get<long long>();
    report["file_operation"] = {{"operation", managerKey ? "ROOT manager rewrite" : "ROOT volume rewrite"},
                                {"compression_setting", options.compression},
                                {"placement_scope", "/" + std::string(imported.top->GetName())},
                                {"tolerance_cm", 0.},
                                {"checks", {"output key readback", "geometry import with standard TGeo and O2 dictionaries"}}};
    if (managerKey) {
      report["file_operation"]["regenerated_on_import"] = "TGeo manager voxelization";
    }
    report["checks"] = {{"geometry_reopened", true}, {"detector_validation", "external"}};
  }
  report["accounting_note"] =
    "ROOT file and key sizes are measured. Nested objects share a compressed record. "
    "Standalone streams and field sizes estimate uncompressed attribution; their framing "
    "and reference-map overhead differ from those in the shared key. Isolated compressed shape sizes "
    "estimate contributions without the surrounding key.";
  writeText(options.report, report.dump(2) + '\n');
  std::ostringstream summary;
  summary << "CAD geometry storage\n\n"
          << "Input file " << report["baseline_file"]["file_bytes"] << " bytes\n"
          << "Input geometry import " << report["baseline_import_wall_seconds"] << " s\n";
  for (const auto& [name, category] : report["baseline_breakdown"]["shape_classes"].items()) {
    summary << name << "  " << category["unique_shape_objects"] << " shapes, "
            << category["standalone_uncompressed_bytes_estimate"] << " estimated uncompressed bytes\n";
  }
  summary << "Volume and placement hierarchy  "
          << report["baseline_breakdown"]["hierarchy_uncompressed_bytes_estimate"]
          << " estimated uncompressed bytes\n";
  if (!options.output.empty()) {
    summary << "\nOutput file " << report["candidate_file"]["file_bytes"] << " bytes\n"
            << "Measured bytes saved " << report["bytes_saved"] << "\n"
            << "Output geometry import " << report["candidate_import_wall_seconds"] << " s\n"
            << "ROOT compression setting " << options.compression << "\n"
            << "Shape changes " << report["changes"].size() << "\n"
            << "The candidate reopened in ROOT. Detector comparisons are recorded by the validation driver.\n";
  }
  summary << '\n'
          << report["accounting_note"].get<std::string>() << '\n';
  writeText(options.summary, summary.str());
}
} // namespace

int main(int argc, char** argv)
{
  if (argc == 2 && std::string_view(argv[1]) == "--help") {
    usage();
    return 0;
  }
  try {
    run(parse(argc, argv));
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
