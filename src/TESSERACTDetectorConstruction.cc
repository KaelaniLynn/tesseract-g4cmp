#include "TESSERACTDetectorConstruction.hh"
#include "TESSERACTDetectorParameters.hh"
#include "TESSERACTFilmModel.hh"

#include "G4Box.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4Colour.hh"
#include "G4Exception.hh"
#include "G4ExtrudedSolid.hh"
#include "G4GeometryManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4MultiUnion.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4PVPlacement.hh"
#include "G4RotationMatrix.hh"
#include "G4RunManager.hh"
#include "G4SolidStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Transform3D.hh"
#include "G4TwoVector.hh"
#include "G4VisAttributes.hh"
#include "G4VSolid.hh"
#include "G4CMPPhononElectrode.hh"
#include "G4MaterialPropertiesTable.hh"
#include "G4Version.hh"


#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

using namespace TESSERACTDetectorParameters;

namespace {

// The TES and fin outlines are built directly as polygons.  This avoids the
// subtraction-solid instability encountered in the original geometry.

std::vector<G4TwoVector> MakeTungstenTES(
    G4double rectangleLength,
    G4double rectangleWidth,
    G4double semicircleRadius) {
  std::vector<G4TwoVector> vertices;
  constexpr G4int numberOfArcSegments = 100;
  const G4double leftCenterX = -0.5 * rectangleLength;
  const G4double rightCenterX = 0.5 * rectangleLength;

  vertices.emplace_back(leftCenterX, -0.5 * rectangleWidth);
  vertices.emplace_back(rightCenterX, -0.5 * rectangleWidth);

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (-90.0 + 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        rightCenterX + semicircleRadius * std::cos(angle),
        semicircleRadius * std::sin(angle));
  }

  vertices.emplace_back(rightCenterX, 0.5 * rectangleWidth);
  vertices.emplace_back(leftCenterX, 0.5 * rectangleWidth);

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (90.0 + 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        leftCenterX + semicircleRadius * std::cos(angle),
        semicircleRadius * std::sin(angle));
  }

  return vertices;
}

std::vector<G4TwoVector> MakeLeftAlFin(
    G4double radius,
    G4double centralGap,
    G4double cutoutX,
    G4double cutoutY,
    G4double tesRectangleLength,
    G4double tesRectangleWidth,
    G4double tesRadius) {
  std::vector<G4TwoVector> vertices;
  constexpr G4int numberOfArcSegments = 100;
  const G4double edgeX = -0.5 * centralGap;
  const G4double notchX = -0.5 * cutoutX;
  const G4double tesCenterX = -0.5 * tesRectangleLength;

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (90.0 + 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        edgeX + radius * std::cos(angle),
        radius * std::sin(angle));
  }

  vertices.emplace_back(edgeX, -0.5 * cutoutY);
  vertices.emplace_back(notchX, -0.5 * cutoutY);
  vertices.emplace_back(notchX, -0.5 * tesRectangleWidth);
  vertices.emplace_back(tesCenterX, -0.5 * tesRectangleWidth);

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (-90.0 - 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        tesCenterX + tesRadius * std::cos(angle),
        tesRadius * std::sin(angle));
  }

  vertices.emplace_back(tesCenterX, 0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, 0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, 0.5 * cutoutY);
  vertices.emplace_back(edgeX, 0.5 * cutoutY);
  return vertices;
}

std::vector<G4TwoVector> MakeRightAlFin(
    G4double radius,
    G4double centralGap,
    G4double cutoutX,
    G4double cutoutY,
    G4double tesRectangleLength,
    G4double tesRectangleWidth,
    G4double tesRadius) {
  std::vector<G4TwoVector> vertices;
  constexpr G4int numberOfArcSegments = 100;
  const G4double edgeX = 0.5 * centralGap;
  const G4double notchX = 0.5 * cutoutX;
  const G4double tesCenterX = 0.5 * tesRectangleLength;

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (-90.0 + 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        edgeX + radius * std::cos(angle),
        radius * std::sin(angle));
  }

  vertices.emplace_back(edgeX, 0.5 * cutoutY);
  vertices.emplace_back(notchX, 0.5 * cutoutY);
  vertices.emplace_back(notchX, 0.5 * tesRectangleWidth);
  vertices.emplace_back(tesCenterX, 0.5 * tesRectangleWidth);

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (90.0 - 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        tesCenterX + tesRadius * std::cos(angle),
        tesRadius * std::sin(angle));
  }

  vertices.emplace_back(tesCenterX, -0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, -0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, -0.5 * cutoutY);
  vertices.emplace_back(edgeX, -0.5 * cutoutY);
  return vertices;
}

std::vector<G4TwoVector> MakeLeftAlContact(
    G4double cutoutX,
    G4double tesRectangleLength,
    G4double tesRectangleWidth,
    G4double tesRadius) {
  std::vector<G4TwoVector> vertices;
  constexpr G4int numberOfArcSegments = 100;
  const G4double notchX = -0.5 * cutoutX;
  const G4double tesCenterX = -0.5 * tesRectangleLength;

  vertices.emplace_back(notchX, -0.5 * tesRectangleWidth);
  vertices.emplace_back(tesCenterX, -0.5 * tesRectangleWidth);
  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (-90.0 - 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        tesCenterX + tesRadius * std::cos(angle),
        tesRadius * std::sin(angle));
  }
  vertices.emplace_back(tesCenterX, 0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, 0.5 * tesRectangleWidth);
  std::reverse(vertices.begin(), vertices.end());
  return vertices;
}

std::vector<G4TwoVector> MakeRightAlContact(
    G4double cutoutX,
    G4double tesRectangleLength,
    G4double tesRectangleWidth,
    G4double tesRadius) {
  std::vector<G4TwoVector> vertices;
  constexpr G4int numberOfArcSegments = 100;
  const G4double notchX = 0.5 * cutoutX;
  const G4double tesCenterX = 0.5 * tesRectangleLength;

  vertices.emplace_back(notchX, 0.5 * tesRectangleWidth);
  vertices.emplace_back(tesCenterX, 0.5 * tesRectangleWidth);
  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (90.0 - 180.0 * static_cast<G4double>(i) / numberOfArcSegments) * deg;
    vertices.emplace_back(
        tesCenterX + tesRadius * std::cos(angle),
        tesRadius * std::sin(angle));
  }
  vertices.emplace_back(tesCenterX, -0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, -0.5 * tesRectangleWidth);
  std::reverse(vertices.begin(), vertices.end());
  return vertices;
}

std::vector<G4TwoVector> ClipPolygonToYRange(
    const std::vector<G4TwoVector>& input,
    G4double minimumY,
    G4double maximumY) {
  auto clipAtY = [](const std::vector<G4TwoVector>& polygon,
                    G4double boundaryY,
                    G4bool keepAbove) {
    std::vector<G4TwoVector> output;
    if (polygon.empty()) return output;

    const auto isInside = [boundaryY, keepAbove](const G4TwoVector& point) {
      return keepAbove ? point.y() >= boundaryY : point.y() <= boundaryY;
    };
    const auto intersection = [boundaryY](const G4TwoVector& first,
                                           const G4TwoVector& second) {
      const G4double fraction =
          (boundaryY - first.y()) / (second.y() - first.y());
      return G4TwoVector(
          first.x() + fraction * (second.x() - first.x()), boundaryY);
    };

    G4TwoVector previous = polygon.back();
    G4bool previousInside = isInside(previous);
    for (const auto& current : polygon) {
      const G4bool currentInside = isInside(current);
      if (currentInside != previousInside) {
        output.push_back(intersection(previous, current));
      }
      if (currentInside) output.push_back(current);
      previous = current;
      previousInside = currentInside;
    }
    return output;
  };

  return clipAtY(clipAtY(input, minimumY, true), maximumY, false);
}

G4bool PointsMatch(
    const G4TwoVector& first,
    const G4TwoVector& second,
    G4double tolerance) {
  return std::abs(first.x() - second.x()) <= tolerance &&
         std::abs(first.y() - second.y()) <= tolerance;
}

struct PolygonEdge {
  G4TwoVector start;
  G4TwoVector end;
};

void RemoveRedundantPolygonVertices(
    std::vector<G4TwoVector>& polygon,
    G4double tolerance) {
  G4bool removedVertex = true;
  while (removedVertex && polygon.size() > 3) {
    removedVertex = false;
    for (std::size_t index = 0; index < polygon.size(); ++index) {
      const G4TwoVector& previous =
          polygon[(index + polygon.size() - 1) % polygon.size()];
      const G4TwoVector& current = polygon[index];
      const G4TwoVector& next = polygon[(index + 1) % polygon.size()];

      const G4double incomingX = current.x() - previous.x();
      const G4double incomingY = current.y() - previous.y();
      const G4double outgoingX = next.x() - current.x();
      const G4double outgoingY = next.y() - current.y();
      const G4double cross =
          incomingX * outgoingY - incomingY * outgoingX;
      const G4double incomingLength =
          std::hypot(incomingX, incomingY);
      const G4double outgoingLength =
          std::hypot(outgoingX, outgoingY);
      const G4double dot =
          incomingX * outgoingX + incomingY * outgoingY;

      const G4bool coincident =
          PointsMatch(previous, current, tolerance) ||
          PointsMatch(current, next, tolerance);
      const G4bool collinear =
          std::abs(cross) <=
              tolerance * (incomingLength + outgoingLength) &&
          dot >= 0.0;
      if (coincident || collinear) {
        polygon.erase(polygon.begin() + index);
        removedVertex = true;
        break;
      }
    }
  }
}

// Build the exact outline of one complete fin bank.  Each nominal fin is
// clipped halfway through its 10 um overlap with its neighbor.  Opposing
// clipping edges then cancel, leaving one continuous exterior polygon and no
// Boolean-solid tree for Geant4 to navigate or triangulate.
//
// With numberOfFins == 1 the first and last fin are the same fin, so both clip
// bounds collapse to +/- finRadius and the clip is a no-op.  The single-QET
// layout therefore gets the exact unclipped fin outline that the P(x,y) kernel
// was fit against, with no special-case code path.
std::vector<G4TwoVector> MakeFinBankPolygon(
    const std::vector<G4TwoVector>& finVertices,
    G4int numberOfFins,
    G4double pitchY,
    G4double finRadius) {
  const G4double halfPitchY = 0.5 * pitchY;
  const G4double edgeTolerance = 1.0e-6 * um;
  const G4int centerFinIndex = (numberOfFins - 1) / 2;
  std::vector<PolygonEdge> boundaryEdges;

  for (G4int finIndex = 0; finIndex < numberOfFins; ++finIndex) {
    const G4double minimumY =
        finIndex == numberOfFins - 1 ? -finRadius : -halfPitchY;
    const G4double maximumY =
        finIndex == 0 ? finRadius : halfPitchY;
    auto clipped = ClipPolygonToYRange(
        finVertices, minimumY, maximumY);
    const G4double offsetY = (centerFinIndex - finIndex) * pitchY;
    for (auto& point : clipped) {
      point = G4TwoVector(point.x(), point.y() + offsetY);
    }

    for (std::size_t pointIndex = 0; pointIndex < clipped.size();
         ++pointIndex) {
      const G4TwoVector& start = clipped[pointIndex];
      const G4TwoVector& end = clipped[(pointIndex + 1) % clipped.size()];
      if (PointsMatch(start, end, edgeTolerance)) continue;

      const auto reverseEdge = std::find_if(
          boundaryEdges.begin(), boundaryEdges.end(),
          [&start, &end, edgeTolerance](const PolygonEdge& edge) {
            return PointsMatch(edge.start, end, edgeTolerance) &&
                   PointsMatch(edge.end, start, edgeTolerance);
          });
      if (reverseEdge != boundaryEdges.end()) {
        boundaryEdges.erase(reverseEdge);
      } else {
        boundaryEdges.push_back({start, end});
      }
    }
  }

  if (boundaryEdges.empty()) {
    throw std::runtime_error("Aluminum fin-bank boundary is empty");
  }

  std::vector<G4TwoVector> bankPolygon;
  bankPolygon.reserve(boundaryEdges.size());
  PolygonEdge current = boundaryEdges.back();
  boundaryEdges.pop_back();
  bankPolygon.push_back(current.start);
  G4TwoVector currentEnd = current.end;

  while (!boundaryEdges.empty()) {
    auto nextEdge = std::find_if(
        boundaryEdges.begin(), boundaryEdges.end(),
        [&currentEnd, edgeTolerance](const PolygonEdge& edge) {
          return PointsMatch(edge.start, currentEnd, edgeTolerance);
        });
    if (nextEdge == boundaryEdges.end()) {
      // This fallback also makes the helper insensitive to input winding.
      nextEdge = std::find_if(
          boundaryEdges.begin(), boundaryEdges.end(),
          [&currentEnd, edgeTolerance](const PolygonEdge& edge) {
            return PointsMatch(edge.end, currentEnd, edgeTolerance);
          });
      if (nextEdge == boundaryEdges.end()) {
        throw std::runtime_error(
            "Aluminum fin-bank boundary is not a single closed polygon");
      }
      std::swap(nextEdge->start, nextEdge->end);
    }

    bankPolygon.push_back(nextEdge->start);
    currentEnd = nextEdge->end;
    boundaryEdges.erase(nextEdge);
  }

  if (!PointsMatch(currentEnd, bankPolygon.front(), edgeTolerance)) {
    throw std::runtime_error(
        "Aluminum fin-bank boundary did not close");
  }
  // Remove the straight-line junction points between adjacent fins before
  // passing the contour to G4ExtrudedSolid.  Geant4 would remove the same
  // points internally and emit GeomSolids1001 warnings for each bank.
  RemoveRedundantPolygonVertices(bankPolygon, edgeTolerance);
  return bankPolygon;
}

G4MultiUnion* MakeContactBankSolid(
    const G4String& name,
    G4ExtrudedSolid* contactSolid,
    G4int numberOfContacts,
    G4double pitchY) {
  auto* bank = new G4MultiUnion(name);
  const G4int centerContactIndex = (numberOfContacts - 1) / 2;
  for (G4int contactIndex = 0; contactIndex < numberOfContacts;
       ++contactIndex) {
    const G4double contactY =
        (centerContactIndex - contactIndex) * pitchY;
    bank->AddNode(
        *contactSolid,
        G4Transform3D(
            G4RotationMatrix(), G4ThreeVector(0.0, contactY, 0.0)));
  }
  bank->Voxelize();
  return bank;
}

struct AluminumChannelVolumes {
  G4VPhysicalVolume* leftFin = nullptr;
  G4VPhysicalVolume* rightFin = nullptr;
  G4VPhysicalVolume* leftContacts = nullptr;
  G4VPhysicalVolume* rightContacts = nullptr;
};

// Layout selection

// Both layouts share every polygon helper above and every surface property,
// lattice, and border-surface definition below.  They differ only in channel
// count, QET count, die size, and volume naming.
//
//   single : one QET centred on the origin on a small die.  Volume names are
//            left bare ("TungstenTES", "AluminumLeftFin", ...) so the P(x,y)
//            kernel-fitting scripts that test end_vol == "TungstenTES" work
//            unchanged.  Fin-local coordinates equal global coordinates, so
//            GX/GY map straight onto x/y with no channel or QET transform.
//
//   full   : two 25-QET channels at x = +/- 2 mm on the 10 x 10 x 1 mm die.
//            Names carry channel and QET suffixes.
//
// Selected with the TESSERACT_GEOMETRY environment variable ("single" or
// "full"); the default is the full array.  Using the environment rather than a
// UI command keeps main() and the messenger untouched; if a /TESSERACT/det/
// command is wanted later, it only has to set the index this function returns.

struct QETArrayLayout {
  const char* name;
  G4int channelCount;
  G4int qetCount;          // QETs per channel
  G4double channelOffsetX; // ignored when channelCount == 1
  G4double substrateDimX;
  G4double substrateDimY;
  G4double substrateDimZ;
  G4bool decorateNames;
};

const QETArrayLayout kSingleQETLayout = {
    "single",
    1, 1, 0.0,
    1500.0 * um, 1500.0 * um, 1000.0 * um,
    false};

const QETArrayLayout kFullArrayLayout = {
    "full",
    numberOfChannels, qetsPerChannel, channelOffsetX,
    waferDimX, waferDimY, waferDimZ,
    true};

const QETArrayLayout& SelectedLayout() {
  const char* requested = std::getenv("TESSERACT_GEOMETRY");
  if (requested == nullptr) return kFullArrayLayout;

  std::string value(requested);
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) {
                   return static_cast<char>(std::tolower(c));
                 });

  if (value.empty()) return kFullArrayLayout;
  if (value == "single" || value == "singlequet" || value == "one" ||
      value == "1") {
    return kSingleQETLayout;
  }
  if (value == "full" || value == "array" || value == "two" ||
      value == "2") {
    return kFullArrayLayout;
  }

  G4Exception("TESSERACTDetectorConstruction::SelectedLayout",
              "TESGeom002", JustWarning,
              ("Unrecognised TESSERACT_GEOMETRY='" + value +
               "'; expected 'single' or 'full'.  Using the full array.")
                  .c_str());
  return kFullArrayLayout;
}

// Film physics presets
//
// Everything that differs between "real tungsten" and the uniformity
// cross-check lives here.  kTrueTungsten reproduces the original hard-coded
// values exactly and is the default.  Select the cross-check with
// TESSERACT_QP_MODE=uniformity; leaving the variable unset (or setting it to
// "true" / "tungsten") gives real tungsten.

// Single source of truth for the Al gap: Al lattice, Kaplan table, and the
// uniformity-mode W lattice all use this value.
const G4double kAluminumGap = 176.0e-6 * eV;

// Single source of truth for the operating (fridge) temperature.  Used by the
// Kaplan film model and by every G4LatticePhysical effective temperature, so
// Part 1 (kaplan) and Part 2 (explicit) runs are directly comparable.
const G4double kFridgeTemperature = 0.050 * kelvin;

struct FilmPhysicsPreset {
  const char* name;
  // Al lattice (fins + contacts)
  G4double alTeff;
  G4double alTrapTime;
  // W lattice (TES)
  G4double wMFP;
  G4double wGap;
  G4double wTeff;
  G4double wDiffusion;
  G4double wTrapTime;
  // Al/W surface, QP channel
  G4double alWQPAbsorption;
  G4double alWQPReflection;
};

// Al/W QP absorption is a per-hit probability.  1.0 = perfect trap (gives
// P_reach in the analysis).  For calibration, override it at run time with
// TESSERACT_ALW_QP_ABS (see SelectedAlWQPAbsorption below); the target is the
// value that reproduces L_abs ~ 100 um (Yen et al., arXiv:1406.7308).
// Once calibrated, put P_cal here in place of the first 1.0.
const FilmPhysicsPreset kTrueTungsten = {
    "trueTungsten",
    kFridgeTemperature, 10.0 * us,                    // Al
    10.0 * nm, 11.4e-6 * eV, kFridgeTemperature,      // W
    1.0 * um * um / ns, 100.0 * us,
    1.0, 1.0};                                        // Al/W QP abs, refl

// W is made indistinguishable from Al, the Al/W boundary is fully
// transparent to QPs, and trapping is slow, so QP deaths should be
// uniform over the whole Al+W film if the geometry has no bias.
const FilmPhysicsPreset kUniformityTest = {
    "uniformity",
    0.1 * kelvin, 20.0 * us,                       // Al
    10.0 * nm, kAluminumGap, kFridgeTemperature,         // W = Al
    6.0 * um * um / ns, 20.0 * us,
    0.0, 0.0};                                     // QPs transmit freely

const FilmPhysicsPreset& SelectedFilmPreset() {
  const char* env = std::getenv("TESSERACT_QP_MODE");
  if (env == nullptr) return kTrueTungsten;

  std::string value(env);
  value.erase(std::remove_if(value.begin(), value.end(),
                             [](unsigned char c) { return std::isspace(c); }),
              value.end());
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) {
                   return static_cast<char>(std::tolower(c));
                 });

  if (value.empty()) return kTrueTungsten;
  if (value == "uniformity") return kUniformityTest;
  if (value == "true" || value == "tungsten" || value == "truetungsten") {
    return kTrueTungsten;
  }

  G4Exception("TESSERACTDetectorConstruction::SelectedFilmPreset",
              "TESGeom003", JustWarning,
              ("Unrecognised TESSERACT_QP_MODE='" + value +
               "'; expected 'uniformity' or 'tungsten'.  Using trueTungsten.")
                  .c_str());
  return kTrueTungsten;
}

// Calibration override for the per-hit Al/W QP absorption probability.
//
// TESSERACT_ALW_QP_ABS=<p> replaces the preset value without recompiling, so a
// sweep over p can be fit to the measured absorption length L_abs ~ 100 um
// (Yen et al. 2014).  Only applied in trueTungsten mode: the uniformity test
// needs a fully transparent Al/W boundary and must never be overridden.
// Invalid or out-of-range values fall back to the preset with a warning.
G4double SelectedAlWQPAbsorption(const FilmPhysicsPreset& film) {
  if (&film != &kTrueTungsten) return film.alWQPAbsorption;

  const char* env = std::getenv("TESSERACT_ALW_QP_ABS");
  if (env == nullptr || *env == '\0') return film.alWQPAbsorption;

  char* end = nullptr;
  const G4double value = std::strtod(env, &end);
  if (end == env || value < 0.0 || value > 1.0) {
    G4Exception("TESSERACTDetectorConstruction::SelectedAlWQPAbsorption",
                "TESGeom004", JustWarning,
                ("Invalid TESSERACT_ALW_QP_ABS='" + std::string(env) +
                 "'; expected a number in [0, 1].  Using preset value.")
                    .c_str());
    return film.alWQPAbsorption;
  }
  return value;
}

// Scan override for a probability in [0, 1].  Unlike TESSERACT_ALW_QP_ABS this
// aborts on bad input: in a parameter scan a silent fallback would mislabel data.
G4double EnvProbability(const char* name, G4double fallback) {
  const char* env = std::getenv(name);
  if (env == nullptr || *env == '\0') return fallback;
  char* end = nullptr;
  const G4double value = std::strtod(env, &end);
  if (end == env || *end != '\0' || value < 0.0 || value > 1.0) {
    G4Exception("TESSERACTDetectorConstruction::EnvProbability", "TESGeomEnv",
                FatalException,
                (std::string("Invalid ") + name + "='" + env +
                 "'; expected a number in [0, 1].").c_str());
  }
  return value;
}

// Wire-bond pads: superconducting Al on the top Si face that connect the chip
// to the holder through wire bonds.  They are not read out, so phonon energy
// absorbed here is lost to the QETs.  Named "BondPad_*" (no "Aluminum") so the
// stepping action never mistakes a pad absorption for a fin absorption.
//
// (x0, y0) is the LOWER-LEFT corner: this centres pad 1 on x = 0 and puts all
// three pads 540 um from the nearest die edge.  If the coordinates are pad
// centres instead, set kBondPadCoordsAreCenters = true.
struct BondPad {
  const char* name;
  G4double x0, y0, width, height;
};
const std::array<BondPad, 3> kBondPads = {{
    {"BondPad_1",  -120.0 * um,  4340.0 * um, 240.0 * um, 120.0 * um},
    {"BondPad_2", -4460.0 * um, -4620.0 * um, 120.0 * um, 240.0 * um},
    {"BondPad_3",  4340.0 * um, -4520.0 * um, 120.0 * um, 240.0 * um}}};
constexpr G4bool kBondPadCoordsAreCenters = false;
const G4double kBondPadThickness = 1.0 * um;   // placeholder; real pads ~0.3-1 um

// TESSERACT_BOND_PADS=0/off/false/no removes the pads (for loss comparisons).
G4bool BondPadsEnabled() {
  const char* env = std::getenv("TESSERACT_BOND_PADS");
  if (env == nullptr) return true;
  std::string value(env);
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) {
                   return static_cast<char>(std::tolower(c));
                 });
  return !(value == "0" || value == "off" || value == "false" || value == "no");
}

// KAPLAN: Film model selection lives in TESSERACTFilmModel.hh
// (TESSERACT::SelectedFilmModel()).  The local copy that used to be here was
// removed so the geometry and the stepping action can never disagree about
// which model is active (the two parsers treated whitespace differently).
//
//   explicit : phonons transmit into the Al volumes and the film physics is
//              tracked step by step (Part 2, QP transport kernel).
//   kaplan   : phonons are absorbed at the Si/Al surface and G4CMPKaplanQP runs
//              the pair-breaking / QP-relaxation cascade in a single call.  No
//              BogoliubovQP tracks are created (Part 1).
//
// Selected with the TESSERACT_FILM_MODEL environment variable; default is
// explicit so existing Part 2 runs are unchanged.

}  // namespace

TESSERACTDetectorConstruction::TESSERACTDetectorConstruction()
    : fVacuum(nullptr),
      fSilicon(nullptr),
      fAluminum(nullptr),
      fTungsten(nullptr),
      fWorldPhys(nullptr),
      fSiVacInterface(nullptr),
      fSiAlInterface(nullptr),
      fSiWInterface(nullptr),
      fAlWInterface(nullptr),
      fAlAlInterface(nullptr),
      fAlVacInterface(nullptr),
      fSiVacSideInterface(nullptr),
      fWVacInterface(nullptr),
      fSiPadInterface(nullptr),
      fConstructed(false) {}

TESSERACTDetectorConstruction::~TESSERACTDetectorConstruction() {
  delete fSiVacInterface;
  delete fSiAlInterface;
  delete fSiWInterface;
  delete fAlWInterface;
  delete fAlAlInterface;
  delete fAlVacInterface;
  delete fSiVacSideInterface;
  delete fWVacInterface;
  delete fSiPadInterface;
}

G4VPhysicalVolume* TESSERACTDetectorConstruction::Construct() {
  if (fConstructed) {
    if (!G4RunManager::IfGeometryHasBeenDestroyed()) {
      G4GeometryManager::GetInstance()->OpenGeometry();
      G4PhysicalVolumeStore::GetInstance()->Clean();
      G4LogicalVolumeStore::GetInstance()->Clean();
      G4SolidStore::GetInstance()->Clean();
    }
    // Clear the G4CMP lattice and boundary-property associations before
    // rebuilding the geometry.
    G4LatticeManager::GetLatticeManager()->Reset();
    G4CMPLogicalBorderSurface::CleanSurfaceTable();
  }

  DefineMaterials();
  SetupGeometry();
  fConstructed = true;
  return fWorldPhys;
}

void TESSERACTDetectorConstruction::DefineMaterials() {
  auto* nist = G4NistManager::Instance();
  fVacuum = nist->FindOrBuildMaterial("G4_Galactic");
  fSilicon = nist->FindOrBuildMaterial("G4_Si");
  fAluminum = nist->FindOrBuildMaterial("G4_Al");
  fTungsten = nist->FindOrBuildMaterial("G4_W");
}

void TESSERACTDetectorConstruction::SetupGeometry() {
  // Either the full two-channel array on a 10 x 10 x 1 mm die or a single
  // centred QET on a small die.  See SelectedLayout() above.
  const QETArrayLayout& layout = SelectedLayout();

  // Real tungsten (default) or the uniformity cross-check.  See
  // SelectedFilmPreset() above.
  const FilmPhysicsPreset& film = SelectedFilmPreset();

  // Per-hit Al/W QP absorption: preset value, or the calibration override.
  // Read once here so the surface property and the log line always agree.
  const G4double alWQPAbsorption = SelectedAlWQPAbsorption(film);

  const G4int channelCount = layout.channelCount;
  const G4int qetCount = layout.qetCount;
  const G4double substrateDimX = layout.substrateDimX;
  const G4double substrateDimY = layout.substrateDimY;
  const G4double substrateDimZ = layout.substrateDimZ;

  const G4double tungstenThickness = 40.0 * nm;
  const G4double aluminumThickness = 600.0 * nm;

  // Shared by the Kaplan film model and the Al G4LatticePhysical so the two
  // film descriptions can never disagree on the gap.
  const G4double aluminumGap = kAluminumGap;

  // KAPLAN: use the shared selector from TESSERACTFilmModel.hh.
  const TESSERACT::FilmModel filmModel = TESSERACT::SelectedFilmModel();
  const G4bool useKaplan = (filmModel == TESSERACT::FilmModel::Kaplan);

  // Tungsten TES dimensions.
  const G4double tesRectangleLength = 29.95 * um;
  const G4double tesRectangleWidth = 2.50 * um;
  const G4double tesSemicircleRadius = 14.4 * um;

  // Aluminum-fin dimensions.
  const G4double aluminumFinRadius = 150.0 * um;
  const G4double aluminumFinGap = 6.0 * um;
  // Rectangular cutout in the center of the Al pattern.
  const G4double aluminumCutoutX = 26.0 * um;
  const G4double aluminumCutoutY = 13.0 * um;

  // Diameter minus 10 um: adjacent fins overlap by exactly 10 um in y.
  // Unused when qetCount == 1.
  const G4double qetPitchY =
      2.0 * aluminumFinRadius - adjacentQETOverlapY;

  std::vector<G4double> channelX;
  std::vector<G4String> channelNames;
  if (channelCount == 1) {
    channelX = {0.0};
    channelNames = {"SingleQET"};
  } else {
    channelX = {-layout.channelOffsetX, layout.channelOffsetX};
    channelNames = {"LeftChannel", "RightChannel"};
  }

  // Volume-name suffixes.  Bare in single mode so the legacy analysis that
  // matches exact volume names keeps working.  Note that in single mode
  // ChannelFromVolumeName() in the parameters header returns invalidChannel by
  // design: there is only one channel and the analysis should not be splitting.
  auto channelSuffix = [&](G4int channelIndex) -> G4String {
    return layout.decorateNames
               ? G4String("_") + channelNames[channelIndex]
               : G4String("");
  };
  auto qetSuffix = [&](G4int channelIndex, G4int qetIndex) -> G4String {
    return layout.decorateNames
               ? G4String("_") + channelNames[channelIndex] + "_qet" +
                     std::to_string(qetIndex)
               : G4String("");
  };
  // Border-surface names must stay unique whatever the volume naming is.
  auto borderTag = [](G4int channelIndex) -> G4String {
    return G4String("c") + std::to_string(channelIndex);
  };

  // Footprint check.  Catches a bad layout edit before Geant4 reports it as a
  // pile of protrusion warnings from the fin banks.
  const G4double arrayHalfExtentY =
      0.5 * (qetCount - 1) * qetPitchY + aluminumFinRadius;
  const G4double arrayHalfExtentX =
      (channelCount == 1 ? 0.0 : layout.channelOffsetX) +
      aluminumFinRadius + 0.5 * aluminumFinGap;
  if (arrayHalfExtentY > 0.5 * substrateDimY ||
      arrayHalfExtentX > 0.5 * substrateDimX) {
    G4Exception("TESSERACTDetectorConstruction::SetupGeometry",
                "TESGeom001", FatalException,
                "QET array does not fit on the substrate.");
  }

  // World.
  auto* worldSolid = new G4Box(
      "World_solid", worldHalfLength, worldHalfLength, worldHalfLength);
  auto* worldLogical =
      new G4LogicalVolume(worldSolid, fVacuum, "World_log");
  fWorldPhys = new G4PVPlacement(
      nullptr, G4ThreeVector(), worldLogical, "World", nullptr, false, 0,
      checkOverlaps);
  worldLogical->SetVisAttributes(G4VisAttributes::GetInvisible());

  // Silicon-vacuum and detector-film boundary properties.
  if (!fConstructed) {
    // G4CMPSurfaceProperty arguments:
    // name,
    // charge absorption, charge reflection, electron min k, hole min k,
    // phonon absorption, phonon reflection, phonon specular fraction,
    // phonon min k,
    // QP absorption, QP reflection.
    //
    // Evaluation order is important: G4CMP tests absorption first, then
    // reflection, and finally falls through to transmission.  reflProb is
    // therefore conditional on the track failing the absorption draw:
    //   P(absorb)  = absProb
    //   P(reflect) = (1 - absProb) * reflProb
    //   P(transmit)= (1 - absProb) * (1 - reflProb)
    //
    // Transmission requires a registered G4CMP lattice on both sides of the boundary.
    // Boundaries facing vacuum use reflProb = 1 as a hard backstop because vacuum provides no destination lattice.

    const G4double siVacAbsorption = 0.0;
    const G4double siVacReflection = 1.0;
    const G4double siVacSpecular = EnvProbability("TESSERACT_SPEC_FACES", 1.0);

    // Diced side walls (x = +/-5 mm, y = +/-5 mm faces).  Default specular
    // (1.0) matches all pre-scan runs; set TESSERACT_SPEC_SIDES to change.
    const G4double siVacSideAbsorption = 0.0;
    const G4double siVacSideReflection = 1.0; // keep 1.0 (vacuum has no lattice)
    // Defaults to the face value, so a single-specular scan sets one variable.
    const G4double siVacSideSpecular =
        EnvProbability("TESSERACT_SPEC_SIDES", siVacSpecular);

    // Si / Al: transmission into the film is the physics of interest
    // Reflected phonons remain in the substrate and may encounter another fin on a later bounce.
    const G4double siAlTransmission = EnvProbability("TESSERACT_SIAL_TRANS", 0.5); 
    const G4double siAlReflection = 1.0 - siAlTransmission;
    const G4double siAlSpecular = 1.0;

    // Si / W: direct phonon channel into the TES
    // A substrate phonon landing on exposed W deposits energy directly in the sensor and bypasses the Al film and quasiparticle cascade.
    const G4double siWAbsorption = EnvProbability("TESSERACT_SIW_ABS", 0.50);
    const G4double siWReflection = 1.0;
    const G4double siWSpecular = 1.0;

    // Al / W: quasiparticle collection
    // trueTungsten: per-hit absorption alWQPAbsorption (set at the top of
    //   SetupGeometry; 1.0 = perfect trap, or a calibrated value).  reflProb
    //   = 1 so a QP that is not absorbed reflects back into the Al and tries
    //   again on a later hit.
    // uniformity: the surface is fully transparent to QPs (abs = refl = 0) and
    //   W carries Al properties, so the boundary should be invisible.
    const G4double alWPhononAbsorption = 0.05;
    const G4double alWPhononReflection = 1.0;
    const G4double alWSpecular = 1.0;
    const G4double alWQPReflection = film.alWQPReflection;

    // Al / vacuum.
    const G4double alVacReflection = 1.0;
    const G4double alVacSpecular = 1.0;

    G4cout << "[TESSERACT] surfaces: SiAl T = " << siAlTransmission
           << ", SiW abs = " << siWAbsorption
           << ", spec faces = " << siVacSpecular
           << ", spec sides = " << siVacSideSpecular << G4endl;

    fSiVacInterface = new G4CMPSurfaceProperty(
        "SiVacSurf", 0.0, 1.0, 0.0, 0.0,
        siVacAbsorption, siVacReflection, siVacSpecular, 0.0, 0.0, 1.0);
    fSiVacSideInterface = new G4CMPSurfaceProperty(
        "SiVacSideSurf", 0.0, 1.0, 0.0, 0.0,
        siVacSideAbsorption, siVacSideReflection, siVacSideSpecular,
        0.0, 0.0, 1.0);

    // Kaplan film model, shared by the fins and the bond pads so both use
    // identical film physics and differ only in thickness.
    //
    // absProb on the surface = siAlTransmission; reflProb = 1.0 so nothing
    // transmits into the Al.  The electrode kills the absorbed phonon, reports
    // the post-relaxation QP energy as a deposit on that step, and relaunches
    // phonons that escape the film back into the Si as new tracks.
    auto attachKaplan = [&](G4CMPSurfaceProperty* surface,
                            G4double filmThickness,
                            G4double transmission) {
      G4MaterialPropertiesTable* table =
          surface->GetPhononMaterialPropertiesTablePointer();
      // Geant4 11+ refuses non-standard keys unless createNewKey = true.
      auto setKaplan = [table](const G4String& key, G4double value) {
#if G4VERSION_NUMBER >= 1100
        table->AddConstProperty(key, value, true);
#else
        table->AddConstProperty(key, value);
#endif
      };
      // Must be 1.0: transmission is already applied through absProb, and
      // older G4CMP versions multiply by this key as well.
      // G4CMPBoundaryUtils tests the electrode BEFORE the surface absProb, and
      // G4CMPPhononElectrode::IsNearElectrode() draws against filmAbsorption.
      // Si->Al transmission is therefore set HERE.  The surface absProb must be
      // 0 so phonons failing this draw reflect into the Si instead of being
      // killed by plain absorption without the Kaplan cascade.
      setKaplan("filmAbsorption",      transmission);
      setKaplan("temperature",         kFridgeTemperature);
      setKaplan("filmThickness",       filmThickness);
      setKaplan("gapEnergy",           aluminumGap);
      setKaplan("lowQPLimit",          3.0);
      setKaplan("highQPLimit",         10.0);
      setKaplan("phononLifetime",      242.0 * ps);
      setKaplan("phononLifetimeSlope", 0.29);
      setKaplan("vSound",              3.26 * km / s);
      // Collection losses belong to the Part 2 P(x,y) kernel.
      setKaplan("absorberEff",         1.0);
      setKaplan("absorberEffSlope",    0.0);
      // No subgap heat credit; absorberGap set only to complete the table.
      setKaplan("subgapAbsorption",    0.0);
      setKaplan("absorberGap",         11.4e-6 * eV);
      // Attach after the table is populated; the surface owns the electrode.
      surface->SetPhononElectrode(new G4CMPPhononElectrode);
    };

    if (useKaplan) {
      // Part 1: Kaplan film model on the QET fins.  Transmission lives in
      // filmAbsorption (see attachKaplan); absProb must stay 0.
      fSiAlInterface = new G4CMPSurfaceProperty(
          "SiAlSurf", 0.0, 1.0, 0.0, 0.0,
          0.0, 1.0, siAlSpecular, 0.0, 0.0, 1.0);
      attachKaplan(fSiAlInterface, aluminumThickness, siAlTransmission);
    } else {
      // Part 2: explicit transport into the Al volumes (unchanged).
      fSiAlInterface = new G4CMPSurfaceProperty(
          "SiAlSurf", 0.0, 1.0, 0.0, 0.0,
          0.0, siAlReflection, siAlSpecular, 0.0, 0.0, 1.0);
    }

    // Si / bond pad: phonon sink in both film models.  Same Si->Al
    // transmission as the fins; phonons that are not absorbed reflect, so
    // nothing is ever transported inside the pads.
    //   kaplan  : pad breaks pairs, sub-gap phonons can escape back into Si;
    //             only the energy that stays in the pad is lost.
    //   explicit: plain absorption, the full phonon energy is lost.
    fSiPadInterface = new G4CMPSurfaceProperty(
        "SiPadSurf", 0.0, 1.0, 0.0, 0.0,
        useKaplan ? 0.0 : siAlTransmission, 1.0, siAlSpecular, 0.0, 0.0, 1.0);
    if (useKaplan)
      attachKaplan(fSiPadInterface, kBondPadThickness, siAlTransmission);

    fSiWInterface = new G4CMPSurfaceProperty(
        "SiWSurf", 0.0, 1.0, 0.0, 0.0,
        siWAbsorption, siWReflection, siWSpecular, 0.0, 0.0, 1.0);
    fAlWInterface = new G4CMPSurfaceProperty(
        "AlWSurf", 0.0, 1.0, 0.0, 0.0,
        alWPhononAbsorption, alWPhononReflection, alWSpecular, 0.0,
        alWQPAbsorption, alWQPReflection);
    // The base fin bank and raised-contact bank are separate Al volumes.
    // Phonons and quasiparticles transmit across that internal Al/Al boundary.
    fAlAlInterface = new G4CMPSurfaceProperty(
        "AlAlSurf", 0.0, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.0, 0.0, 0.0);
    fAlVacInterface = new G4CMPSurfaceProperty(
        "AlVacSurf", 0.0, 1.0, 0.0, 0.0,
        0.0, alVacReflection, alVacSpecular, 0.0, 0.0, 1.0);
    // W / vacuum: the exposed top face and sidewalls of the TES bar.  Only
    // reachable once QPs can enter W (uniformity mode); in trueTungsten mode
    // QPs are absorbed at Al/W and phonons reflect at Si/W, so nothing gets
    // inside W to hit this face and results are unchanged.
    fWVacInterface = new G4CMPSurfaceProperty(
        "WVacSurf", 0.0, 1.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,     // phonons: reflect, diffuse
        0.0, 1.0);              // QPs: reflect
  }

  // Silicon substrate.
  auto* substrateSolid = new G4Box(
      "SiliconSubstrate_solid",
      0.5 * substrateDimX,
      0.5 * substrateDimY,
      0.5 * substrateDimZ);
  auto* substrateLogical = new G4LogicalVolume(
      substrateSolid, fSilicon, "SiliconSubstrate_log");
  auto* substratePhys = new G4PVPlacement(
      nullptr, G4ThreeVector(), substrateLogical, "SiliconSubstrate",
      worldLogical, false, 0, checkOverlaps);

  auto* substrateVis = new G4VisAttributes(G4Colour(0.45, 0.55, 0.70));
  substrateVis->SetVisibility(true);
  substrateVis->SetForceSolid(true);
  substrateLogical->SetVisAttributes(substrateVis);

  // Side-wall vacuum slabs: give the four diced faces their own border
  // surface.  Top/bottom still border the world and use fSiVacInterface.
  // reflProb = 1 on these faces, so phonons never enter the slabs.
  const G4double sideSlabT = 1.0 * um;
  struct SideSlab { const char* name; G4double hx, hy, px, py; };
  const std::array<SideSlab, 4> sideSlabs = {{
      {"SiliconSideVac_px", 0.5 * sideSlabT, 0.5 * substrateDimY,
        0.5 * substrateDimX + 0.5 * sideSlabT, 0.0},
      {"SiliconSideVac_mx", 0.5 * sideSlabT, 0.5 * substrateDimY,
       -0.5 * substrateDimX - 0.5 * sideSlabT, 0.0},
      {"SiliconSideVac_py", 0.5 * substrateDimX, 0.5 * sideSlabT,
        0.0,  0.5 * substrateDimY + 0.5 * sideSlabT},
      {"SiliconSideVac_my", 0.5 * substrateDimX, 0.5 * sideSlabT,
        0.0, -0.5 * substrateDimY - 0.5 * sideSlabT}}};
  std::vector<G4VPhysicalVolume*> sideSlabPhys;
  for (const auto& s : sideSlabs) {
    auto* solid = new G4Box(G4String(s.name) + "_solid",
                            s.hx, s.hy, 0.5 * substrateDimZ);
    auto* logical = new G4LogicalVolume(solid, fVacuum,
                                        G4String(s.name) + "_log");
    logical->SetVisAttributes(G4VisAttributes::GetInvisible());
    sideSlabPhys.push_back(new G4PVPlacement(
        nullptr, G4ThreeVector(s.px, s.py, 0.0), logical, s.name,
        worldLogical, false, 0, checkOverlaps));
  }

  // Silicon lattice.
  auto* latticeManager = G4LatticeManager::GetLatticeManager();
  G4LatticeLogical* siliconLattice =
      latticeManager->LoadLattice(fSilicon, "Si");
  auto* physicalSiliconLattice = new G4LatticePhysical(siliconLattice);
  physicalSiliconLattice->SetMillerOrientation(
      siliconMillerH, siliconMillerK, siliconMillerL);
  latticeManager->RegisterLattice(substratePhys, physicalSiliconLattice);

  G4LatticeLogical* aluminumLattice =
      latticeManager->LoadLattice(fAluminum, "Al");

  // Layer z positions.
  const G4double siliconTopZ = 0.5 * substrateDimZ;
  const G4double tungstenCenterZ = siliconTopZ + 0.5 * tungstenThickness;
  const G4double aluminumBaseCenterZ =
      siliconTopZ + 0.5 * aluminumThickness;
  const G4double aluminumContactCenterZ =
      siliconTopZ + tungstenThickness + 0.5 * aluminumThickness;

  // Tungsten TES.
  const auto tungstenTESVertices = MakeTungstenTES(
      tesRectangleLength, tesRectangleWidth, tesSemicircleRadius);
  auto* tesSolid = new G4ExtrudedSolid(
      "TungstenTES_solid", tungstenTESVertices, 0.5 * tungstenThickness,
      G4TwoVector(), 1.0, G4TwoVector(), 1.0);
  auto* tesLogical =
      new G4LogicalVolume(tesSolid, fTungsten, "TungstenTES_log");
  auto* tungstenVis = new G4VisAttributes(G4Colour(0.80, 0.15, 0.15));
  tungstenVis->SetVisibility(true);
  tungstenVis->SetForceSolid(true);
  tesLogical->SetVisAttributes(tungstenVis);

  std::vector<std::vector<G4VPhysicalVolume*>> tesVolumes(channelCount);
  const G4int centerQETIndex = (qetCount - 1) / 2;
  for (G4int channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
    tesVolumes[channelIndex].reserve(qetCount);
    for (G4int qetIndex = 0; qetIndex < qetCount; ++qetIndex) {
      // Copy numbers run from the uppermost QET down to the lowermost QET.
      // Full-array analysis mapping:
      //   0-24  -> LeftChannel  (x = -2 mm)
      //   25-49 -> RightChannel (x = +2 mm)
      // Single mode uses copy number 0 only.
      const G4double qetY = (centerQETIndex - qetIndex) * qetPitchY;
      const G4int copyNumber = channelIndex * qetCount + qetIndex;
      tesVolumes[channelIndex].push_back(new G4PVPlacement(
          nullptr,
          G4ThreeVector(channelX[channelIndex], qetY, tungstenCenterZ),
          tesLogical,
          G4String("TungstenTES") + qetSuffix(channelIndex, qetIndex),
          worldLogical,
          false,
          copyNumber,
          checkOverlaps));
    }
  }

  // Aluminum fins and raised contacts.
  // Left Al semicircle.
  const auto aluminumLeftFinVertices = MakeLeftAlFin(
      aluminumFinRadius, aluminumFinGap, aluminumCutoutX, aluminumCutoutY,
      tesRectangleLength, tesRectangleWidth, tesSemicircleRadius);
  // Right Al semicircle.
  const auto aluminumRightFinVertices = MakeRightAlFin(
      aluminumFinRadius, aluminumFinGap, aluminumCutoutX, aluminumCutoutY,
      tesRectangleLength, tesRectangleWidth, tesSemicircleRadius);
  const auto aluminumLeftContactVertices = MakeLeftAlContact(
      aluminumCutoutX, tesRectangleLength, tesRectangleWidth,
      tesSemicircleRadius);
  const auto aluminumRightContactVertices = MakeRightAlContact(
      aluminumCutoutX, tesRectangleLength, tesRectangleWidth,
      tesSemicircleRadius);

  // In the full array the 25 overlapping semicircles on each side are
  // represented by one continuous extruded polygon.  This preserves the exact
  // partitioned union outline while reducing 100 fin placements to four
  // channel-level banks.  In single mode the same call returns the plain
  // unclipped fin.
  const auto aluminumLeftFinBankVertices = MakeFinBankPolygon(
      aluminumLeftFinVertices, qetCount, qetPitchY, aluminumFinRadius);
  const auto aluminumRightFinBankVertices = MakeFinBankPolygon(
      aluminumRightFinVertices, qetCount, qetPitchY, aluminumFinRadius);
  auto* aluminumLeftFinBankSolid = new G4ExtrudedSolid(
      "AluminumLeftFinBank_solid", aluminumLeftFinBankVertices,
      0.5 * aluminumThickness, G4TwoVector(), 1.0, G4TwoVector(), 1.0);
  auto* aluminumRightFinBankSolid = new G4ExtrudedSolid(
      "AluminumRightFinBank_solid", aluminumRightFinBankVertices,
      0.5 * aluminumThickness, G4TwoVector(), 1.0, G4TwoVector(), 1.0);
  auto* aluminumLeftFinBankLogical = new G4LogicalVolume(
      aluminumLeftFinBankSolid, fAluminum, "AluminumLeftFinBank_log");
  auto* aluminumRightFinBankLogical = new G4LogicalVolume(
      aluminumRightFinBankSolid, fAluminum, "AluminumRightFinBank_log");

  // The raised Al contacts are disjoint in y, so each side uses one flat,
  // voxelized G4MultiUnion of simple extrusions.  Unlike the former fin
  // Boolean tree, these nodes do not overlap or contain nested Boolean solids.
  // A one-node G4MultiUnion would be legal but a bare extrusion navigates
  // faster, so single mode skips the union wrapper entirely.
  auto* aluminumLeftContactUnitSolid = new G4ExtrudedSolid(
      "AluminumLeftContactUnit_solid", aluminumLeftContactVertices,
      0.5 * aluminumThickness, G4TwoVector(), 1.0, G4TwoVector(), 1.0);
  auto* aluminumRightContactUnitSolid = new G4ExtrudedSolid(
      "AluminumRightContactUnit_solid", aluminumRightContactVertices,
      0.5 * aluminumThickness, G4TwoVector(), 1.0, G4TwoVector(), 1.0);

  G4VSolid* aluminumLeftContactBankSolid = nullptr;
  G4VSolid* aluminumRightContactBankSolid = nullptr;
  if (qetCount == 1) {
    aluminumLeftContactBankSolid = aluminumLeftContactUnitSolid;
    aluminumRightContactBankSolid = aluminumRightContactUnitSolid;
  } else {
    aluminumLeftContactBankSolid = MakeContactBankSolid(
        "AluminumLeftContactBank_solid", aluminumLeftContactUnitSolid,
        qetCount, qetPitchY);
    aluminumRightContactBankSolid = MakeContactBankSolid(
        "AluminumRightContactBank_solid", aluminumRightContactUnitSolid,
        qetCount, qetPitchY);
  }

  auto* aluminumLeftContactBankLogical = new G4LogicalVolume(
      aluminumLeftContactBankSolid, fAluminum,
      "AluminumLeftContactBank_log");
  auto* aluminumRightContactBankLogical = new G4LogicalVolume(
      aluminumRightContactBankSolid, fAluminum,
      "AluminumRightContactBank_log");

  auto* aluminumVis = new G4VisAttributes(G4Colour(0.25, 0.65, 0.95));
  aluminumVis->SetVisibility(true);
  aluminumVis->SetForceSolid(true);
  aluminumLeftFinBankLogical->SetVisAttributes(aluminumVis);
  aluminumRightFinBankLogical->SetVisAttributes(aluminumVis);
  aluminumLeftContactBankLogical->SetVisAttributes(aluminumVis);
  aluminumRightContactBankLogical->SetVisAttributes(aluminumVis);

  std::vector<AluminumChannelVolumes> aluminumVolumes(channelCount);
  for (G4int channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
    const G4String suffix = channelSuffix(channelIndex);
    const G4ThreeVector basePosition(
        channelX[channelIndex], 0.0, aluminumBaseCenterZ);
    const G4ThreeVector contactPosition(
        channelX[channelIndex], 0.0, aluminumContactCenterZ);
    auto& volumes = aluminumVolumes[channelIndex];

    volumes.leftFin = new G4PVPlacement(
        nullptr, basePosition, aluminumLeftFinBankLogical,
        G4String("AluminumLeftFin") + suffix, worldLogical, false,
        4 * channelIndex, checkOverlaps);
    volumes.rightFin = new G4PVPlacement(
        nullptr, basePosition, aluminumRightFinBankLogical,
        G4String("AluminumRightFin") + suffix, worldLogical, false,
        4 * channelIndex + 1, checkOverlaps);
    volumes.leftContacts = new G4PVPlacement(
        nullptr, contactPosition, aluminumLeftContactBankLogical,
        G4String("AluminumLeftContacts") + suffix, worldLogical, false,
        4 * channelIndex + 2, checkOverlaps);
    volumes.rightContacts = new G4PVPlacement(
        nullptr, contactPosition, aluminumRightContactBankLogical,
        G4String("AluminumRightContacts") + suffix, worldLogical, false,
        4 * channelIndex + 3, checkOverlaps);
  }

  const G4double aluminumPolycrystalMFP = 10.0 * nm;
  const G4double aluminumEffectiveTemperature = film.alTeff;
  const G4double aluminumDiffusionConstant = 6.0 * um * um / ns;
  const G4double aluminumQPTrapTime = film.alTrapTime;

  for (const auto& channelAluminum : aluminumVolumes) {
    const std::array<G4VPhysicalVolume*, 4> channelVolumes = {
        channelAluminum.leftFin,
        channelAluminum.rightFin,
        channelAluminum.leftContacts,
        channelAluminum.rightContacts};
    for (auto* aluminumPhys : channelVolumes) {
      auto* physicalAluminumLattice = new G4LatticePhysical(
          aluminumLattice,
          aluminumPolycrystalMFP,
          aluminumGap,
          aluminumEffectiveTemperature,
          aluminumDiffusionConstant,
          aluminumQPTrapTime);
      physicalAluminumLattice->SetMillerOrientation(1, 0, 0);
      latticeManager->RegisterLattice(
          aluminumPhys, physicalAluminumLattice);
    }
  }

  // Tungsten needs a registered lattice so it counts as a valid QP volume.
  // G4CMPQPBoundaryProcess::IsValidQPVolume() requires a lattice with
  // non-default Gap0Energy and Tcrit; without it, reflProb is forced to 1.0 at
  // Al/W and no QP can be collected.
  //
  // Elastic properties are borrowed from Al.  In trueTungsten mode the gap is
  // the important quantity: Delta_W ~ 11.4 ueV versus Delta_Al = 176 ueV makes
  // W a deep trap, which is the collection mechanism.  In uniformity mode
  // every W parameter equals the Al value (see kUniformityTest).  Every TES
  // placement needs its own registered physical lattice; G4LatticeManager
  // takes ownership, so a shared object would be double-freed on
  // re-Construct().
  for (const auto& channelTES : tesVolumes) {
    for (auto* tesPhys : channelTES) {
      auto* physicalTungstenLattice = new G4LatticePhysical(
          aluminumLattice,
          film.wMFP,
          film.wGap,
          film.wTeff,
          film.wDiffusion,
          film.wTrapTime);
      physicalTungstenLattice->SetMillerOrientation(1, 0, 0);
      latticeManager->RegisterLattice(tesPhys, physicalTungstenLattice);
    }
  }

  auto addBorder = [](const G4String& name,
                      G4VPhysicalVolume* from,
                      G4VPhysicalVolume* to,
                      G4CMPSurfaceProperty* property) {
    new G4CMPLogicalBorderSurface(name, from, to, property);
  };
  auto addBidirectional = [&addBorder](
                              const G4String& name,
                              G4VPhysicalVolume* first,
                              G4VPhysicalVolume* second,
                              G4CMPSurfaceProperty* property) {
    addBorder("border_" + name + "_forward", first, second, property);
    addBorder("border_" + name + "_reverse", second, first, property);
  };

  const std::array<G4String, 2> sides = {"left", "right"};

  for (G4int channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
    auto& aluminum = aluminumVolumes[channelIndex];
    const std::array<G4VPhysicalVolume*, 2> fins = {
        aluminum.leftFin, aluminum.rightFin};
    const std::array<G4VPhysicalVolume*, 2> contacts = {
        aluminum.leftContacts, aluminum.rightContacts};

    // Channel-level boundaries are defined once for each joined bank.
    for (G4int sideIndex = 0; sideIndex < 2; ++sideIndex) {
      const G4String sideId =
          borderTag(channelIndex) + "_" + sides[sideIndex];
      addBidirectional(
          "silicon_fin_" + sideId,
          substratePhys,
          fins[sideIndex],
          fSiAlInterface);
      addBidirectional(
          "fin_contact_" + sideId,
          fins[sideIndex],
          contacts[sideIndex],
          fAlAlInterface);
      addBidirectional(
          "fin_world_" + sideId,
          fins[sideIndex],
          fWorldPhys,
          fAlVacInterface);
      addBidirectional(
          "contact_world_" + sideId,
          contacts[sideIndex],
          fWorldPhys,
          fAlVacInterface);
    }

    for (G4int qetIndex = 0; qetIndex < qetCount; ++qetIndex) {
      auto* tesPhys = tesVolumes[channelIndex][qetIndex];
      const G4String id =
          borderTag(channelIndex) + "_q" + std::to_string(qetIndex);

      addBidirectional(
          "silicon_tungsten_" + id,
          substratePhys,
          tesPhys,
          fSiWInterface);

      // Exposed W bar faces (top and sidewalls inside the window).
      if (&film == &kUniformityTest) {  // uniformity test only
        addBidirectional(
            "tungsten_world_" + id,
            tesPhys,
            fWorldPhys,
            fWVacInterface);
      }

      for (G4int sideIndex = 0; sideIndex < 2; ++sideIndex) {
        const G4String sideId = id + "_" + sides[sideIndex];

        addBidirectional(
            "tungsten_fin_" + sideId,
            tesPhys,
            fins[sideIndex],
            fAlWInterface);
        addBidirectional(
            "tungsten_contact_" + sideId,
            tesPhys,
            contacts[sideIndex],
            fAlWInterface);
      }
    }
  }

  // Diced side walls.
  for (std::size_t i = 0; i < sideSlabPhys.size(); ++i) {
    const G4String n = "silicon_sidewall_" + std::to_string(i);
    addBorder("border_" + n + "_forward",
              substratePhys, sideSlabPhys[i], fSiVacSideInterface);
    addBorder("border_" + n + "_reverse",
              sideSlabPhys[i], substratePhys, fSiVacSideInterface);
  }

  // Exposed silicon-vacuum surface in both directions.
  addBorder("border_silicon_to_vacuum",
            substratePhys, fWorldPhys, fSiVacInterface);
  addBorder("border_vacuum_to_silicon",
            fWorldPhys, substratePhys, fSiVacInterface);

  // Wire-bond pads on the top Si face (see kBondPads).  Skipped if a pad does
  // not fit on the die, which removes them automatically in 'single' mode.
  G4int bondPadsPlaced = 0;
  if (BondPadsEnabled()) {
    auto* padVis = new G4VisAttributes(G4Colour(0.95, 0.80, 0.20));
    padVis->SetVisibility(true);
    padVis->SetForceSolid(true);

    for (std::size_t i = 0; i < kBondPads.size(); ++i) {
      const BondPad& pad = kBondPads[i];
      const G4double cx = kBondPadCoordsAreCenters
                              ? pad.x0 : pad.x0 + 0.5 * pad.width;
      const G4double cy = kBondPadCoordsAreCenters
                              ? pad.y0 : pad.y0 + 0.5 * pad.height;
      if (std::abs(cx) + 0.5 * pad.width  > 0.5 * substrateDimX ||
          std::abs(cy) + 0.5 * pad.height > 0.5 * substrateDimY) {
        continue;
      }

      auto* solid = new G4Box(G4String(pad.name) + "_solid",
                              0.5 * pad.width, 0.5 * pad.height,
                              0.5 * kBondPadThickness);
      auto* logical = new G4LogicalVolume(solid, fAluminum,
                                          G4String(pad.name) + "_log");
      logical->SetVisAttributes(padVis);
      auto* padPhys = new G4PVPlacement(
          nullptr,
          G4ThreeVector(cx, cy, siliconTopZ + 0.5 * kBondPadThickness),
          logical, pad.name, worldLogical, false,
          100 + static_cast<G4int>(i), checkOverlaps);

      // Superconducting Al lattice (same parameters as the fins).  Phonons
      // never enter the pads, but registering it keeps the volume a valid
      // G4CMP Al film if pad transport is added later.
      auto* padLattice = new G4LatticePhysical(
          aluminumLattice, aluminumPolycrystalMFP, aluminumGap,
          aluminumEffectiveTemperature, aluminumDiffusionConstant,
          aluminumQPTrapTime);
      padLattice->SetMillerOrientation(1, 0, 0);
      latticeManager->RegisterLattice(padPhys, padLattice);

      const G4String id = "bondpad_" + std::to_string(i + 1);
      addBidirectional("silicon_" + id, substratePhys, padPhys,
                       fSiPadInterface);
      addBidirectional(id + "_world", padPhys, fWorldPhys, fAlVacInterface);
      ++bondPadsPlaced;
    }

    if (bondPadsPlaced < static_cast<G4int>(kBondPads.size())) {
      G4cout << "[TESSERACT] " << kBondPads.size() - bondPadsPlaced
             << " bond pad(s) skipped: outside the "
             << substrateDimX / mm << " x " << substrateDimY / mm
             << " mm die" << G4endl;
    }
  }

  G4cout << "[TESSERACT] geometry '" << layout.name << "': "
         << channelCount << " channel(s) x " << qetCount << " QET(s), die "
         << substrateDimX / mm << " x " << substrateDimY / mm << " x "
         << substrateDimZ / mm << " mm, volume names "
         << (layout.decorateNames ? "suffixed" : "bare")
         << ", film model "
         << (useKaplan ? "kaplan (Part 1)" : "explicit (Part 2)")
         << ", film physics " << film.name
         << ", T = " << kFridgeTemperature / kelvin * 1000.0 << " mK"
         << ", AlW QP abs = " << alWQPAbsorption
         << ", bond pads = " << bondPadsPlaced
         << G4endl;
}