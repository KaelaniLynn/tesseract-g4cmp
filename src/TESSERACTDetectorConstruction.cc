#include "TESSERACTDetectorConstruction.hh"
#include "TESSERACTDetectorParameters.hh"

#include "G4Box.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4Colour.hh"
#include "G4GeometryManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4PVPlacement.hh"
#include "G4RunManager.hh"
#include "G4SolidStore.hh"
//#include "G4SubtractionSolid.hh"
#include "G4UnionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4VisAttributes.hh"
#include "G4ExtrudedSolid.hh"
#include "G4TwoVector.hh"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

using namespace TESSERACTDetectorParameters;

namespace {

// note: had small issues with subtracting geometries, so had to do this instead. can be changed!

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
        (-90.0
         + 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

    vertices.emplace_back(
        rightCenterX + semicircleRadius * std::cos(angle),
        semicircleRadius * std::sin(angle));
  }

  vertices.emplace_back(rightCenterX, 0.5 * rectangleWidth);
  vertices.emplace_back(leftCenterX, 0.5 * rectangleWidth);

  for (G4int i = 0; i <= numberOfArcSegments; ++i) {
    const G4double angle =
        (90.0
         + 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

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
        (90.0
         + 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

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
        (-90.0
         - 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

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
        (-90.0
         + 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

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
        (90.0
         - 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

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
        (-90.0
         - 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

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
        (90.0
         - 180.0 * static_cast<G4double>(i)
                       / numberOfArcSegments)
        * deg;

    vertices.emplace_back(
        tesCenterX + tesRadius * std::cos(angle),
        tesRadius * std::sin(angle));
  }

  vertices.emplace_back(tesCenterX, -0.5 * tesRectangleWidth);
  vertices.emplace_back(notchX, -0.5 * tesRectangleWidth);

  std::reverse(vertices.begin(), vertices.end());
  return vertices;
}

}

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
      fConstructed(false) {}

TESSERACTDetectorConstruction::~TESSERACTDetectorConstruction() {
  delete fSiVacInterface;
  delete fSiAlInterface;
  delete fSiWInterface;
  delete fAlWInterface;
  delete fAlAlInterface;
  delete fAlVacInterface;
}

G4VPhysicalVolume* TESSERACTDetectorConstruction::Construct() {
  if (fConstructed) {
    if (!G4RunManager::IfGeometryHasBeenDestroyed()) {
      G4GeometryManager::GetInstance()->OpenGeometry();
      G4PhysicalVolumeStore::GetInstance()->Clean();
      G4LogicalVolumeStore::GetInstance()->Clean();
      G4SolidStore::GetInstance()->Clean();
    }

    // clear the G4CMP lattice and boundary-property associations before rebuilding the geometry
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
  // detector dimensions
  const G4double substrateDimX = 1500.0 * um;
  const G4double substrateDimY = 1500.0 * um;
  const G4double substrateDimZ = 1.0 * mm;

  const G4double tungstenThickness = 40.0 * nm;
  const G4double aluminumThickness = 600.0 * nm;

  // tungsten TES dimensions
  const G4double tesRectangleLength = 29.95 * um;
  const G4double tesRectangleWidth = 2.50 * um;
  const G4double tesSemicircleRadius = 14.4 * um;

  // aluminum-fin dimensions
  const G4double aluminumFinRadius = 150.0 * um;
  const G4double aluminumFinGap = 6.0 * um;

  // rectangular cutout in the center of the Al pattern
  const G4double aluminumCutoutX = 26.0 * um;
  const G4double aluminumCutoutY = 13.0 * um;

  // The lower fin and raised Al contact are combined with G4UnionSolid.
  // Boolean operands must overlap by a finite amount rather than merely
  // sharing an exact polygon edge.  The overlap is applied only to the
  // raised contact, so it does not create an Al-W or Al-Si overlap.
  const G4double aluminumUnionOverlap = 1.0 * nm;

  // World

  auto* worldSolid = new G4Box(
      "World_solid",
      worldHalfLength,
      worldHalfLength,
      worldHalfLength);

  auto* worldLogical = new G4LogicalVolume(
      worldSolid,
      fVacuum,
      "World_log");

  fWorldPhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(),
      worldLogical,
      "World",
      nullptr,
      false,
      0,
      checkOverlaps);

  worldLogical->SetVisAttributes(
      G4VisAttributes::GetInvisible());

  // Silicon-vacuum boundary

    if (!fConstructed) {
    // Surface-model baseline

    // G4CMPSurfaceProperty arguments:
    // name,
    // charge absorption, charge reflection,
    // electron min k, hole min k,
    // phonon absorption, phonon reflection,
    // phonon specular fraction, phonon min k,
    // QP absorption, QP reflection

    // Literature-informed initial Si-Al transmission
    // Scan 0.30, 0.40, and 0.55 later !!!
    const G4double siAlTransmission = 0.40;

    // G4CMP applies reflection after absorption
    // With zero absorption: transmission = 1 - reflection.
    const G4double siAlReflection = 1.0 - siAlTransmission;

    // Exposed silicon surface

    // Provisional lossless, specular baseline:
    //   phonon absorption = 0
    //   phonon reflection = 1
    //   specular fraction = 1
    fSiVacInterface = new G4CMPSurfaceProperty(
        "SiVacSurf",
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0, 1.0, 0.0,
        0.0, 1.0);

    // Silicon-aluminum interface

    // Central literature-informed value:
    //   transmission = 0.40
    //   reflection   = 0.60

    // Reflected phonons are initially modeled as specular & QPs are confined to the aluminum
    fSiAlInterface = new G4CMPSurfaceProperty(
        "SiAlSurf",
        0.0, 1.0, 0.0, 0.0,
        0.0, siAlReflection, 1.0, 0.0,
        0.0, 1.0);

    // Silicon-tungsten interface

    // Provisional ideal absorber
    fSiWInterface = new G4CMPSurfaceProperty(
        "SiWSurf",
        1.0, 0.0, 0.0, 0.0,
        1.0, 0.0, 0.0, 0.0,
        1.0, 0.0);

    // Aluminum-tungsten interface

    // Provisional ideal absorber: QPs reaching W are counted as collected
    fAlWInterface = new G4CMPSurfaceProperty(
        "AlWSurf",
        1.0, 0.0, 0.0, 0.0,
        1.0, 0.0, 0.0, 0.0,
        1.0, 0.0);

    // Exposed aluminum surface

    // Provisional perfectly reflecting boundary.
    // pSpecProb = 0 gives diffuse phonon reflection.
    // QPs remain confined to the aluminum.
    fAlVacInterface = new G4CMPSurfaceProperty(
        "AlVacSurf",
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0);
    }

  // Silicon substrate

  auto* substrateSolid = new G4Box(
      "SiliconSubstrate_solid",
      0.5 * substrateDimX,
      0.5 * substrateDimY,
      0.5 * substrateDimZ);

  auto* substrateLogical = new G4LogicalVolume(
      substrateSolid,
      fSilicon,
      "SiliconSubstrate_log");

  auto* substratePhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(),
      substrateLogical,
      "SiliconSubstrate",
      worldLogical,
      false,
      0,
      checkOverlaps);

  auto* substrateVis = new G4VisAttributes(
      G4Colour(0.45, 0.55, 0.70));

  substrateVis->SetVisibility(true);
  substrateVis->SetForceSolid(true);

  substrateLogical->SetVisAttributes(substrateVis);

  // Silicon lattice

  auto* latticeManager =
      G4LatticeManager::GetLatticeManager();

  G4LatticeLogical* siliconLattice =
      latticeManager->LoadLattice(
          fSilicon,
          "Si");

  auto* physicalSiliconLattice =
      new G4LatticePhysical(siliconLattice);

  physicalSiliconLattice->SetMillerOrientation(
      siliconMillerH,
      siliconMillerK,
      siliconMillerL);

  latticeManager->RegisterLattice(
      substratePhys,
      physicalSiliconLattice);

  G4LatticeLogical* aluminumLattice =
      latticeManager->LoadLattice(
          fAluminum,
          "Al");

  // Layer z positions

  const G4double siliconTopZ =
      0.5 * substrateDimZ;

  const G4double tungstenCenterZ =
      siliconTopZ
      + 0.5 * tungstenThickness;

  const G4double aluminumBaseCenterZ =
      siliconTopZ
      + 0.5 * aluminumThickness;

  const G4double aluminumContactCenterZ =
      siliconTopZ
      + tungstenThickness
      + 0.5 * aluminumThickness;

  // Tungsten TES

  const auto tungstenTESVertices = MakeTungstenTES(
      tesRectangleLength,
      tesRectangleWidth,
      tesSemicircleRadius);

  auto* tesCompleteSolid = new G4ExtrudedSolid(
      "TungstenTES_solid",
      tungstenTESVertices,
      0.5 * tungstenThickness,
      G4TwoVector(),
      1.0,
      G4TwoVector(),
      1.0);

  auto* tesLogical = new G4LogicalVolume(
      tesCompleteSolid,
      fTungsten,
      "TungstenTES_log");

  auto* tungstenVis = new G4VisAttributes(
      G4Colour(0.80, 0.15, 0.15));

  tungstenVis->SetVisibility(true);
  tungstenVis->SetForceSolid(true);

  tesLogical->SetVisAttributes(tungstenVis);

  auto* tesPhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(
          0.0,
          0.0,
          tungstenCenterZ),
      tesLogical,
      "TungstenTES",
      worldLogical,
      false,
      0,
      checkOverlaps);

  (void)tesPhys;

  // Aluminum fins

  // Left Al semicircle
  const auto aluminumLeftFinVertices = MakeLeftAlFin(
      aluminumFinRadius,
      aluminumFinGap,
      aluminumCutoutX,
      aluminumCutoutY,
      tesRectangleLength,
      tesRectangleWidth,
      tesSemicircleRadius);

  // Right Al semicircle
  const auto aluminumRightFinVertices = MakeRightAlFin(
      aluminumFinRadius,
      aluminumFinGap,
      aluminumCutoutX,
      aluminumCutoutY,
      tesRectangleLength,
      tesRectangleWidth,
      tesSemicircleRadius);

  const auto aluminumLeftContactVertices = MakeLeftAlContact(
      aluminumCutoutX,
      tesRectangleLength,
      tesRectangleWidth + 2.0 * aluminumUnionOverlap,
      tesSemicircleRadius + aluminumUnionOverlap);

  const auto aluminumRightContactVertices = MakeRightAlContact(
      aluminumCutoutX,
      tesRectangleLength,
      tesRectangleWidth + 2.0 * aluminumUnionOverlap,
      tesSemicircleRadius + aluminumUnionOverlap);

  auto* aluminumLeftFinSolid = new G4ExtrudedSolid(
      "AluminumLeftFin_solid",
      aluminumLeftFinVertices,
      0.5 * aluminumThickness,
      G4TwoVector(),
      1.0,
      G4TwoVector(),
      1.0);

  auto* aluminumRightFinSolid = new G4ExtrudedSolid(
      "AluminumRightFin_solid",
      aluminumRightFinVertices,
      0.5 * aluminumThickness,
      G4TwoVector(),
      1.0,
      G4TwoVector(),
      1.0);

  auto* aluminumLeftContactSolid = new G4ExtrudedSolid(
      "AluminumLeftContact_solid",
      aluminumLeftContactVertices,
      0.5 * aluminumThickness,
      G4TwoVector(),
      1.0,
      G4TwoVector(),
      1.0);

  auto* aluminumRightContactSolid = new G4ExtrudedSolid(
      "AluminumRightContact_solid",
      aluminumRightContactVertices,
      0.5 * aluminumThickness,
      G4TwoVector(),
      1.0,
      G4TwoVector(),
      1.0);

  // Treat each fin and its contact as one continuous aluminum solid.
  // The contact is displaced upward by the tungsten thickness relative
  // to the base fin.  Its 1 nm lateral extension gives the two Boolean
  // operands a real overlap and removes the ambiguous shared edge that
  // can make G4CMP fail to locate a boundary surface point.
  const G4double aluminumContactOffsetZ =
      aluminumContactCenterZ - aluminumBaseCenterZ;

  auto* aluminumLeftSolid = new G4UnionSolid(
      "AluminumLeft_solid",
      aluminumLeftFinSolid,
      aluminumLeftContactSolid,
      nullptr,
      G4ThreeVector(
          0.0,
          0.0,
          aluminumContactOffsetZ));

  auto* aluminumRightSolid = new G4UnionSolid(
      "AluminumRight_solid",
      aluminumRightFinSolid,
      aluminumRightContactSolid,
      nullptr,
      G4ThreeVector(
          0.0,
          0.0,
          aluminumContactOffsetZ));

  auto* aluminumLeftLogical = new G4LogicalVolume(
      aluminumLeftSolid,
      fAluminum,
      "AluminumLeft_log");

  auto* aluminumRightLogical = new G4LogicalVolume(
      aluminumRightSolid,
      fAluminum,
      "AluminumRight_log");

  auto* aluminumVis = new G4VisAttributes(
      G4Colour(0.25, 0.65, 0.95));

  aluminumVis->SetVisibility(true);
  aluminumVis->SetForceSolid(true);

  aluminumLeftLogical->SetVisAttributes(aluminumVis);
  aluminumRightLogical->SetVisAttributes(aluminumVis);

  // Place the left Al fin and contact as one physical volume
  auto* aluminumLeftPhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(
          0.0,
          0.0,
          aluminumBaseCenterZ),
      aluminumLeftLogical,
      "AluminumLeft",
      worldLogical,
      false,
      0,
      checkOverlaps);

  // Place the right Al fin and contact as one physical volume
  auto* aluminumRightPhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(
          0.0,
          0.0,
          aluminumBaseCenterZ),
      aluminumRightLogical,
      "AluminumRight",
      worldLogical,
      false,
      1,
      checkOverlaps);

  const G4double aluminumPolycrystalMFP = 10.0 * nm;
  const G4double aluminumGap = 176.0e-6 * eV;
  const G4double aluminumEffectiveTemperature = 0.2 * kelvin;
  const G4double aluminumDiffusionConstant =
      6.0 * um * um / ns;
  const G4double aluminumQPTrapTime = 10.0 * us;

  const std::vector<G4VPhysicalVolume*> aluminumVolumes = {
      aluminumLeftPhys,
      aluminumRightPhys};

  for (auto* aluminumPhys : aluminumVolumes) {
    auto* physicalAluminumLattice = new G4LatticePhysical(
        aluminumLattice,
        aluminumPolycrystalMFP,
        aluminumGap,
        aluminumEffectiveTemperature,
        aluminumDiffusionConstant,
        aluminumQPTrapTime);

    physicalAluminumLattice->SetMillerOrientation(1, 0, 0);
    latticeManager->RegisterLattice(
        aluminumPhys,
        physicalAluminumLattice);
  }

  new G4CMPLogicalBorderSurface(
      "border_silicon_to_left_aluminum",
      substratePhys,
      aluminumLeftPhys,
      fSiAlInterface);

  new G4CMPLogicalBorderSurface(
      "border_left_aluminum_to_silicon",
      aluminumLeftPhys,
      substratePhys,
      fSiAlInterface);

  new G4CMPLogicalBorderSurface(
      "border_silicon_to_right_aluminum",
      substratePhys,
      aluminumRightPhys,
      fSiAlInterface);

  new G4CMPLogicalBorderSurface(
      "border_right_aluminum_to_silicon",
      aluminumRightPhys,
      substratePhys,
      fSiAlInterface);

  new G4CMPLogicalBorderSurface(
      "border_silicon_to_tungsten",
      substratePhys,
      tesPhys,
      fSiWInterface);

  new G4CMPLogicalBorderSurface(
      "border_tungsten_to_silicon",
      tesPhys,
      substratePhys,
      fSiWInterface);

  new G4CMPLogicalBorderSurface(
      "border_tungsten_to_left_aluminum",
      tesPhys,
      aluminumLeftPhys,
      fAlWInterface);

  new G4CMPLogicalBorderSurface(
      "border_left_aluminum_to_tungsten",
      aluminumLeftPhys,
      tesPhys,
      fAlWInterface);

  new G4CMPLogicalBorderSurface(
      "border_tungsten_to_right_aluminum",
      tesPhys,
      aluminumRightPhys,
      fAlWInterface);

  new G4CMPLogicalBorderSurface(
      "border_right_aluminum_to_tungsten",
      aluminumRightPhys,
      tesPhys,
      fAlWInterface);

  G4int aluminumSurfaceIndex = 0;
  for (auto* aluminumPhys : aluminumVolumes) {
    const G4String index = std::to_string(aluminumSurfaceIndex++);

    new G4CMPLogicalBorderSurface(
        G4String("border_aluminum_to_world_") + index,
        aluminumPhys,
        fWorldPhys,
        fAlVacInterface);

    new G4CMPLogicalBorderSurface(
        G4String("border_world_to_aluminum_") + index,
        fWorldPhys,
        aluminumPhys,
        fAlVacInterface);
  }

  // Silicon-vacuum boundaries
  // Define the exposed silicon-vacuum surface in both directions

  new G4CMPLogicalBorderSurface(
      "border_silicon_to_vacuum",
      substratePhys,
      fWorldPhys,
      fSiVacInterface);

  new G4CMPLogicalBorderSurface(
      "border_vacuum_to_silicon",
      fWorldPhys,
      substratePhys,
      fSiVacInterface);
}
