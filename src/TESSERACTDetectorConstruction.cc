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
#include "G4PVPlacement.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RunManager.hh"
#include "G4SolidStore.hh"
#include "G4ThreeVector.hh"
#include "G4VisAttributes.hh"

#include <vector>

using namespace TESSERACTDetectorParameters;

TESSERACTDetectorConstruction::TESSERACTDetectorConstruction()
    : fVacuum(nullptr),
      fSilicon(nullptr),
      fAluminum(nullptr),
      fTungsten(nullptr),
      fWorldPhys(nullptr),
      fSiVacInterface(nullptr),
      fConstructed(false) {}

TESSERACTDetectorConstruction::~TESSERACTDetectorConstruction() {
  delete fSiVacInterface;
}

G4VPhysicalVolume* TESSERACTDetectorConstruction::Construct() {
  if (fConstructed) {
    if (!G4RunManager::IfGeometryHasBeenDestroyed()) {
      G4GeometryManager::GetInstance()->OpenGeometry();
      G4PhysicalVolumeStore::GetInstance()->Clean();
      G4LogicalVolumeStore::GetInstance()->Clean();
      G4SolidStore::GetInstance()->Clean();
    }

    // G4CMP associates lattice data and boundary properties with physical volumes
    // Like the example, clear those associations before rebuilding the geometry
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
  // World
  auto* worldSolid = new G4Box(
      "World_solid", worldHalfLength, worldHalfLength, worldHalfLength);

  auto* worldLogical =
      new G4LogicalVolume(worldSolid, fVacuum, "World_log");

  fWorldPhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(),
      worldLogical,
      "World",
      nullptr,
      false,
      0,
      checkOverlaps);

  worldLogical->SetVisAttributes(G4VisAttributes::GetInvisible());

  // Silicon-vacuum boundary model
  if (!fConstructed) {
    // Constructor arguments after the name are (in order btw):
    // charge absorption/reflection/minimum electron energy/minimum hole energy
    // phonon absorption/reflection/specular reflection/minimum absorption energy
    // quasiparticle absorption/reflection
  
    // This first-stage boundary is perfectly reflecting for phonons
    // It is an explicit baseline, not a fitted model of the real detector surface
    fSiVacInterface = new G4CMPSurfaceProperty(
        "SiVacSurf",
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0);

    // These coefficients eventually need to be validated or varied as detector-model nuisance parameters
    const G4double GHz = 1.e9 * hertz;
    const std::vector<G4double> anharmonicCoefficients = {
        0.0, 0.0, 0.0, 0.0, 0.0, 1.51e-14};
    const std::vector<G4double> diffuseCoefficients;
    const std::vector<G4double> specularCoefficients;

    fSiVacInterface->AddScatteringProperties(
        520.0,
        350.0,
        anharmonicCoefficients,
        diffuseCoefficients,
        specularCoefficients,
        GHz,
        GHz,
        GHz);
  }

  // TESSERACT silicon substrate: 1 cm^2 area + 1 mm thickness
  auto* waferSolid = new G4Box(
      "SiliconWafer_solid",
      0.5 * waferDimX,
      0.5 * waferDimY,
      0.5 * waferDimZ);

  auto* waferLogical =
      new G4LogicalVolume(waferSolid, fSilicon, "SiliconWafer_log");

  auto* waferPhys = new G4PVPlacement(
      nullptr,
      G4ThreeVector(),
      waferLogical,
      "SiliconWafer",
      worldLogical,
      false,
      0,
      checkOverlaps);

  auto* waferVis = new G4VisAttributes(G4Colour(0.45, 0.55, 0.70));
  waferVis->SetVisibility(true);
  waferLogical->SetVisAttributes(waferVis);

  // Give G4CMP the Si lattice dynamics and the physical crystal orientation
  auto* latticeManager = G4LatticeManager::GetLatticeManager();
  G4LatticeLogical* siliconLattice =
      latticeManager->LoadLattice(fSilicon, "Si");

  auto* physicalSiliconLattice = new G4LatticePhysical(siliconLattice);
  physicalSiliconLattice->SetMillerOrientation(
      siliconMillerH, siliconMillerK, siliconMillerL);
  latticeManager->RegisterLattice(waferPhys, physicalSiliconLattice);

  // Define both directions so later transmission models do not depend on an accidentally missing boundary
  new G4CMPLogicalBorderSurface(
      "border_silicon_to_vacuum",
      waferPhys,
      fWorldPhys,
      fSiVacInterface);

  new G4CMPLogicalBorderSurface(
      "border_vacuum_to_silicon",
      fWorldPhys,
      waferPhys,
      fSiVacInterface);
}
