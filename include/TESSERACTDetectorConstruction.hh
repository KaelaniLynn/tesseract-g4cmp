#ifndef TESSERACTDetectorConstruction_hh
#define TESSERACTDetectorConstruction_hh 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4CMPSurfaceProperty;
class G4Material;
class G4VPhysicalVolume;

class TESSERACTDetectorConstruction : public G4VUserDetectorConstruction {
 public:
  TESSERACTDetectorConstruction();
  ~TESSERACTDetectorConstruction() override;

  G4VPhysicalVolume* Construct() override;

 private:
  void DefineMaterials();
  void SetupGeometry();

  G4Material* fVacuum;
  G4Material* fSilicon;
  G4Material* fAluminum;
  G4Material* fTungsten;

  G4VPhysicalVolume* fWorldPhys;
  G4CMPSurfaceProperty* fSiVacInterface;
  G4CMPSurfaceProperty* fSiAlInterface;
  G4CMPSurfaceProperty* fSiWInterface;
  G4CMPSurfaceProperty* fAlWInterface;
  G4CMPSurfaceProperty* fAlAlInterface;
  G4CMPSurfaceProperty* fAlVacInterface;
  G4CMPSurfaceProperty* fSiVacSideInterface;  // diced side walls
  G4CMPSurfaceProperty* fWVacInterface;  // exposed W faces (uniformity test only)
  G4CMPSurfaceProperty* fSiPadInterface; // Si -> Al wire-bond pads (phonon sink)

  G4bool fConstructed;
};

#endif