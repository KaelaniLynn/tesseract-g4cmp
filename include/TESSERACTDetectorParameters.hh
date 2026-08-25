#ifndef TESSERACTDetectorParameters_hh
#define TESSERACTDetectorParameters_hh 1

#include "G4SystemOfUnits.hh"
#include "globals.hh"

// Geometry constants for the first TESSERACT validation model
// G4Box accepts half-lengths, while these constants are full dimensions
namespace TESSERACTDetectorParameters {

const G4double waferDimX = 10.0 * mm;
const G4double waferDimY = 10.0 * mm;
const G4double waferDimZ = 1.0 * mm;

// This is the half-length of the cubic world volume
const G4double worldHalfLength = 20.0 * mm;

// The first model uses the detector's reported Si(100) orientation
const G4int siliconMillerH = 1;
const G4int siliconMillerK = 0;
const G4int siliconMillerL = 0;

const G4bool checkOverlaps = true;

}  // namespace TESSERACTDetectorParameters

#endif
