#ifndef TESSERACTDetectorParameters_hh
#define TESSERACTDetectorParameters_hh 1

#include "G4SystemOfUnits.hh"
#include "globals.hh"

namespace TESSERACTDetectorParameters {

// Full dimensions. G4Box receives half-lengths at construction time.
const G4double waferDimX = 10.0 * mm;
const G4double waferDimY = 10.0 * mm;
const G4double waferDimZ = 1.0 * mm;

const G4double worldHalfLength = 20.0 * mm;

// Two columns centered at x = +/-2 mm, with 25 QETs per column.
const G4int numberOfChannels = 2;
const G4int qetsPerChannel = 25;
const G4double channelOffsetX = 2000.0 * um;
const G4double adjacentQETOverlapY = 10.0 * um;

// TES copy-number convention used by the detector and analysis code.
//   0-24  -> left channel  (x = -2 mm)
//   25-49 -> right channel (x = +2 mm)
enum DetectorChannel : G4int {
  leftChannel = 0,
  rightChannel = 1,
  invalidChannel = -1
};

inline G4bool IsValidTESCopyNumber(G4int copyNumber) {
  return copyNumber >= 0 && copyNumber < numberOfChannels * qetsPerChannel;
}

inline G4int ChannelFromTESCopyNumber(G4int copyNumber) {
  return IsValidTESCopyNumber(copyNumber)
             ? copyNumber / qetsPerChannel
             : invalidChannel;
}

inline G4int QETIndexFromTESCopyNumber(G4int copyNumber) {
  return IsValidTESCopyNumber(copyNumber)
             ? copyNumber % qetsPerChannel
             : -1;
}

inline G4int ChannelFromVolumeName(const G4String& volumeName) {
  if (volumeName.find("LeftChannel") != G4String::npos) {
    return leftChannel;
  }
  if (volumeName.find("RightChannel") != G4String::npos) {
    return rightChannel;
  }
  return invalidChannel;
}

inline G4int ChannelFromX(G4double x) {
  if (x < 0.0) return leftChannel;
  if (x > 0.0) return rightChannel;
  return invalidChannel;
}

inline const char* ChannelLabel(G4int channel) {
  if (channel == leftChannel) return "left";
  if (channel == rightChannel) return "right";
  return "none";
}

// Reported Si(100) crystal orientation.
const G4int siliconMillerH = 1;
const G4int siliconMillerK = 0;
const G4int siliconMillerL = 0;

const G4bool checkOverlaps = true;

}  // namespace TESSERACTDetectorParameters

#endif
