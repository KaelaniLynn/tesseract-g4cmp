/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

#ifndef QuasiparticleSteppingAction_hh
#define QuasiparticleSteppingAction_hh 1

#include "G4UserSteppingAction.hh"
#include "globals.hh"

#include <fstream>

class G4Step;
class G4GenericMessenger;
class TESSERACTEventAction;

class QuasiparticleSteppingAction : public G4UserSteppingAction {
 public:
  explicit QuasiparticleSteppingAction(
      TESSERACTEventAction* eventAction);

  ~QuasiparticleSteppingAction() override;

  void UserSteppingAction(const G4Step* step) override;

  void ExportStepInformation(const G4Step* step);

 private:
  // Step-information output file.
  std::ofstream fOutputFile;

  TESSERACTEventAction* fEventAction;

  // Output controls.
  G4bool fWriteTrackSteps;

  // Save every Nth routine phonon step.
  G4int fPhononStepStride;

  // Save every Nth routine QP diffusion step.
  G4int fQPStepStride;


  // Write a row for every geometry-boundary crossing.
  // A phonon that reflects hundreds of times writes hundreds of rows,
  // so this is off by default.
  G4bool fWriteBoundarySteps;

  G4int fLastTrackID = -1;
  G4String fLastVolumeName;

  G4GenericMessenger* fMessenger;
};

#endif