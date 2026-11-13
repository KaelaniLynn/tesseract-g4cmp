/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// $Id: 539f524339ae53ad098a07cfa3bebd07784d23dd $

#include "QuasiparticleActionInitialization.hh"
#include "QuasiparticlePrimaryGeneratorAction.hh"
#include "QuasiparticleSteppingAction.hh"
#include "TESSERACTEventAction.hh"
#include "G4CMPStackingAction.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"

namespace {

// Stage-one phonon/interface study:

// Let phonons propagate normally, including transmission into aluminum and scPairBreaking
// kill each BogoliubovQP while Geant4 is classifying the new track, before that QP can take a qpDiffusion, qpRadiatesPhonon, trapping, or other transport step
// set to false and rebuild when full QP transport is needed again
constexpr G4bool kKillQuasiparticlesBeforeTracking = true;

class TESSERACTStageOneStackingAction : public G4CMPStackingAction {
 public:
  explicit TESSERACTStageOneStackingAction(
      TESSERACTEventAction* eventAction)
      : fEventAction(eventAction) {}

  G4ClassificationOfNewTrack ClassifyNewTrack(
      const G4Track* track) override {

    if (
        kKillQuasiparticlesBeforeTracking
        && track
        && track->GetParticleDefinition()->GetParticleName()
               == "BogoliubovQP") {

      // a killed track never reaches UserSteppingAction(), so count its creation here to keep quasiparticle_tracks meaningful in the event summary  
      // energy remains represented by the parent phonon's scPairBreaking bookkeeping
      if (fEventAction) {
        fEventAction->CountTrack("BogoliubovQP");
            track->GetParentID(),
            track->GetKineticEnergy(),
            track->GetGlobalTime(),
            track->GetPosition(),
            track->GetCreatorProcess()
                ? track->GetCreatorProcess()->GetProcessName()
                : G4String("unknown"));
      }

      return fKill;
    }

    return G4CMPStackingAction::ClassifyNewTrack(track);
  }

 private:
  TESSERACTEventAction* fEventAction;
};

}  // namespace

void QuasiparticleActionInitialization::Build() const {
  SetUserAction(new QuasiparticlePrimaryGeneratorAction);

  auto* eventAction = new TESSERACTEventAction;
  SetUserAction(eventAction);

  SetUserAction(
      new TESSERACTStageOneStackingAction(eventAction));

  SetUserAction(new QuasiparticleSteppingAction(eventAction));
}