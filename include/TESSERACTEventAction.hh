#ifndef TESSERACTEventAction_hh
#define TESSERACTEventAction_hh 1

#include "G4UserEventAction.hh"
#include "globals.hh"

#include <fstream>
#include <unordered_set>

class G4Event;

class TESSERACTEventAction : public G4UserEventAction {
 public:
  TESSERACTEventAction();
  ~TESSERACTEventAction() override;

  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;

  void AddEnergyDeposit(
      const G4String& volumeName,
      G4double energy);

  void AddPhononEnergyEnteringAluminum(
      G4int trackID,
      G4double energy);

  void AddQuasiparticleEnergyEnteringTungsten(
      G4int trackID,
      G4double energy);

  void AddPairBreakingEnergy(
      G4int trackID,
      G4double energy);

  void CountTrack(const G4String& particleName);

  void CountStep(
      const G4String& particleName,
      const G4String& processName);

 private:
  void Reset();

  std::ofstream fOutputFile;

  G4double fSiliconEdep;
  G4double fAluminumEdep;
  G4double fTungstenEdep;
  G4double fWorldEdep;

  G4double fPhononEnergyEnteringAluminum;
  G4double fQuasiparticleEnergyEnteringTungsten;
  G4double fPairBreakingEnergy;

  G4int fPhononToAluminumCrossings;
  G4int fQuasiparticleToTungstenCrossings;
  G4int fPairBreakingInteractions;

  G4int fPhononTracks;
  G4int fQuasiparticleTracks;
  G4int fElectronTracks;
  G4int fHoleTracks;
  G4int fOtherTracks;

  G4long fTotalSteps;
  G4long fPhononSteps;
  G4long fQuasiparticleSteps;
  G4long fQPDiffusionSteps;
  G4long fTransportationSteps;
  G4long fPhononScatteringSteps;
  G4long fPhononDownconversionSteps;
  G4long fPairBreakingSteps;
  G4long fQPRadiatesPhononSteps;
  G4long fQPLocalTrappingSteps;
  G4long fQPRecombinationSteps;
  G4long fOtherProcessSteps;

  // prevent repeated crossings by the same track from being counted multiple times
  std::unordered_set<G4int> fPhononsSeenInAluminum;
  std::unordered_set<G4int> fQuasiparticlesSeenInTungsten;
  std::unordered_set<G4int> fPairBreakingPhonons;
};

#endif
