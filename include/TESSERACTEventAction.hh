#ifndef TESSERACTEventAction_hh
#define TESSERACTEventAction_hh 1

#include "TESSERACTDetectorParameters.hh"

#include "G4ThreeVector.hh"
#include "G4UserEventAction.hh"
#include "globals.hh"

#include <array>
#include <fstream>
#include <unordered_set>
#include <vector>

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

  void AddPhononFluxIntoAluminum(
      G4double energy,
      G4int channel);

  void AddQuasiparticleEnergyEnteringTungsten(
      G4int trackID,
      G4double energy,
      G4int channel);

  void AddPairBreakingEnergy(
      G4int trackID,
      G4double energy,
      G4int channel);

  void CountTrack(const G4String& particleName);

  void CountStep(
      const G4String& particleName,
      const G4String& processName);

  // One row per BogoliubovQP at the moment it is stacked, recorded from
  // ClassifyNewTrack before the track is killed. parentID is the track ID of
  // the phonon that broke the pair, which makes per-phonon multiplicity
  // recoverable downstream.
  void RecordQPCreation(
      G4int parentID,
      G4double energy,
      G4double globalTime,
      const G4ThreeVector& position,
      const G4String& processName);

 private:
  void Reset();

  struct QPCreation {
    G4int parentID;
    G4int channel;
    G4double energy_meV;
    G4double time_ns;
    G4double x_mm;
    G4double y_mm;
    G4double z_mm;
    G4String processName;
  };

  std::ofstream fOutputFile;
  std::ofstream fQPCreationFile;

  std::vector<QPCreation> fQPCreations;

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

  std::array<G4double, TESSERACTDetectorParameters::numberOfChannels>
      fAluminumEdepByChannel{};
  std::array<G4double, TESSERACTDetectorParameters::numberOfChannels>
      fTungstenEdepByChannel{};
  std::array<G4double, TESSERACTDetectorParameters::numberOfChannels>
      fPhononEnergyEnteringAluminumByChannel{};
  std::array<G4double, TESSERACTDetectorParameters::numberOfChannels>
      fQuasiparticleEnergyEnteringTungstenByChannel{};
  std::array<G4double, TESSERACTDetectorParameters::numberOfChannels>
      fPairBreakingEnergyByChannel{};

  std::array<G4int, TESSERACTDetectorParameters::numberOfChannels>
      fPhononToAluminumCrossingsByChannel{};
  std::array<G4int, TESSERACTDetectorParameters::numberOfChannels>
      fQuasiparticleToTungstenCrossingsByChannel{};
  std::array<G4int, TESSERACTDetectorParameters::numberOfChannels>
      fPairBreakingInteractionsByChannel{};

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

  // Prevent repeated crossings by the same track from being counted multiple
  // times. Track IDs are unique within an event, so the total and per-channel
  // bookkeeping can share these sets.
  std::unordered_set<G4int> fQuasiparticlesSeenInTungsten;
  std::unordered_set<G4int> fPairBreakingPhonons;
};

#endif
