#include "TESSERACTEventAction.hh"

#include "G4Event.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4SystemOfUnits.hh"

#include <string>

TESSERACTEventAction::TESSERACTEventAction()
    : fSiliconEdep(0.0),
      fAluminumEdep(0.0),
      fTungstenEdep(0.0),
      fWorldEdep(0.0),
      fPhononEnergyEnteringAluminum(0.0),
      fQuasiparticleEnergyEnteringTungsten(0.0),
      fPairBreakingEnergy(0.0),
      fPhononToAluminumCrossings(0),
      fQuasiparticleToTungstenCrossings(0),
      fPairBreakingInteractions(0),
      fPhononTracks(0),
      fQuasiparticleTracks(0),
      fElectronTracks(0),
      fHoleTracks(0),
      fOtherTracks(0) {
  fOutputFile.open(
      "TESSERACTEventSummary.csv",
      std::ios::trunc);

  fOutputFile
      << "event_id,"
      << "initial_recoil_eV,"
      << "edep_silicon_eV,"
      << "edep_aluminum_eV,"
      << "edep_tungsten_eV,"
      << "edep_world_eV,"
      << "phonon_energy_entering_aluminum_eV,"
      << "qp_energy_entering_tungsten_eV,"
      << "pair_breaking_input_energy_eV,"
      << "fin_to_tungsten_efficiency,"
      << "recoil_to_tungsten_efficiency,"
      << "phonon_to_aluminum_crossings,"
      << "qp_to_tungsten_crossings,"
      << "pair_breaking_interactions,"
      << "phonon_tracks,"
      << "quasiparticle_tracks,"
      << "electron_tracks,"
      << "hole_tracks,"
      << "other_tracks\n";

  fOutputFile.flush();
}

TESSERACTEventAction::~TESSERACTEventAction() {
  fOutputFile.close();
}

void TESSERACTEventAction::Reset() {
  fSiliconEdep = 0.0;
  fAluminumEdep = 0.0;
  fTungstenEdep = 0.0;
  fWorldEdep = 0.0;

  fPhononEnergyEnteringAluminum = 0.0;
  fQuasiparticleEnergyEnteringTungsten = 0.0;
  fPairBreakingEnergy = 0.0;

  fPhononToAluminumCrossings = 0;
  fQuasiparticleToTungstenCrossings = 0;
  fPairBreakingInteractions = 0;

  fPhononTracks = 0;
  fQuasiparticleTracks = 0;
  fElectronTracks = 0;
  fHoleTracks = 0;
  fOtherTracks = 0;

  fPhononsSeenInAluminum.clear();
  fQuasiparticlesSeenInTungsten.clear();
  fPairBreakingPhonons.clear();
}

void TESSERACTEventAction::BeginOfEventAction(
    const G4Event*) {
  Reset();
}

void TESSERACTEventAction::EndOfEventAction(
    const G4Event* event) {
  // sum the actual energies of all primary particles
  G4double initialEnergy = 0.0;

  for (G4int vertexIndex = 0;
       vertexIndex < event->GetNumberOfPrimaryVertex();
       ++vertexIndex) {
    const auto* vertex =
        event->GetPrimaryVertex(vertexIndex);

    if (vertex == nullptr) {
      continue;
    }

    for (const auto* primary = vertex->GetPrimary();
         primary != nullptr;
         primary = primary->GetNext()) {
      initialEnergy += primary->GetKineticEnergy();
    }
  }

  G4double finToTungstenEfficiency = 0.0;

  if (fPhononEnergyEnteringAluminum > 0.0) {
    finToTungstenEfficiency =
        fQuasiparticleEnergyEnteringTungsten
        / fPhononEnergyEnteringAluminum;
  }

  G4double recoilToTungstenEfficiency = 0.0;

  if (initialEnergy > 0.0) {
    recoilToTungstenEfficiency =
        fQuasiparticleEnergyEnteringTungsten
        / initialEnergy;
  }

  fOutputFile
      << event->GetEventID() << ','
      << initialEnergy / eV << ','
      << fSiliconEdep / eV << ','
      << fAluminumEdep / eV << ','
      << fTungstenEdep / eV << ','
      << fWorldEdep / eV << ','
      << fPhononEnergyEnteringAluminum / eV << ','
      << fQuasiparticleEnergyEnteringTungsten / eV << ','
      << fPairBreakingEnergy / eV << ','
      << finToTungstenEfficiency << ','
      << recoilToTungstenEfficiency << ','
      << fPhononToAluminumCrossings << ','
      << fQuasiparticleToTungstenCrossings << ','
      << fPairBreakingInteractions << ','
      << fPhononTracks << ','
      << fQuasiparticleTracks << ','
      << fElectronTracks << ','
      << fHoleTracks << ','
      << fOtherTracks << '\n';

  // avoid forcing a disk write after every event
  if ((event->GetEventID() + 1) % 1000 == 0) {
    fOutputFile.flush();
  }
}

void TESSERACTEventAction::AddEnergyDeposit(
    const G4String& volumeName,
    G4double energy) {
  if (volumeName.find("Silicon") != std::string::npos) {
    fSiliconEdep += energy;
  } else if (
      volumeName.find("Aluminum") != std::string::npos) {
    fAluminumEdep += energy;
  } else if (
      volumeName.find("Tungsten") != std::string::npos) {
    fTungstenEdep += energy;
  } else {
    fWorldEdep += energy;
  }
}

void TESSERACTEventAction::
    AddPhononEnergyEnteringAluminum(
        G4int trackID,
        G4double energy) {
  // insert().second is true only the first time this track ID is encountered
  if (fPhononsSeenInAluminum.insert(trackID).second) {
    fPhononEnergyEnteringAluminum += energy;
    ++fPhononToAluminumCrossings;
  }
}

void TESSERACTEventAction::
    AddQuasiparticleEnergyEnteringTungsten(
        G4int trackID,
        G4double energy) {
  if (fQuasiparticlesSeenInTungsten
          .insert(trackID)
          .second) {
    fQuasiparticleEnergyEnteringTungsten += energy;
    ++fQuasiparticleToTungstenCrossings;
  }
}

void TESSERACTEventAction::AddPairBreakingEnergy(
    G4int trackID,
    G4double energy) {
  if (fPairBreakingPhonons.insert(trackID).second) {
    fPairBreakingEnergy += energy;
    ++fPairBreakingInteractions;
  }
}

void TESSERACTEventAction::CountTrack(
    const G4String& particleName) {
  if (particleName.find("phonon") != std::string::npos) {
    ++fPhononTracks;
  } else if (
      particleName.find("BogoliubovQP")
      != std::string::npos) {
    ++fQuasiparticleTracks;
  } else if (
      particleName.find("electron")
      != std::string::npos) {
    ++fElectronTracks;
  } else if (
      particleName.find("hole")
      != std::string::npos) {
    ++fHoleTracks;
  } else {
    ++fOtherTracks;
  }
}