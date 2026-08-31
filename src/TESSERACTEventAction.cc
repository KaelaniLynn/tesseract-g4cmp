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
      fOtherTracks(0),
      fTotalSteps(0),
      fPhononSteps(0),
      fQuasiparticleSteps(0),
      fQPDiffusionSteps(0),
      fTransportationSteps(0),
      fPhononScatteringSteps(0),
      fPhononDownconversionSteps(0),
      fPairBreakingSteps(0),
      fQPRadiatesPhononSteps(0),
      fQPLocalTrappingSteps(0),
      fQPRecombinationSteps(0),
      fOtherProcessSteps(0) {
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
      << "other_tracks,"
      << "total_steps,"
      << "phonon_steps,"
      << "quasiparticle_steps,"
      << "qp_diffusion_steps,"
      << "transportation_steps,"
      << "phonon_scattering_steps,"
      << "phonon_downconversion_steps,"
      << "pair_breaking_steps,"
      << "qp_radiates_phonon_steps,"
      << "qp_local_trapping_steps,"
      << "qp_recombination_steps,"
      << "other_process_steps\n";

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

  fTotalSteps = 0;
  fPhononSteps = 0;
  fQuasiparticleSteps = 0;
  fQPDiffusionSteps = 0;
  fTransportationSteps = 0;
  fPhononScatteringSteps = 0;
  fPhononDownconversionSteps = 0;
  fPairBreakingSteps = 0;
  fQPRadiatesPhononSteps = 0;
  fQPLocalTrappingSteps = 0;
  fQPRecombinationSteps = 0;
  fOtherProcessSteps = 0;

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
  // G4CMP downsampling represents many physical particles with one statistical primary -> weight included here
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
      initialEnergy +=
          primary->GetWeight()
          * primary->GetKineticEnergy();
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
      << fOtherTracks << ','
      << fTotalSteps << ','
      << fPhononSteps << ','
      << fQuasiparticleSteps << ','
      << fQPDiffusionSteps << ','
      << fTransportationSteps << ','
      << fPhononScatteringSteps << ','
      << fPhononDownconversionSteps << ','
      << fPairBreakingSteps << ','
      << fQPRadiatesPhononSteps << ','
      << fQPLocalTrappingSteps << ','
      << fQPRecombinationSteps << ','
      << fOtherProcessSteps << '\n';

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

void TESSERACTEventAction::CountStep(
    const G4String& particleName,
    const G4String& processName) {
  ++fTotalSteps;

  if (particleName.find("phonon") != std::string::npos) {
    ++fPhononSteps;
  } else if (
      particleName.find("BogoliubovQP")
      != std::string::npos) {
    ++fQuasiparticleSteps;
  }

  if (processName == "qpDiffusion") {
    ++fQPDiffusionSteps;
  } else if (processName == "Transportation") {
    ++fTransportationSteps;
  } else if (
      processName.find("Scattering") != std::string::npos
      || processName.find("scattering") != std::string::npos) {
    ++fPhononScatteringSteps;
  } else if (processName == "phononDownconversion") {
    ++fPhononDownconversionSteps;
  } else if (processName == "scPairBreaking") {
    ++fPairBreakingSteps;
  } else if (processName == "qpRadiatesPhonon") {
    ++fQPRadiatesPhononSteps;
  } else if (processName == "qpLocalTrapping") {
    ++fQPLocalTrappingSteps;
  } else if (processName == "qpRecombination") {
    ++fQPRecombinationSteps;
  } else {
    ++fOtherProcessSteps;
  }
}
