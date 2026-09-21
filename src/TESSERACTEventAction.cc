#include "TESSERACTEventAction.hh"

#include "G4Event.hh"
#include "G4ParticleDefinition.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

#include <string>

using namespace TESSERACTDetectorParameters;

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
      << "other_process_steps,"
      << "recoil_x_um,"
      << "recoil_y_um,"
      << "recoil_z_um,"
      << "primary_phonon_count,"
      << "left_edep_aluminum_eV,"
      << "right_edep_aluminum_eV,"
      << "left_edep_tungsten_eV,"
      << "right_edep_tungsten_eV,"
      << "left_phonon_energy_entering_aluminum_eV,"
      << "right_phonon_energy_entering_aluminum_eV,"
      << "left_qp_energy_entering_tungsten_eV,"
      << "right_qp_energy_entering_tungsten_eV,"
      << "left_pair_breaking_input_energy_eV,"
      << "right_pair_breaking_input_energy_eV,"
      << "left_fin_to_tungsten_efficiency,"
      << "right_fin_to_tungsten_efficiency,"
      << "left_recoil_to_tungsten_efficiency,"
      << "right_recoil_to_tungsten_efficiency,"
      << "left_phonon_to_aluminum_crossings,"
      << "right_phonon_to_aluminum_crossings,"
      << "left_qp_to_tungsten_crossings,"
      << "right_qp_to_tungsten_crossings,"
      << "left_pair_breaking_interactions,"
      << "right_pair_breaking_interactions\n";

  fOutputFile.flush();

  // One row per BogoliubovQP at creation.  parent_id is the track ID of the
  // phonon that broke the pair, so per-phonon multiplicity is recoverable by
  // joining against TESSERACTTrackSteps.csv on (event_id, track_id).
  fQPCreationFile.open(
      "TESSERACTQPCreation.csv",
      std::ios::trunc);

  fQPCreationFile
      << "event_id,"
      << "parent_id,"
      << "channel,"
      << "E_meV,"
      << "t_ns,"
      << "x_mm,"
      << "y_mm,"
      << "z_mm,"
      << "process\n";

  // QP energies are a few tenths of a meV; the default six significant digits
  // would round the gap-edge population into a single value.
  fQPCreationFile.precision(9);

  fQPCreationFile.flush();
}

TESSERACTEventAction::~TESSERACTEventAction() {
  fOutputFile.close();
  fQPCreationFile.close();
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

  fAluminumEdepByChannel.fill(0.0);
  fTungstenEdepByChannel.fill(0.0);
  fPhononEnergyEnteringAluminumByChannel.fill(0.0);
  fQuasiparticleEnergyEnteringTungstenByChannel.fill(0.0);
  fPairBreakingEnergyByChannel.fill(0.0);
  fPhononToAluminumCrossingsByChannel.fill(0);
  fQuasiparticleToTungstenCrossingsByChannel.fill(0);
  fPairBreakingInteractionsByChannel.fill(0);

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

  fQuasiparticlesSeenInTungsten.clear();
  fPairBreakingPhonons.clear();

  fQPCreations.clear();
}

void TESSERACTEventAction::BeginOfEventAction(
    const G4Event*) {
  Reset();
}

void TESSERACTEventAction::EndOfEventAction(
    const G4Event* event) {
  // G4CMP downsampling represents many physical particles with one statistical primary -> weight included here
  G4double initialEnergy = 0.0;

  // Number of phonons the recoil actually produced
  // This is not the same as fPhononTracks, which also counts every replacement track created when a phonon changes polarization mid-flight
  G4int primaryPhononCount = 0;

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

      const auto* definition =
          primary->GetParticleDefinition();

      if (definition
          && definition->GetParticleName().find("phonon")
                 != std::string::npos) {
        ++primaryPhononCount;
      }
    }
  }

  // Every primary shares one vertex, so the first one carries the recoil position 
  // Recorded per event so that a randomized source can be correlated against collection efficiency in analysis
  G4ThreeVector recoilPosition(0.0, 0.0, 0.0);

  if (event->GetNumberOfPrimaryVertex() > 0
      && event->GetPrimaryVertex(0) != nullptr) {
    recoilPosition =
        event->GetPrimaryVertex(0)->GetPosition();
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

  std::array<G4double, numberOfChannels>
      finToTungstenEfficiencyByChannel{};
  std::array<G4double, numberOfChannels>
      recoilToTungstenEfficiencyByChannel{};

  for (G4int channel = 0; channel < numberOfChannels; ++channel) {
    if (fPhononEnergyEnteringAluminumByChannel[channel] > 0.0) {
      finToTungstenEfficiencyByChannel[channel] =
          fQuasiparticleEnergyEnteringTungstenByChannel[channel]
          / fPhononEnergyEnteringAluminumByChannel[channel];
    }
    if (initialEnergy > 0.0) {
      recoilToTungstenEfficiencyByChannel[channel] =
          fQuasiparticleEnergyEnteringTungstenByChannel[channel]
          / initialEnergy;
    }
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
      << fOtherProcessSteps << ','
      << recoilPosition.x() / um << ','
      << recoilPosition.y() / um << ','
      << recoilPosition.z() / um << ','
      << primaryPhononCount << ','
      << fAluminumEdepByChannel[leftChannel] / eV << ','
      << fAluminumEdepByChannel[rightChannel] / eV << ','
      << fTungstenEdepByChannel[leftChannel] / eV << ','
      << fTungstenEdepByChannel[rightChannel] / eV << ','
      << fPhononEnergyEnteringAluminumByChannel[leftChannel] / eV << ','
      << fPhononEnergyEnteringAluminumByChannel[rightChannel] / eV << ','
      << fQuasiparticleEnergyEnteringTungstenByChannel[leftChannel] / eV << ','
      << fQuasiparticleEnergyEnteringTungstenByChannel[rightChannel] / eV << ','
      << fPairBreakingEnergyByChannel[leftChannel] / eV << ','
      << fPairBreakingEnergyByChannel[rightChannel] / eV << ','
      << finToTungstenEfficiencyByChannel[leftChannel] << ','
      << finToTungstenEfficiencyByChannel[rightChannel] << ','
      << recoilToTungstenEfficiencyByChannel[leftChannel] << ','
      << recoilToTungstenEfficiencyByChannel[rightChannel] << ','
      << fPhononToAluminumCrossingsByChannel[leftChannel] << ','
      << fPhononToAluminumCrossingsByChannel[rightChannel] << ','
      << fQuasiparticleToTungstenCrossingsByChannel[leftChannel] << ','
      << fQuasiparticleToTungstenCrossingsByChannel[rightChannel] << ','
      << fPairBreakingInteractionsByChannel[leftChannel] << ','
      << fPairBreakingInteractionsByChannel[rightChannel] << '\n';

  // Row count here must equal quasiparticle_tracks for the same event; if it
  // does not, RecordQPCreation and CountTrack have diverged at the call site.
  for (const auto& qp : fQPCreations) {
    fQPCreationFile
        << event->GetEventID() << ','
        << qp.parentID << ','
        << ChannelLabel(qp.channel) << ','
        << qp.energy_meV << ','
        << qp.time_ns << ','
        << qp.x_mm << ','
        << qp.y_mm << ','
        << qp.z_mm << ','
        << qp.processName << '\n';
  }

  // avoid forcing a disk write after every event
  if ((event->GetEventID() + 1) % 1000 == 0) {
    fOutputFile.flush();
    fQPCreationFile.flush();
  }
}

void TESSERACTEventAction::AddEnergyDeposit(
    const G4String& volumeName,
    G4double energy) {
  const G4int channel = ChannelFromVolumeName(volumeName);

  if (volumeName.find("Silicon") != std::string::npos) {
    fSiliconEdep += energy;
  } else if (
      volumeName.find("Aluminum") != std::string::npos) {
    fAluminumEdep += energy;
    if (channel != invalidChannel) {
      fAluminumEdepByChannel[channel] += energy;
    }
  } else if (
      volumeName.find("Tungsten") != std::string::npos) {
    fTungstenEdep += energy;
    if (channel != invalidChannel) {
      fTungstenEdepByChannel[channel] += energy;
    }
  } else {
    fWorldEdep += energy;
  }
}

void TESSERACTEventAction::AddPhononFluxIntoAluminum(
    G4double energy,
    G4int channel) {
  fPhononEnergyEnteringAluminum += energy;
  if (channel != invalidChannel) {
    fPhononEnergyEnteringAluminumByChannel[channel] += energy;
  }

  // count arrivals only, so the crossing counter stays a positive integer
  if (energy > 0.0) {
    ++fPhononToAluminumCrossings;
    if (channel != invalidChannel) {
      ++fPhononToAluminumCrossingsByChannel[channel];
    }
  }
}

void TESSERACTEventAction::
    AddQuasiparticleEnergyEnteringTungsten(
        G4int trackID,
        G4double energy,
        G4int channel) {
  if (fQuasiparticlesSeenInTungsten
          .insert(trackID)
          .second) {
    fQuasiparticleEnergyEnteringTungsten += energy;
    ++fQuasiparticleToTungstenCrossings;
    if (channel != invalidChannel) {
      fQuasiparticleEnergyEnteringTungstenByChannel[channel] += energy;
      ++fQuasiparticleToTungstenCrossingsByChannel[channel];
    }
  }
}

void TESSERACTEventAction::AddPairBreakingEnergy(
    G4int trackID,
    G4double energy,
    G4int channel) {
  if (fPairBreakingPhonons.insert(trackID).second) {
    fPairBreakingEnergy += energy;
    ++fPairBreakingInteractions;
    if (channel != invalidChannel) {
      fPairBreakingEnergyByChannel[channel] += energy;
      ++fPairBreakingInteractionsByChannel[channel];
    }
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

void TESSERACTEventAction::RecordQPCreation(
    G4int parentID,
    G4double energy,
    G4double globalTime,
    const G4ThreeVector& position,
    const G4String& processName) {
  // unit conversion lives here so the stacking-action call site can pass raw Geant4 quantities
  fQPCreations.push_back(
      QPCreation{parentID,
                 ChannelFromX(position.x()),
                 energy / (1.0e-3 * eV),
                 globalTime / ns,
                 position.x() / mm,
                 position.y() / mm,
                 position.z() / mm,
                 processName});
}
