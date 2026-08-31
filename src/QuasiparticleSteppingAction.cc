/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// Basic user stepping action for the TESSERACT single-QET simulation

// Output strategy:
//   Event-summary quantities are accumulated for every simulated step
//   Important physics steps are always written to TrackSteps
//   Routine bulk phonon and QP steps are periodically sampled (can be set)
//   Every geometry-boundary step is retained for interface studies
//   First and final steps are retained for track reconstruction

#include "QuasiparticleSteppingAction.hh"
#include "TESSERACTEventAction.hh"

#include "G4CMPTrackUtils.hh"
#include "G4CMPVTrackInfo.hh"
#include "G4GenericMessenger.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4StepStatus.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"
#include "globals.hh"

#include <fstream>
#include <iomanip>
#include <string>


// Constructor

QuasiparticleSteppingAction::
    QuasiparticleSteppingAction(
        TESSERACTEventAction* eventAction)
    : fEventAction(eventAction),
      fWriteTrackSteps(true),

      // by default, save every 10th routine phonon step
      fPhononStepStride(10),

      // QP diffusion produces many nearly identical steps, so save every 100th routine QP step by default
      fQPStepStride(100),

      // NOTE: both can be changed in the macro -> concerns about output data

      fMessenger(nullptr) {

  // Create the detailed track-step output file

  // std::ios::trunc -> a new program run replaces an existing file with the same name
  fOutputFile.open(
      "TESSERACTTrackSteps.csv",
      std::ios::trunc);

  // CSV header

  // pre_dir_* and post_dir_* are unit momentum directions
  // useful for studying reflection, transmission, and angular changes at material boundaries
  fOutputFile
      << "run_id,"
      << "event_id,"
      << "track_id,"
      << "parent_id,"
      << "step_id,"
      << "particle,"
      << "weight,"

      << "pre_x_mm,"
      << "pre_y_mm,"
      << "pre_z_mm,"
      << "pre_t_ns,"
      << "pre_kinetic_energy_eV,"
      << "pre_dir_x,"
      << "pre_dir_y,"
      << "pre_dir_z,"

      << "post_x_mm,"
      << "post_y_mm,"
      << "post_z_mm,"
      << "post_t_ns,"
      << "post_kinetic_energy_eV,"
      << "post_dir_x,"
      << "post_dir_y,"
      << "post_dir_z,"

      << "weighted_pre_kinetic_energy_eV,"
      << "weighted_post_kinetic_energy_eV,"
      << "edep_eV,"
      << "weighted_edep_eV,"
      << "niel_eV,"
      << "weighted_niel_eV,"
      << "reflections,"
      << "process,"
      << "pre_volume,"
      << "post_volume,"
      << "track_status\n";

  // flush the header once so it appears immediately
  fOutputFile.flush();


  // macro controls

  fMessenger = new G4GenericMessenger(
      this,
      "/tesseract/output/",
      "TESSERACT CSV output control");


  // completely enable or disable TrackSteps output

  // false still preserves TESSERACTEventSummary.csv because that file is handled by TESSERACTEventAction
  auto& writeTrackStepsCommand =
      fMessenger->DeclareProperty(
          "writeTrackSteps",
          fWriteTrackSteps,
          "Write selected phonon and QP steps to "
          "TESSERACTTrackSteps.csv");

  writeTrackStepsCommand.SetParameterName(
      "write",
      false);

  writeTrackStepsCommand.SetStates(
      G4State_Idle);


  // set how often routine phonon steps are written

  // a value of:
  //   1   -> write every routine phonon step
  //   10  -> write every 10th routine phonon step and so on...

  // important and boundary steps are written regardless
  auto& phononStrideCommand =
      fMessenger->DeclareProperty(
          "phononStepStride",
          fPhononStepStride,
          "Save every Nth routine phonon step");

  phononStrideCommand.SetParameterName(
      "stride",
      false);

  phononStrideCommand.SetStates(
      G4State_Idle);


  // set how often routine QP diffusion steps are written

  // important QP processes, boundary steps, and final steps are written regardless 
  auto& qpStrideCommand =
      fMessenger->DeclareProperty(
          "qpStepStride",
          fQPStepStride,
          "Save every Nth routine QP diffusion step");

  qpStrideCommand.SetParameterName(
      "stride",
      false);

  qpStrideCommand.SetStates(
      G4State_Idle);
}


// Destructor

QuasiparticleSteppingAction::
    ~QuasiparticleSteppingAction() {

  // closing the file also flushes buffered output
  fOutputFile.close();

  delete fMessenger;
}


// process every Geant4 step

void QuasiparticleSteppingAction::
    UserSteppingAction(
        const G4Step* step) {

  const G4Track* track =
      step->GetTrack();

  const G4StepPoint* preStepPoint =
      step->GetPreStepPoint();

  const G4StepPoint* postStepPoint =
      step->GetPostStepPoint();


  // basic track information

  const G4String particleName =
      track->GetParticleDefinition()
          ->GetParticleName();

  const G4double weight =
      track->GetWeight();

  const G4bool isPhonon =
      particleName.find("phonon")
      != std::string::npos;

  const G4bool isQuasiparticle =
      particleName.find("BogoliubovQP")
      != std::string::npos;


  // volumes before and after the step

  const G4VPhysicalVolume* preVolume =
      preStepPoint->GetPhysicalVolume();

  const G4VPhysicalVolume* postVolume =
      postStepPoint->GetPhysicalVolume();

  const G4String preVolumeName =
      preVolume
          ? preVolume->GetName()
          : "OutsideWorld";

  const G4String postVolumeName =
      postVolume
          ? postVolume->GetName()
          : "OutsideWorld";


  // process responsible for ending the step

  const G4VProcess* process =
      postStepPoint->GetProcessDefinedStep();

  const G4String processName =
      process
          ? process->GetProcessName()
          : "None";


  // weighted energy represents the physical energy carried by a statistically sampled G4CMP track
  const G4double weightedEnergy =
      weight
      * preStepPoint->GetKineticEnergy();


  // Detector-relevant boundary crossings

  // a phonon moves from the silicon substrate into any of the aluminum fin/contact volumes
  const G4bool phononEntersAluminum =
      preVolume != postVolume
      && isPhonon
      && preVolumeName == "SiliconSubstrate"
      && postVolumeName.find("Aluminum")
         != std::string::npos;


  // a Bogoliubov QP moves from aluminum into the tungsten TES
  const G4bool qpEntersTungsten =
      preVolume != postVolume
      && isQuasiparticle
      && postVolumeName == "TungstenTES";


  // Exact event-summary bookkeeping

  // this section runs for every simulated step, including steps that are not written to TESSERACTTrackSteps.csv
  // sampling the track-step CSV does not change the event-summary energies or interaction counts

  if (
      track->GetCurrentStepNumber() == 1
      && fEventAction) {

    fEventAction->CountTrack(
        particleName);
  }


  if (fEventAction) {

    // Count every simulated step by particle and limiting process.
    // This is independent of the optional detailed TrackSteps CSV.
    fEventAction->CountStep(
        particleName,
        processName);

    // standard Geant4 deposited energy

    // G4CMP phonon/QP processes frequently report zero ordinary deposited energy because energy is transferred through track creation and conversion instead
    fEventAction->AddEnergyDeposit(
        preVolumeName,
        weight * step->GetTotalEnergyDeposit());


    // EventAction uses track IDs to count only the first qualifying Si-to-Al crossing for each phonon track
    if (phononEntersAluminum) {
      fEventAction
          ->AddPhononEnergyEnteringAluminum(
              track->GetTrackID(),
              weightedEnergy);
    }


    // EventAction uses track IDs to count only the first qualifying Al-to-W crossing for each QP track
    if (qpEntersTungsten) {
      fEventAction
          ->AddQuasiparticleEnergyEnteringTungsten(
              track->GetTrackID(),
              weightedEnergy);
    }


    // record the weighted incoming phonon energy whenever superconducting pair breaking occurs
    if (processName == "scPairBreaking") {
      fEventAction->AddPairBreakingEnergy(
          track->GetTrackID(),
          weightedEnergy);
    }
  }


  // decide whether this step should be written

  const G4int stepNumber =
      track->GetCurrentStepNumber();

  const G4TrackStatus trackStatus =
      track->GetTrackStatus();


  // always retain the first point of every trajectory
  const G4bool isFirstStep =
      stepNumber == 1;


  // Aaways retain the final or otherwise non-active point

  // This is important for:
  //   determining the final reflection count
  //   checking that a track completed
  //   detecting partial or aborted events
  const G4bool isFinalStep =
      trackStatus != fAlive;


  // Preserve every geometry-boundary step

  // These are the steps needed to study:
  //   reflection
  //   transmission
  //   surface losses
  //   Si-vacuum interactions
  //   Si-Al interactions
  //   Al-W interactions
  //   Al-vacuum interactions
  const G4bool isBoundaryStep =
      postStepPoint->GetStepStatus()
      == fGeomBoundary;


  // always retain processes that change the physical population or are especially relevant to QET response
  const G4bool isImportantProcess =
      processName == "scPairBreaking"
      || processName == "qpRadiatesPhonon"
      || processName == "qpLocalTrapping"
      || processName == "qpRecombination"
      || processName == "phononDownconversion";


  // select the appropriate sampling stride
  G4int outputStride = 1;

  if (isQuasiparticle) {
    outputStride = fQPStepStride;
  } else if (isPhonon) {
    outputStride = fPhononStepStride;
  }


  // Stride <= 1 means "write every routine step"
  const G4bool isPeriodicSample =
      outputStride <= 1
      || stepNumber % outputStride == 0;


  // step is written if it is needed for track reconstruction, interface physics, QET response, or periodic path sampling
  const G4bool shouldWriteStep =
      isFirstStep
      || isFinalStep
      || isBoundaryStep
      || phononEntersAluminum
      || qpEntersTungsten
      || isImportantProcess
      || isPeriodicSample;


  if (
      fWriteTrackSteps
      && shouldWriteStep) {

    ExportStepInformation(step);
  }
}


// write one selected step to TESSERACTTrackSteps.csv

void QuasiparticleSteppingAction::
    ExportStepInformation(
        const G4Step* step) {

  const G4StepPoint* preSP =
      step->GetPreStepPoint();

  const G4StepPoint* postSP =
      step->GetPostStepPoint();

  const G4Track* track =
      step->GetTrack();


  const G4int thisStepNumber =
      track->GetCurrentStepNumber();

  const G4int runNumber =
      G4RunManager::GetRunManager()
          ->GetCurrentRun()
          ->GetRunID();

  const G4int eventNumber =
      G4RunManager::GetRunManager()
          ->GetCurrentEvent()
          ->GetEventID();

  const G4int trackNumber =
      track->GetTrackID();

  const G4String particleName =
      track->GetParticleDefinition()
          ->GetParticleName();


  // only phonons and Bogoliubov quasiparticles are written to the detailed track file
  const G4bool isPhonon =
      particleName.find("phonon")
      != std::string::npos;

  const G4bool isQuasiparticle =
      particleName.find("BogoliubovQP")
      != std::string::npos;

  if (!isPhonon && !isQuasiparticle) {
    return;
  }


  // position, time, energy, and direction

  const G4double preStepX_mm =
      preSP->GetPosition().x() / mm;

  const G4double preStepY_mm =
      preSP->GetPosition().y() / mm;

  const G4double preStepZ_mm =
      preSP->GetPosition().z() / mm;

  const G4double preStepT_ns =
      preSP->GetGlobalTime() / ns;

  const G4double preStepEnergy_eV =
      preSP->GetKineticEnergy() / eV;


  const G4double postStepX_mm =
      postSP->GetPosition().x() / mm;

  const G4double postStepY_mm =
      postSP->GetPosition().y() / mm;

  const G4double postStepZ_mm =
      postSP->GetPosition().z() / mm;

  const G4double postStepT_ns =
      postSP->GetGlobalTime() / ns;

  const G4double postStepEnergy_eV =
      postSP->GetKineticEnergy() / eV;


  // unit vectors before and after the step

  // allow reconstruction of changes in direction at a boundary, including specular/diffuse reflection studies
  const G4ThreeVector preDirection =
      preSP->GetMomentumDirection();

  const G4ThreeVector postDirection =
      postSP->GetMomentumDirection();


  // weight and energy deposition

  const G4double trackWeight =
      track->GetWeight();

  const G4double edep_eV =
      step->GetTotalEnergyDeposit() / eV;

  const G4double niel_eV =
      step->GetNonIonizingEnergyDeposit() / eV;


  // cumulative reflection count
  
  // ReflectionCount() is cumulative for each track
  // bc the final step is always saved, the maximum recorded value gives the exact number of reflections for that track, even when routine transport steps are sampled

  std::size_t numberOfReflections = 0;

  auto* trackInfo =
      G4CMP::GetTrackInfo<G4CMPVTrackInfo>(
          track);

  if (trackInfo) {
    numberOfReflections =
        trackInfo->ReflectionCount();
  }


  // process and volume information

  const G4VProcess* process =
      postSP->GetProcessDefinedStep();

  const G4String stepProcess =
      process
          ? process->GetProcessName()
          : "None";


  const G4String preStepVolume =
      preSP->GetPhysicalVolume()
          ? preSP->GetPhysicalVolume()
                ->GetName()
          : "OutsideWorld";

  const G4String postStepVolume =
      postSP->GetPhysicalVolume()
          ? postSP->GetPhysicalVolume()
                ->GetName()
          : "OutsideWorld";


  // write the CSV row

  fOutputFile
      << runNumber << ','
      << eventNumber << ','
      << trackNumber << ','
      << track->GetParentID() << ','
      << thisStepNumber << ','
      << particleName << ','
      << trackWeight << ','

      << std::setprecision(14)

      << preStepX_mm << ','
      << preStepY_mm << ','
      << preStepZ_mm << ','
      << preStepT_ns << ','
      << preStepEnergy_eV << ','
      << preDirection.x() << ','
      << preDirection.y() << ','
      << preDirection.z() << ','

      << postStepX_mm << ','
      << postStepY_mm << ','
      << postStepZ_mm << ','
      << postStepT_ns << ','
      << postStepEnergy_eV << ','
      << postDirection.x() << ','
      << postDirection.y() << ','
      << postDirection.z() << ','

      << trackWeight * preStepEnergy_eV << ','
      << trackWeight * postStepEnergy_eV << ','
      << edep_eV << ','
      << trackWeight * edep_eV << ','
      << niel_eV << ','
      << trackWeight * niel_eV << ','
      << numberOfReflections << ','
      << stepProcess << ','
      << preStepVolume << ','
      << postStepVolume << ','
      << track->GetTrackStatus()
      << '\n';
}
