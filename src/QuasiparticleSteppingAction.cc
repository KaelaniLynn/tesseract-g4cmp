/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// Basic user stepping action for the TESSERACT two-channel simulation

// Output strategy:
//   Event-summary quantities are accumulated for every simulated step
//   Important physics steps are always written to TrackSteps
//   Routine bulk phonon and QP steps are periodically sampled (can be set)
//   Geometry-boundary steps are written only if writeBoundarySteps is set
//   First and final steps are retained for track reconstruction

#include "QuasiparticleSteppingAction.hh"
#include "TESSERACTDetectorParameters.hh"
#include "TESSERACTEventAction.hh"
#include "TESSERACTFilmModel.hh"  // KAPLAN: shared film-model switch

#include "G4EventManager.hh"
#include "G4CMPTrackUtils.hh"
#include "G4CMPVTrackInfo.hh"
#include "G4Event.hh"             // KAPLAN
#include "G4GenericMessenger.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4StepStatus.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"         // KAPLAN
#include "G4ThreeVector.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"
#include "globals.hh"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>                 // KAPLAN
#include <string>

using namespace TESSERACTDetectorParameters;

namespace {

// Stuck-QP guards.
//
// At low Al/W absorption a QP reflected off the W can diffuse into a vertex
// of the AluminumLeftFin outline (seen at x = -13.00 um, y = +/-6.50 um).
// G4CMPQPDiffusion sizes each step from the 2D safety to the nearest edge,
// which is ~0 at a vertex, so the step collapses to ~3 fs / ~nm.  Each step
// also costs two tessellated-solid safety queries (the fin is a non-convex
// G4ExtrudedSolid), so the track advances only a few fs per second of CPU
// and would need ~1e9 steps to reach the Al trap time.  qpDiffusion steps do
// not increment the reflection count, so /g4cmp/qpBounces never stops them.
//
// Guard 1 (window): over kGuardWindow consecutive steps, if the QP moved less
// than kGuardMinMove AND its clock advanced less than kGuardMinTime, kill it.
// A healthy QP advances ~100s of ns in a few tens of steps, so it never
// trips this.  Kills are logged to TESSERACTStuckQPs.csv.
//
// Guard 2 (hard cap): any QP past kMaxQPSteps is killed regardless.
constexpr G4int kGuardWindow  = 1000;
const G4double  kGuardMinMove = 0.1 * um;
const G4double  kGuardMinTime = 0.1 * ns;
constexpr G4int kMaxQPSteps   = 2000000;

struct StuckGuardState {
  G4int trackID = -1;
  G4int windowSteps = 0;
  G4ThreeVector anchorPos;
  G4double anchorTime = 0.0;
  G4int nKilled = 0;
};

StuckGuardState& GuardState() {
  thread_local StuckGuardState state;
  return state;
}

std::ofstream& StuckQPStream() {
  thread_local std::ofstream stream;
  thread_local G4bool opened = false;
  if (!opened) {
    opened = true;
    std::string fileName = "TESSERACTStuckQPs";
    const G4int threadID = G4Threading::G4GetThreadId();
    if (threadID >= 0) fileName += "_t" + std::to_string(threadID);
    fileName += ".csv";
    stream.open(fileName, std::ios::out | std::ios::trunc);
    stream << std::setprecision(12);
    stream << "run_id,event_id,track_id,step_id,x_mm,y_mm,z_mm,t_ns,"
              "kinetic_energy_eV,volume,moved_um,elapsed_ns\n";
  }
  return stream;
}

// Returns true if the QP was killed.  Must be called only for BogoliubovQP.
G4bool KillIfStuckQP(const G4Step* step) {
  G4Track* track = step->GetTrack();
  if (track->GetTrackStatus() != fAlive) return false;

  StuckGuardState& g = GuardState();
  const G4StepPoint* post = step->GetPostStepPoint();
  const G4ThreeVector pos = post->GetPosition();
  const G4double t = post->GetGlobalTime();

  // new track (track IDs restart every event, so also reset on step 1)
  if (track->GetCurrentStepNumber() == 1 || track->GetTrackID() != g.trackID) {
    g.trackID = track->GetTrackID();
    g.windowSteps = 0;
    g.anchorPos = pos;
    g.anchorTime = t;
    return false;
  }

  if (++g.windowSteps < kGuardWindow) return false;

  const G4double moved = (pos - g.anchorPos).mag();
  const G4double elapsed = t - g.anchorTime;
  g.windowSteps = 0;
  g.anchorPos = pos;
  g.anchorTime = t;
  if (moved >= kGuardMinMove || elapsed >= kGuardMinTime) return false;

  // stuck: kill and log
  track->SetTrackStatus(fStopAndKill);
  ++g.nKilled;

  const G4RunManager* runManager = G4RunManager::GetRunManager();
  const G4Run* run = runManager->GetCurrentRun();
  const G4Event* event = runManager->GetCurrentEvent();
  const G4int runID = run ? run->GetRunID() : -1;
  const G4int eventID = event ? event->GetEventID() : -1;
  const G4VPhysicalVolume* pv = step->GetPreStepPoint()->GetPhysicalVolume();
  const G4String volName = pv ? pv->GetName() : G4String("none");

  StuckQPStream()
      << runID << ',' << eventID << ',' << track->GetTrackID() << ','
      << track->GetCurrentStepNumber() << ','
      << pos.x() / mm << ',' << pos.y() / mm << ',' << pos.z() / mm << ','
      << t / ns << ',' << post->GetKineticEnergy() / eV << ','
      << volName << ',' << moved / um << ',' << elapsed / ns
      << std::endl;   // flush so the file is current while the job runs

  G4cout << "[TESSERACT] stuck QP killed: run " << runID
         << " event " << eventID
         << " track " << track->GetTrackID()
         << " step " << track->GetCurrentStepNumber()
         << " in " << volName
         << " at (" << pos.x() / um << ", " << pos.y() / um << ", "
         << pos.z() / um << ") um, t = " << t / ns << " ns"
         << "  [total stuck: " << g.nKilled << "]" << G4endl;
  return true;
}

// KAPLAN: the local KaplanFilmModelSelected() parser was removed.  The mode is
// now read from TESSERACT::SelectedFilmModel() (TESSERACTFilmModel.hh), the
// same function the detector construction uses, so the geometry and the
// stepping action can never disagree about which film model is active.


// KAPLAN: validation output for the Kaplan film model.
//
// One row per Kaplan absorption, written to TESSERACTKaplanDiagnostics.csv
// (sequential) or TESSERACTKaplanDiagnostics_t<N>.csv (MT worker N).  Records
// both deposit fields so the first debug run shows which one the installed
// G4CMPPhononElectrode fills, the phonons re-emitted by the cascade and their
// weights (should equal the parent weight), and an energy balance that should
// be ~0 with subgapAbsorption = 0.
std::ofstream& KaplanDiagnosticsStream() {
  thread_local std::ofstream stream;
  thread_local G4bool opened = false;
  if (!opened) {
    opened = true;
    std::string fileName = "TESSERACTKaplanDiagnostics";
    const G4int threadID = G4Threading::G4GetThreadId();
    if (threadID >= 0) fileName += "_t" + std::to_string(threadID);
    fileName += ".csv";
    stream.open(fileName, std::ios::out | std::ios::trunc);
    stream << std::setprecision(12);
    stream << "run_id,event_id,track_id,x_um,y_um,z_um,t_ns,weight,"
              "absorbed_eV,edep_total_eV,edep_niel_eV,qp_eV,"
              "reemitted_eV,n_reemitted,"
              "reemitted_weight_min,reemitted_weight_max,balance_eV\n";
  }
  return stream;
}

void WriteKaplanDiagnostics(
    const G4Step* step,
    G4double weight,
    G4double qpEnergy) {
  const G4StepPoint* pre = step->GetPreStepPoint();
  const G4StepPoint* post = step->GetPostStepPoint();
  const G4Track* track = step->GetTrack();

  const G4double absorbed = pre->GetKineticEnergy();

  // Phonons re-emitted by the Kaplan cascade are secondaries of this step.
  G4double reemitted = 0.0;
  G4int nReemitted = 0;
  G4double wMin = std::numeric_limits<G4double>::max();
  G4double wMax = 0.0;
  if (const auto* secondaries = step->GetSecondaryInCurrentStep()) {
    for (const G4Track* secondary : *secondaries) {
      reemitted += secondary->GetKineticEnergy();
      wMin = std::min(wMin, secondary->GetWeight());
      wMax = std::max(wMax, secondary->GetWeight());
      ++nReemitted;
    }
  }
  if (nReemitted == 0) {
    wMin = 0.0;
    wMax = 0.0;
  }

  const G4RunManager* runManager = G4RunManager::GetRunManager();
  const G4Run* run = runManager->GetCurrentRun();
  const G4Event* event = runManager->GetCurrentEvent();
  const G4ThreeVector& position = post->GetPosition();

  KaplanDiagnosticsStream()
      << (run ? run->GetRunID() : -1) << ','
      << (event ? event->GetEventID() : -1) << ','
      << track->GetTrackID() << ','
      << position.x() / um << ','
      << position.y() / um << ','
      << position.z() / um << ','
      << post->GetGlobalTime() / ns << ','
      << weight << ','
      << absorbed / eV << ','
      << step->GetTotalEnergyDeposit() / eV << ','
      << step->GetNonIonizingEnergyDeposit() / eV << ','
      << qpEnergy / eV << ','
      << reemitted / eV << ','
      << nReemitted << ','
      << wMin << ','
      << wMax << ','
      << (absorbed - qpEnergy - reemitted) / eV << '\n';
}

}  // namespace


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

      // boundary steps dominate output volume, since a phonon can reflect
      // many hundreds of times before it is absorbed or downconverts
      fWriteBoundarySteps(false),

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
      << "pre_channel,"
      << "post_channel,"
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
  // KAPLAN: false also suppresses TESSERACTKaplanDiagnostics.csv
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

  // important steps are written regardless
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

  // important QP processes and final steps are written regardless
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


  // optionally retain every geometry-boundary step

  // needed for reflection, transmission, and surface-loss studies
  // a phonon reflecting a few hundred times writes a few hundred rows,
  // which multiplies output size by roughly two orders of magnitude
  auto& writeBoundaryStepsCommand =
      fMessenger->DeclareProperty(
          "writeBoundarySteps",
          fWriteBoundarySteps,
          "Write every geometry-boundary step to "
          "TESSERACTTrackSteps.csv (very large output)");

  writeBoundaryStepsCommand.SetParameterName(
      "write",
      false);

  writeBoundaryStepsCommand.SetStates(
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

  // KAPLAN: shared selector; parsed once per process, cannot change mid-job.
  const G4bool kaplanMode =
      TESSERACT::SelectedFilmModel() == TESSERACT::FilmModel::Kaplan;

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


  // Stuck-QP guards (see the anonymous namespace above).
  //
  // Done before any bookkeeping so that trackStatus below already reads
  // fStopAndKill and the step is written as the track's final step.
  if (isQuasiparticle) {
    // Guard 1: no motion and no clock progress over a window of steps
    KillIfStuckQP(step);

    // Guard 2: hard step cap (backstop)
    if (track->GetCurrentStepNumber() > kMaxQPSteps
        && track->GetTrackStatus() == fAlive) {
      const G4ThreeVector& position = track->GetPosition();
      const G4Event* currentEvent =
          G4RunManager::GetRunManager()->GetCurrentEvent();
      G4cout << "[TESSERACT] killing stuck QP (step cap): event "
             << (currentEvent ? currentEvent->GetEventID() : -1)
             << ", track " << track->GetTrackID()
             << ", step " << track->GetCurrentStepNumber()
             << ", volume " << track->GetVolume()->GetName()
             << ", at (" << position.x() / um << ", "
             << position.y() / um << ", " << position.z() / um
             << ") um, t = " << track->GetGlobalTime() / ns << " ns"
             << G4endl;
      step->GetTrack()->SetTrackStatus(fStopAndKill);
    }
  }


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

  // reset the previous-volume memory whenever a new track starts
  // Geant4 finishes one track before beginning the next, so a single slot is enough
  if (track->GetTrackID() != fLastTrackID
      || track->GetCurrentStepNumber() == 1) {
    fLastTrackID = track->GetTrackID();
    fLastVolumeName = preVolumeName;
  }

  const G4bool nowInAluminum =
      preVolumeName.find("Aluminum") != std::string::npos;

  const G4bool wasInAluminum =
      fLastVolumeName.find("Aluminum") != std::string::npos;

  const G4int currentAluminumChannel =
      ChannelFromVolumeName(preVolumeName);

  const G4int previousAluminumChannel =
      ChannelFromVolumeName(fLastVolumeName);

  // a reflection leaves preVolumeName unchanged, so neither of these fires
  // (in Kaplan mode phonons never enter the Al, so these never fire either;
  // the Kaplan absorption step has a silicon pre-step volume, so it cannot
  // trigger phononEntersAluminum)
  const G4bool phononEntersAluminum =
      isPhonon && nowInAluminum && !wasInAluminum;

  const G4bool phononLeavesAluminum =
      isPhonon && wasInAluminum && !nowInAluminum;

  fLastVolumeName = preVolumeName;


  // a Bogoliubov QP moves from aluminum into the tungsten TES
  const G4bool qpEntersTungsten =
      preVolume != postVolume
      && isQuasiparticle
      && postVolumeName.find("TungstenTES") != std::string::npos;

  G4int tungstenChannel = invalidChannel;
  if (qpEntersTungsten && postVolume) {
    tungstenChannel =
        ChannelFromTESCopyNumber(postVolume->GetCopyNo());
    if (tungstenChannel == invalidChannel) {
      tungstenChannel = ChannelFromVolumeName(postVolumeName);
    }
  }


  // Kaplan absorption at the Si/Al surface (Part 1 only)

  // The phonon's step ends on the silicon side of an Al boundary and the
  // electrode kills it.  A reflection also ends on that boundary with an Al
  // post-step volume, but the track stays alive, so fStopAndKill separates
  // the two.  At this boundary the deposit on the step is Kaplan's
  // post-relaxation QP energy (absorberEff = 1).
  //
  // Bond pads are named "BondPad_*" (no "Aluminum"), so a pad absorption can
  // never satisfy this test.
  const G4bool kaplanAbsorption =
      kaplanMode
      && isPhonon
      && preVolumeName.find("Silicon") != std::string::npos
      && postStepPoint->GetStepStatus() == fGeomBoundary
      && postVolumeName.find("Aluminum") != std::string::npos
      && track->GetTrackStatus() == fStopAndKill;

  // Depending on the G4CMP version the electrode fills the non-ionizing
  // deposit, the total deposit, or both (total includes NIEL).  Take one,
  // never the sum.
  G4double kaplanQPEnergy = 0.0;
  if (kaplanAbsorption) {
    const G4double niel = step->GetNonIonizingEnergyDeposit();
    kaplanQPEnergy =
        niel > 0.0 ? niel : step->GetTotalEnergyDeposit();
  }


  // BOND PADS: phonon absorbed by a wire-bond pad (either film model).
  //
  // The pads are not read out, so this energy is lost.  The absorption step
  // has a silicon pre-step volume and carries the deposit (full phonon energy
  // in explicit mode, post-relaxation QP energy in Kaplan mode), so it must be
  // kept out of edep_silicon below.
  const G4bool bondPadAbsorption =
      isPhonon
      && postStepPoint->GetStepStatus() == fGeomBoundary
      && postVolumeName.find("BondPad") != std::string::npos
      && track->GetTrackStatus() == fStopAndKill;


  // KAPLAN: per-absorption validation row (debug runs only).
  if (kaplanAbsorption && fWriteTrackSteps) {
    WriteKaplanDiagnostics(step, weight, kaplanQPEnergy);
  }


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

    // count every simulated step by particle and limiting process
    // this is independent of the optional detailed TrackSteps CSV
    fEventAction->CountStep(
        particleName,
        processName);

    // standard Geant4 deposited energy

    // G4CMP phonon/QP processes frequently report zero ordinary deposited energy because energy is transferred through track creation and conversion instead
    // Kaplan deposits sit on a silicon-side step; they are recorded separately
    // below and kept out of edep_silicon so the two are never mixed.
    // BOND PADS: pad absorptions also sit on a silicon-side step and are
    // excluded for the same reason.
    if (!kaplanAbsorption && !bondPadAbsorption) {
      fEventAction->AddEnergyDeposit(
          preVolumeName,
          weight * step->GetTotalEnergyDeposit());
    }


    // Kaplan: gross phonon energy absorbed and post-relaxation QP energy,
    // with the absorption position needed for the P(x,y) weighting
    if (kaplanAbsorption) {
      fEventAction->AddKaplanAbsorption(
          track->GetTrackID(),
          weight,
          weightedEnergy,
          weight * kaplanQPEnergy,
          ChannelFromVolumeName(postVolumeName),
          postStepPoint->GetPosition(),
          postStepPoint->GetGlobalTime());
    }


    // signed flux: energy carried in on entry, carried back out on exit
    // the running sum is the energy actually retained by the film
    if (phononEntersAluminum) {
      fEventAction->AddPhononFluxIntoAluminum(
          +weightedEnergy,
          currentAluminumChannel);
    } else if (phononLeavesAluminum) {
      fEventAction->AddPhononFluxIntoAluminum(
          -weightedEnergy,
          previousAluminumChannel);
    }


    // EventAction uses track IDs to count only the first qualifying Al-to-W crossing for each QP track
    if (qpEntersTungsten) {
      fEventAction
          ->AddQuasiparticleEnergyEnteringTungsten(
              track->GetTrackID(),
              weightedEnergy,
              tungstenChannel);
    }


    // record the weighted incoming phonon energy whenever superconducting pair breaking occurs
    if (processName == "scPairBreaking") {
      fEventAction->AddPairBreakingEnergy(
          track->GetTrackID(),
          weightedEnergy,
          currentAluminumChannel);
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

  // always retain the final or otherwise non-active point
  const G4bool isFinalStep =
      trackStatus != fAlive;

  // geometry-boundary steps are only written when writeBoundarySteps is enabled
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
      || (isBoundaryStep && fWriteBoundarySteps)
      || phononEntersAluminum
      || qpEntersTungsten
      || kaplanAbsorption
      || bondPadAbsorption       // BOND PADS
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

  const G4int preStepChannel =
      ChannelFromVolumeName(preStepVolume);

  G4int postStepChannel =
      ChannelFromVolumeName(postStepVolume);

  // TES copy numbers provide an unambiguous channel even if a downstream
  // geometry version changes the physical-volume naming convention.
  if (postSP->GetPhysicalVolume()
      && postStepVolume.find("TungstenTES") != std::string::npos) {
    const G4int copyNumberChannel = ChannelFromTESCopyNumber(
        postSP->GetPhysicalVolume()->GetCopyNo());
    if (copyNumberChannel != invalidChannel) {
      postStepChannel = copyNumberChannel;
    }
  }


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
      << ChannelLabel(preStepChannel) << ','
      << ChannelLabel(postStepChannel) << ','
      << track->GetTrackStatus()
      << '\n';
}