/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file exoticphysics/quasiparticle/src/QuasiparticlePrimaryGeneratorAction.cc
/// \brief Implementation of the QuasiparticlePrimaryGeneratorAction class
//
// $Id: e75f788b103aef810361fad30f75077829192c13 $
//
// 20140519  Allow the user to specify phonon type by name in macro; if
//	     "geantino" is set, use random generator to select.

#include "QuasiparticlePrimaryGeneratorAction.hh"
#include "G4CMPEnergyPartition.hh"
#include "G4CMPBogoliubovQP.hh"      
#include "G4Event.hh"
#include "G4GenericMessenger.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4RandomDirection.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "Randomize.hh"

namespace {

// Silicon target nucleus for the nuclear-recoil partition
constexpr G4double kSiliconZ = 14.0;
constexpr G4double kSiliconA = 28.085;

}  // namespace


QuasiparticlePrimaryGeneratorAction::
    QuasiparticlePrimaryGeneratorAction()
    : fSourceMode("recoil"),
      fRecoilEnergy(3.0 * eV),
      fRecoilPosition(0.0, 0.0, 0.0),
      fRandomizePosition(false),
      fSamplingHalfExtent(4990.0 * um, 4990.0 * um, 490.0 * um),
      fQPEnergy(3.0e-4 * eV),
      fQPCount(1),
      fMessenger(nullptr) {

  fMessenger = new G4GenericMessenger(
      this,
      "/tesseract/source/",
      "TESSERACT recoil source control");

  // Source mode selector
  // In "qp" mode the energy partition is bypassed entirely and quasiparticles are placed directly at the source position, which must lie inside one of the aluminium fins
  auto& modeCommand =
      fMessenger->DeclareProperty(
          "mode",
          fSourceMode,
          "Primary source: 'recoil' (energy partition) or 'qp' (direct QP)");

  modeCommand.SetParameterName("mode", false);
  modeCommand.SetStates(G4State_Idle);

  // Recoil vertex in world coordinates
  auto& positionCommand =
      fMessenger->DeclarePropertyWithUnit(
          "position",
          "um",
          fRecoilPosition,
          "Fixed recoil vertex position in world coordinates");

  positionCommand.SetStates(G4State_Idle);

  auto& energyCommand =
      fMessenger->DeclarePropertyWithUnit(
          "energy",
          "eV",
          fRecoilEnergy,
          "Nuclear recoil energy");

  energyCommand.SetParameterName("energy", false);
  energyCommand.SetStates(G4State_Idle);

  // Uniform volume sampling, appropriate for a bulk process
  // Surface or collimated sources would need a different distribution
  auto& randomizeCommand =
      fMessenger->DeclareProperty(
          "randomize",
          fRandomizePosition,
          "Sample a uniform random recoil vertex inside the substrate");

  randomizeCommand.SetParameterName("randomize", false);
  randomizeCommand.SetStates(G4State_Idle);

  // Defaults sit 10 um inside each substrate face
  // Sampling flush with a face risks landing on a geometry boundary, where the lattice lookup is ambiguous and the top surface coincides with the Si-Al interface
  auto& extentCommand =
      fMessenger->DeclarePropertyWithUnit(
          "samplingHalfExtent",
          "um",
          fSamplingHalfExtent,
          "Half-extents of the uniform sampling box, centred on the origin");

  extentCommand.SetStates(G4State_Idle);

  // QP-mode controls.  Delta_Al = 176 ueV, so the default 300 ueV sits comfortably above the gap and is representative of a QP produced by a pair-breaking phonon of a few meV
  auto& qpEnergyCommand =
      fMessenger->DeclarePropertyWithUnit(
          "qpEnergy",
          "eV",
          fQPEnergy,
          "Kinetic energy per quasiparticle in qp mode");

  qpEnergyCommand.SetParameterName("qpEnergy", false);
  qpEnergyCommand.SetStates(G4State_Idle);

  auto& qpCountCommand =
      fMessenger->DeclareProperty(
          "qpCount",
          fQPCount,
          "Number of quasiparticles per event in qp mode");

  qpCountCommand.SetParameterName("qpCount", false);
  qpCountCommand.SetStates(G4State_Idle);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


QuasiparticlePrimaryGeneratorAction::
    ~QuasiparticlePrimaryGeneratorAction() {
  delete fMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


void QuasiparticlePrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent) {
  if (fSourceMode == "qp") {
    GenerateQPPrimaries(anEvent);
  } else {
    GenerateRecoilPrimaries(anEvent);
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


void QuasiparticlePrimaryGeneratorAction::GenerateRecoilPrimaries(
    G4Event* anEvent) {
  G4ThreeVector vertex = fRecoilPosition;

  if (fRandomizePosition) {
    vertex.set(
        fSamplingHalfExtent.x() * (2.0 * G4UniformRand() - 1.0),
        fSamplingHalfExtent.y() * (2.0 * G4UniformRand() - 1.0),
        fSamplingHalfExtent.z() * (2.0 * G4UniformRand() - 1.0));
  }

  // The partition object is constructed per event so that a mid-run change of source position, or a freshly sampled random vertex, takes effect immediately
  G4CMPEnergyPartition partition(vertex);

  partition.UseDownsampling(false);
  partition.FillSummary(false);
  partition.NuclearRecoil(fRecoilEnergy, kSiliconZ, kSiliconA);
  partition.GetPrimaries(anEvent, vertex, 0.0);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


void QuasiparticlePrimaryGeneratorAction::GenerateQPPrimaries(
    G4Event* anEvent) {
  // No randomization in qp mode: the whole point is a controlled birth point at a known distance from the W collection boundary
  // The position must be inside an Al fin, e.g. (-100, 0, 500.3) um puts a QP roughly 70 um from the left W arc edge
  auto* vertex = new G4PrimaryVertex(fRecoilPosition, 0.0);

  for (G4int i = 0; i < fQPCount; ++i) {
    auto* qp = new G4PrimaryParticle(
        G4CMPBogoliubovQP::Definition());      

    // QP transport is diffusive, so the initial direction is washed out within a step or two; isotropic is the honest choice
    qp->SetMomentumDirection(G4RandomDirection());
    qp->SetKineticEnergy(fQPEnergy);

    vertex->SetPrimary(qp);
  }

  anEvent->AddPrimaryVertex(vertex);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....