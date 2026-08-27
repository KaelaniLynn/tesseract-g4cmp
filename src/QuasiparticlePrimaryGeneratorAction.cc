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
#include "G4Event.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

QuasiparticlePrimaryGeneratorAction::QuasiparticlePrimaryGeneratorAction() = default;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


QuasiparticlePrimaryGeneratorAction::~QuasiparticlePrimaryGeneratorAction() = default;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

 
void QuasiparticlePrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent) {
  const G4double recoilEnergy = 3.0 * eV;
  const G4double siliconZ = 14.0;
  const G4double siliconA = 28.085;
  const G4ThreeVector recoilPosition(0.0, 0.0, 0.0);

  G4CMPEnergyPartition partition(recoilPosition);
  partition.UseDownsampling(false);
  partition.FillSummary(false);
  partition.NuclearRecoil(recoilEnergy, siliconZ, siliconA);
  partition.GetPrimaries(anEvent, recoilPosition, 0.0);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

