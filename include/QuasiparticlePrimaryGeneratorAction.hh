/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file exoticphysics/quasiparticle/include/QuasiparticlePrimaryGeneratorAction.hh
/// \brief Definition of the QuasiparticlePrimaryGeneratorAction class
//
// $Id: e75f788b103aef810361fad30f75077829192c13 $

#ifndef QuasiparticlePrimaryGeneratorAction_hh
#define QuasiparticlePrimaryGeneratorAction_hh 1

#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"

class G4Event;
class G4GenericMessenger;

class QuasiparticlePrimaryGeneratorAction
    : public G4VUserPrimaryGeneratorAction {
 public:
  QuasiparticlePrimaryGeneratorAction();

  ~QuasiparticlePrimaryGeneratorAction() override;

  void GeneratePrimaries(G4Event* anEvent) override;

 private:
  // build primaries from a nuclear recoil via G4CMPEnergyPartition
  void GenerateRecoilPrimaries(G4Event* anEvent);

  // build primaries as bare quasiparticles placed directly in the Al film
  // used to validate QP transport and Al/W collection in isolation, with no phonon cascade or Si/Al transmission upstream
  void GenerateQPPrimaries(G4Event* anEvent);

  // source mode: "recoil" (default) or "qp"
  G4String fSourceMode;

  // nuclear recoil energy, set with /tesseract/source/energy
  G4double fRecoilEnergy;

  // fixed recoil vertex in world coordinates, set witH /tesseract/source/position
  // used when randomization is off
  G4ThreeVector fRecoilPosition;

  // when true, a fresh vertex is sampled uniformly for every event
  G4bool fRandomizePosition;

  // half-extents of the uniform sampling box, centred on the origin
  // kept inside the substrate faces so that G4CMPEnergyPartition always finds a lattice at the sampled point
  G4ThreeVector fSamplingHalfExtent;

  // QP-mode parameters
  // energy is per quasiparticle; it must exceed Delta_Al = 176 ueV or the QP cannot propagate
  G4double fQPEnergy;
  G4int fQPCount;

  G4GenericMessenger* fMessenger;
};

#endif