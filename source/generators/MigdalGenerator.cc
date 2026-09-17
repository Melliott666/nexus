#include "MigdalGenerator.h"

#include "DetectorConstruction.h"
#include "FactoryBase.h"
#include "GeometryBase.h"

#include <G4Electron.hh>
#include <G4Event.hh>
#include <G4GenericMessenger.hh>
#include <G4IonTable.hh>
#include <G4PhysicalConstants.hh>
#include <G4PrimaryParticle.hh>
#include <G4PrimaryVertex.hh>
#include <G4RandomDirection.hh>
#include <G4RunManager.hh>
#include <G4SystemOfUnits.hh>

using namespace nexus;

REGISTER_CLASS(MigdalGenerator, G4VPrimaryGenerator)


MigdalGenerator::MigdalGenerator():
  G4VPrimaryGenerator(),
  msg_(nullptr),
  geom_(nullptr),
  region_("AD_HOC"),
  xenon_mass_number_(131),
  recoil_charge_(1.),
  recoil_energy_(25. * keV),
  electron_energy_(5. * keV)
{
  msg_ = new G4GenericMessenger(
    this,
    "/Generator/Migdal/",
    "Controls for the preliminary Migdal event generator.");

  msg_->DeclareProperty(
    "region",
    region_,
    "Geometry region containing the shared event vertex.");

  msg_->DeclareProperty(
    "xenon_mass_number",
    xenon_mass_number_,
    "Mass number of the recoiling xenon isotope.");

  msg_->DeclareProperty(
    "recoil_charge",
    recoil_charge_,
    "Residual xenon-ion charge in units of elementary charge.");

  msg_->DeclarePropertyWithUnit(
    "recoil_energy",
    "keV",
    recoil_energy_,
    "Kinetic energy of the xenon nuclear recoil.");

  msg_->DeclarePropertyWithUnit(
    "electron_energy",
    "keV",
    electron_energy_,
    "Kinetic energy of the Migdal electron.");

  const auto* detector =
    dynamic_cast<const DetectorConstruction*>(
      G4RunManager::GetRunManager()->GetUserDetectorConstruction());

  if (!detector) {
    G4Exception(
      "[MigdalGenerator]",
      "MigdalGenerator()",
      FatalException,
      "Unable to access the detector construction.");
  }

  geom_ = detector->GetGeometry();
}


MigdalGenerator::~MigdalGenerator()
{
  delete msg_;
}


void MigdalGenerator::GeneratePrimaryVertex(G4Event* event)
{
  if (xenon_mass_number_ < 124 || xenon_mass_number_ > 136) {
    G4Exception(
      "[MigdalGenerator]",
      "GeneratePrimaryVertex()",
      FatalException,
      "The xenon mass number must be between 124 and 136.");
  }

  if (recoil_charge_ < 0. || recoil_charge_ > 54.) {
    G4Exception(
      "[MigdalGenerator]",
      "GeneratePrimaryVertex()",
      FatalException,
      "The xenon recoil charge must be between 0 and 54.");
  }

  if (recoil_energy_ <= 0. || electron_energy_ <= 0.) {
    G4Exception(
      "[MigdalGenerator]",
      "GeneratePrimaryVertex()",
      FatalException,
      "The recoil and electron energies must be positive.");
  }

  auto* ion_definition =
    G4IonTable::GetIonTable()->GetIon(
      54,
      xenon_mass_number_,
      0.);

  if (!ion_definition) {
    G4Exception(
      "[MigdalGenerator]",
      "GeneratePrimaryVertex()",
      FatalException,
      "Unable to create the requested xenon isotope.");
  }

  const G4ThreeVector position =
    geom_->GenerateVertex(region_);

  auto* vertex =
    new G4PrimaryVertex(position, 0.);

  auto* recoil =
    new G4PrimaryParticle(ion_definition);

  recoil->SetCharge(recoil_charge_ * eplus);
  recoil->SetKineticEnergy(recoil_energy_);
  recoil->SetMomentumDirection(G4RandomDirection());

  auto* electron =
    new G4PrimaryParticle(G4Electron::Definition());

  electron->SetKineticEnergy(electron_energy_);
  electron->SetMomentumDirection(G4RandomDirection());

  vertex->SetPrimary(recoil);
  vertex->SetPrimary(electron);

  event->AddPrimaryVertex(vertex);
}
