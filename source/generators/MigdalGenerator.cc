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
#include <G4ios.hh>

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>


using namespace nexus;

REGISTER_CLASS(MigdalGenerator, G4VPrimaryGenerator)


namespace {

std::vector<std::string> SplitCsvLine(const std::string& line)
{
  std::vector<std::string> fields;
  std::stringstream stream(line);
  std::string field;

  while (std::getline(stream, field, ',')) {
    fields.push_back(field);
  }

  return fields;
}

} // anonymous namespace


MigdalGenerator::MigdalGenerator():
  G4VPrimaryGenerator(),
  msg_(nullptr),
  geom_(nullptr),
  region_("AD_HOC"),
  xenon_mass_number_(131),
  recoil_charge_(1.),
  sample_file_(
    "data/migdal/migdal-xe131-conditional-samples.csv"),
  include_binding_energy_(true),
  next_sample_(0),
  samples_loaded_(false)
{
  msg_ = new G4GenericMessenger(
    this,
    "/Generator/Migdal/",
    "Controls for the conditional Migdal event generator.");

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

  msg_->DeclareProperty(
    "sample_file",
    sample_file_,
    "CSV file containing conditional Migdal samples.");

  msg_->DeclareProperty(
    "include_binding_energy",
    include_binding_energy_,
    "Add the shell binding energy to the transported electron energy.");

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


void MigdalGenerator::LoadSamples()
{
  std::ifstream input(sample_file_);

  if (!input.is_open()) {
    G4cerr
      << "[MigdalGenerator] Unable to open sample file: "
      << sample_file_
      << G4endl;

    G4Exception(
      "[MigdalGenerator]",
      "LoadSamples()",
      FatalException,
      "Unable to open the conditional Migdal sample file.");
  }

  samples_.clear();
  next_sample_ = 0;

  std::string line;

  // Discard the CSV column header.
  if (!std::getline(input, line)) {
    G4Exception(
      "[MigdalGenerator]",
      "LoadSamples()",
      FatalException,
      "The conditional Migdal sample file is empty.");
  }

  G4long line_number = 1;

  while (std::getline(input, line)) {
    ++line_number;

    if (line.empty()) {
      continue;
    }

    // Remove a possible Windows carriage return.
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }

    const auto fields = SplitCsvLine(line);

    if (fields.size() != 7) {
      G4cerr
        << "[MigdalGenerator] Invalid CSV row at line "
        << line_number
        << ": expected 7 columns but found "
        << fields.size()
        << G4endl;

      G4Exception(
        "[MigdalGenerator]",
        "LoadSamples()",
        FatalException,
        "Invalid conditional Migdal CSV row.");
    }

    try {
      MigdalSample sample;

      sample.event_id =
        static_cast<G4long>(std::stol(fields.at(0)));

      sample.recoil_energy =
        std::stod(fields.at(1)) * keV;

      sample.recoil_velocity =
        std::stod(fields.at(2));

      sample.orbital =
        fields.at(3);

      sample.binding_energy =
        std::stod(fields.at(4)) * keV;

      sample.electron_kinetic_energy =
        std::stod(fields.at(5)) * keV;

      sample.electronic_energy =
        std::stod(fields.at(6)) * keV;

      if (sample.recoil_energy <= 0.) {
        throw std::runtime_error(
          "The recoil energy must be positive.");
      }

      if (sample.electron_kinetic_energy <= 0.) {
        throw std::runtime_error(
          "The electron energy must be positive.");
      }

      samples_.push_back(sample);
    }
    catch (const std::exception& error) {
      G4cerr
        << "[MigdalGenerator] Invalid value at CSV line "
        << line_number
        << ": "
        << error.what()
        << G4endl;

      G4Exception(
        "[MigdalGenerator]",
        "LoadSamples()",
        FatalException,
        "Unable to parse conditional Migdal sample.");
    }
  }

  if (samples_.empty()) {
    G4Exception(
      "[MigdalGenerator]",
      "LoadSamples()",
      FatalException,
      "No conditional Migdal samples were loaded.");
  }

  samples_loaded_ = true;

  G4cout
    << "[MigdalGenerator] Loaded "
    << samples_.size()
    << " conditional samples from "
    << sample_file_
    << G4endl;

  if (include_binding_energy_) {
    G4cout
      << "[MigdalGenerator] Detector-level approximation enabled: "
      << "electron kinetic energy plus shell binding energy will be "
      << "transported as one electron."
      << G4endl;
  }
  else {
    G4cout
      << "[MigdalGenerator] Only the emitted-electron kinetic energy "
      << "will be transported."
      << G4endl;
  }
}


void MigdalGenerator::GeneratePrimaryVertex(G4Event* event)
{
  if (!samples_loaded_) {
    LoadSamples();
  }

  if (xenon_mass_number_ < 124 ||
      xenon_mass_number_ > 136) {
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

  const auto& sample =
    samples_.at(next_sample_ % samples_.size());

  ++next_sample_;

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

  const G4double transported_electron_energy =
    include_binding_energy_
      ? sample.electronic_energy
      : sample.electron_kinetic_energy;

  const G4ThreeVector position =
    geom_->GenerateVertex(region_);

  auto* vertex =
    new G4PrimaryVertex(position, 0.);

  auto* recoil =
    new G4PrimaryParticle(ion_definition);

  recoil->SetCharge(recoil_charge_ * eplus);
  recoil->SetKineticEnergy(sample.recoil_energy);
  recoil->SetMomentumDirection(G4RandomDirection());

  auto* electron =
    new G4PrimaryParticle(G4Electron::Definition());

  electron->SetKineticEnergy(
    transported_electron_energy);

  electron->SetMomentumDirection(
    G4RandomDirection());

  vertex->SetPrimary(recoil);
  vertex->SetPrimary(electron);

  event->AddPrimaryVertex(vertex);
}
