// ----------------------------------------------------------------------------
// nexus | GeometryExportRunAction.cc
//
// Export the fully constructed Geant4 world geometry to GDML at the start of a run.
// ----------------------------------------------------------------------------

#include "GeometryExportRunAction.h"
#include "FactoryBase.h"

#include <G4Exception.hh>
#include <G4GDMLParser.hh>
#include <G4GenericMessenger.hh>
#include <G4Navigator.hh>
#include <G4TransportationManager.hh>
#include <G4VPhysicalVolume.hh>

using namespace nexus;

REGISTER_CLASS(GeometryExportRunAction, G4UserRunAction)

GeometryExportRunAction::GeometryExportRunAction():
  G4UserRunAction(),
  msg_(new G4GenericMessenger(this, "/Actions/GeometryExport/",
                             "GDML geometry export control")),
  output_file_("KingCRAB.gdml")
{
  msg_->DeclareProperty("output_file", output_file_,
                        "Path of the GDML file to write");
}


GeometryExportRunAction::~GeometryExportRunAction()
{
  delete msg_;
}


void GeometryExportRunAction::BeginOfRunAction(const G4Run*)
{
  if (!IsMaster()) return;

  auto* navigator =
    G4TransportationManager::GetTransportationManager()
      ->GetNavigatorForTracking();
  auto* world = navigator ? navigator->GetWorldVolume() : nullptr;

  if (!world) {
    G4Exception("[GeometryExportRunAction]",
                "BeginOfRunAction()",
                FatalException,
                "Unable to obtain the Geant4 world volume for GDML export.");
    return;
  }

  G4cout << "### Writing GDML geometry to " << output_file_ << G4endl;

  G4GDMLParser parser;
  parser.Write(output_file_, world->GetLogicalVolume(), true);

  G4cout << "### GDML geometry export complete." << G4endl;
}
