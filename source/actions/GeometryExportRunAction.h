// ----------------------------------------------------------------------------
// nexus | GeometryExportRunAction.h
//
// Export the fully constructed Geant4 world geometry to GDML at the start of a run.
// ----------------------------------------------------------------------------

#ifndef GEOMETRY_EXPORT_RUN_ACTION_H
#define GEOMETRY_EXPORT_RUN_ACTION_H

#include <G4String.hh>
#include <G4UserRunAction.hh>

class G4GenericMessenger;
class G4Run;

namespace nexus {

class GeometryExportRunAction: public G4UserRunAction
{
public:
  GeometryExportRunAction();
  ~GeometryExportRunAction() override;

  void BeginOfRunAction(const G4Run*) override;

private:
  G4GenericMessenger* msg_;
  G4String output_file_;
};

} // namespace nexus

#endif
