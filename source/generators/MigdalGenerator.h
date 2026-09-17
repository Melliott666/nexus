#ifndef MIGDAL_GENERATOR_H
#define MIGDAL_GENERATOR_H

#include <G4VPrimaryGenerator.hh>
#include <globals.hh>

class G4Event;
class G4GenericMessenger;

namespace nexus {

class GeometryBase;

class MigdalGenerator : public G4VPrimaryGenerator
{
public:
  MigdalGenerator();
  ~MigdalGenerator() override;

  void GeneratePrimaryVertex(G4Event* event) override;

private:
  G4GenericMessenger* msg_;
  const GeometryBase* geom_;

  G4String region_;
  G4int xenon_mass_number_;
  G4double recoil_charge_;
  G4double recoil_energy_;
  G4double electron_energy_;
};

} // namespace nexus

#endif
