#ifndef MIGDAL_GENERATOR_H
#define MIGDAL_GENERATOR_H

#include <G4VPrimaryGenerator.hh>
#include <globals.hh>

#include <cstddef>
#include <vector>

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
  struct MigdalSample
  {
    G4long event_id;
    G4double recoil_energy;
    G4double recoil_velocity;
    G4String orbital;
    G4double binding_energy;
    G4double electron_kinetic_energy;
    G4double electronic_energy;
  };

  void LoadSamples();

private:
  G4GenericMessenger* msg_;
  const GeometryBase* geom_;

  G4String region_;
  G4int xenon_mass_number_;
  G4double recoil_charge_;

  G4String sample_file_;
  G4bool include_binding_energy_;

  std::vector<MigdalSample> samples_;
  std::size_t next_sample_;
  G4bool samples_loaded_;
};

} // namespace nexus

#endif
