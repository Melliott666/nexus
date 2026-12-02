// ----------------------------------------------------------------------------
// nexus | KingCRAB.h
//
// Geometry of the King CRAB detector
//
// The NEXT Collaboration
// ----------------------------------------------------------------------------

#ifndef NEXUS_KINGCRAB_H
#define NEXUS_KINGCRAB_H

#include "GeometryBase.h"

class G4GenericMessenger;

namespace nexus {

  class BoxPointSampler;
  class CylinderPointSampler;

  class KingCRAB: public GeometryBase
  {
  public:
    /// Constructor
    KingCRAB();

    /// Destructor
    ~KingCRAB();

    virtual void Construct();
    virtual G4ThreeVector GenerateVertex(const G4String& region) const;

  private:
    /// Messenger for the definition of control commands
    G4GenericMessenger* msg_;

    // Global geometry controls
    G4double Lab_size;
    G4double gas_pressure_;
    G4double max_step_size_;
    G4String gastype_;
    G4double sc_yield_;
    G4ThreeVector specific_vertex_;
    G4bool direct_light_search_;
    G4bool window_;   // [local 2026-11-23] CaF2 viewport window on/off

    // Active/drift field controls
    G4bool drift_field_on_;
    G4double drift_v_;
    G4double drift_e_lifetime_;

    // EL field controls
    G4bool el_field_on_;
    G4double el_field_int_;
    G4double EL_drift_v_;

    // Vertex generators
    CylinderPointSampler* anode_gen_;
    CylinderPointSampler* cathode_gen_;
    CylinderPointSampler* active_volume_gen_;
    BoxPointSampler* practice_track_;
    G4bool fix_touching_volumes_; // [local 2026-11-10] steel envelope + ring gaps, see KingCRAB.cc
    G4bool wall_reflections_;     // [local 2026-12-01] steel/copper reflective tables (false = NoRef, as on Morgan's KingCRAB branch)
    G4bool mesh_t90_;             // [local 2026-12-01] effective 90%-transmission meshes (false = steel hex meshes, as on KingCRAB)
    G4bool ii_pc_surface_;        // [local 2026-12-01] ideal absorbing skin on II_PHOTOCATHODE_SCORE (false = none, as on KingCRAB)
    G4double needle_length_, needle_radius_, needle_phi_; G4int needle_ring_; // [local 2026-11-10] calibration needle rod
    G4bool el_region_sd_; // [local 2026-11-10] record ionization (energy deposits) in EL gap + EL meshes
    G4double metal_vuv_refl_; // [local 2026-11-12] flat steel+copper VUV reflectivity override (-1 = off)
    CylinderPointSampler* needle_tip_; // [local 2026-11-10] vertex at the needle tip (region NEEDLE_TIP)

    void ConstructLab();
    void PlaceVolumes();
    void AssignVisuals();
    void PrintParam();
  };

} // namespace nexus

#endif // NEXUS_KINGCRAB_H
