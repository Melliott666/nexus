// ----------------------------------------------------------------------------
// nexus | KingCRAB.cc
//
// Geometry of the King CRAB detector
//
// The NEXT Collaboration
// ----------------------------------------------------------------------------

#include "KingCRAB.h"

// Nexus geometry/utilities
#include "BoxPointSampler.h"
#include "CylinderPointSampler.h"
#include "FactoryBase.h"
#include "HexagonMeshTools.h"
#include "Visibilities.h"

// Nexus materials/optics/physics
#include "MaterialsList.h"
#include "OpticalMaterialProperties.h"
#include "ArgonGasProperties.h"
#include "UniformElectricDriftField.h"
#include "XenonProperties.h"

// Nexus sensitive detectors
#include "IonizationSD.h"
#include "SensorSD.h"

// Geant4 solids
#include <G4Box.hh>
#include <G4ExtrudedSolid.hh>
#include <G4IntersectionSolid.hh>
#include <G4Sphere.hh>
#include <G4SubtractionSolid.hh>
#include <G4Tubs.hh>
#include <G4UnionSolid.hh>

// Geant4 geometry/volumes
#include <G4LogicalVolume.hh>
#include <G4PVParameterised.hh>
#include <G4PVPlacement.hh>
#include <G4PVReplica.hh>
#include <G4Region.hh>

// Geant4 stores/managers
#include <G4LogicalVolumeStore.hh>
#include <G4NistManager.hh>
#include <G4PhysicalVolumeStore.hh>
#include <G4SDManager.hh>

// Geant4 UI/misc
#include <G4GenericMessenger.hh>
#include <G4UnitsTable.hh>
#include <G4UserLimits.hh>
#include <G4VisAttributes.hh>
#include <Randomize.hh>

// Geant4 optical surfaces
#include <G4LogicalBorderSurface.hh>
#include <G4LogicalSkinSurface.hh>
#include <G4LogicalBorderSurface.hh>
#include <G4OpticalSurface.hh>

// CLHEP
#include <CLHEP/Units/PhysicalConstants.h>
#include <CLHEP/Units/SystemOfUnits.h>

#include <cmath>
#include <vector>


namespace nexus {
    using namespace CLHEP;
    REGISTER_CLASS(KingCRAB, GeometryBase)

    KingCRAB::KingCRAB():
        GeometryBase(),
        msg_(nullptr),
        Lab_size(550. * m),
        gas_pressure_(1. * bar),
        max_step_size_(0.1 * mm),
        gastype_("xenon"),
        sc_yield_(25510. / MeV),
        specific_vertex_(0., 0., 0.),
        direct_light_search_(false),
        window_(false),
        drift_field_on_(true),
        drift_v_(1.0 * mm/microsecond),
        drift_e_lifetime_(100. * ms),
        el_field_on_(true),
        el_field_int_(0.0 * kilovolt/cm),
        EL_drift_v_(2.5 * mm/microsecond),
        anode_gen_(nullptr),
        cathode_gen_(nullptr),
        active_volume_gen_(nullptr),
        practice_track_(nullptr),
        // [local 2026-11-16] geometry is fixed in code, not set from macros:
        // [local 2026-12-01] defaults match Morgan's KingCRAB branch (776a56e5); the Jaden-branch
        // variants of each item can be switched back on from macros.
        fix_touching_volumes_(false), wall_reflections_(false), mesh_t90_(false), ii_pc_surface_(false),
        // calibration needle: 127.0 mm long (5 in), 0.7 mm diameter, on field-ring index 16 (17th ring), azimuth 0
        needle_length_(127.0*mm), needle_radius_(0.35*mm), needle_phi_(0.*deg), needle_ring_(16),
        el_region_sd_(false),
        metal_vuv_refl_(-1.),
        needle_tip_(nullptr)

    {

        /// Define new categories
        new G4UnitDefinition("kilovolt/cm","kV/cm","Electric field", kilovolt/cm);
        new G4UnitDefinition("volt/cm","V/cm","Electric field", volt/cm);
        new G4UnitDefinition("mm/sqrt(cm)","mm/sqrt(cm)","Diffusion", mm/sqrt(cm));
        new G4UnitDefinition("mm/microsecond","mm/microsecond","drift velocity", mm/microsecond);
        new G4UnitDefinition("1/MeV", "1/MeV", "1/Energy", 1/MeV);

        msg_ = new G4GenericMessenger(this, "/Geometry/KingCRAB/","Control commands of geometry of KingCRAB TPC");
        G4GenericMessenger::Command&  Pressure_cmd =msg_->DeclarePropertyWithUnit("gas_pressure","bar",gas_pressure_,"Pressure of Gas");
        Pressure_cmd.SetParameterName("XenonPressure", false);

        G4GenericMessenger::Command&  step_size_cmd =msg_->DeclarePropertyWithUnit("max_step_size","mm",max_step_size_,"The maximum step size");
        step_size_cmd .SetParameterName("max_step_size", false);

        msg_->DeclareProperty("gastype", gastype_, "The GAS to use in the detector");

        G4GenericMessenger::Command& sc_yield_cmd =
            msg_->DeclareProperty("sc_yield", sc_yield_,
                                  "Set the primary scintillation yield.");
        sc_yield_cmd.SetParameterName("sc_yield", true);
        sc_yield_cmd.SetUnitCategory("1/Energy");

        msg_->DeclarePropertyWithUnit("specific_vertex_", "mm",  specific_vertex_, "Set generation vertex.");

        msg_->DeclareProperty("window", window_,
                              "Local: install the CaF2 viewport window (6 mm thick, fills the end-cap detector hole).");

        msg_->DeclareProperty("direct_light_search", direct_light_search_,
                              "Remove the periscope optics and score direct light in the II while retaining its endcap.");

        msg_->DeclareProperty("fix_touching_volumes", fix_touching_volumes_, "Local: one steel envelope around GAS + 10 um EL-ring gaps (default false = separate touching steel parts, as on KingCRAB).");
        msg_->DeclareProperty("wall_reflections", wall_reflections_, "Local: steel/copper surfaces use the reflective Steel()/Copper() tables (default false = NoRef, as on KingCRAB).");
        msg_->DeclareProperty("mesh_t90", mesh_t90_, "Local: model meshes as thin 90%-transmission gas layers (default false = steel hex meshes, as on KingCRAB).");
        msg_->DeclareProperty("ii_photocathode_surface", ii_pc_surface_, "Local: ideal absorbing skin surface on II_PHOTOCATHODE_SCORE (default false, as on KingCRAB).");
        msg_->DeclareProperty("el_region_sd", el_region_sd_, "Local: also record ionization hits in the EL gap and EL meshes.");
        msg_->DeclareProperty("metal_vuv_reflectivity", metal_vuv_refl_, "Local: if >= 0, steel and copper use the reflective tables with a flat reflectivity for lambda <= 200 nm (implies wall_reflections). Default -1 = off.");

        msg_->DeclareProperty("drift_field_on", drift_field_on_, "Turn drift field on/off.");

        G4GenericMessenger::Command& drift_v_cmd =msg_->DeclareProperty("drift_v", drift_v_,"The active region drift velocity.");
        drift_v_cmd.SetParameterName("drift_v", true);
        drift_v_cmd.SetRange("drift_v>=0.");

        G4GenericMessenger::Command& drift_lifetime_cmd =msg_->DeclareProperty("drift_e_lifetime", drift_e_lifetime_,"The electron lifetime in the drift region.");
        drift_lifetime_cmd.SetParameterName("drift_e_lifetime", true);
        drift_lifetime_cmd.SetUnitCategory("Time");

        msg_->DeclareProperty("el_field_on", el_field_on_, "Turn EL field on/off.");

        G4GenericMessenger::Command& el_field_cmd =msg_->DeclareProperty("EL_field_intensity", el_field_int_,"Electric field in the EL region.");
        el_field_cmd.SetUnitCategory("Electric field");
        el_field_cmd.SetParameterName("EL_field_intensity", true);
        el_field_cmd.SetRange("EL_field_intensity>=0.");

        G4GenericMessenger::Command& el_drift_cmd =msg_->DeclareProperty("EL_drift_v", EL_drift_v_,"The EL region drift velocity.");
        el_drift_cmd.SetParameterName("EL_drift_v", true);
        el_drift_cmd.SetRange("EL_drift_v>=0.");

    }


    KingCRAB::~KingCRAB()
    {
        delete msg_;
        delete anode_gen_;
        delete cathode_gen_;
        delete needle_tip_; // [local 2026-11-10]
        delete active_volume_gen_;
        delete practice_track_;
    }


    void KingCRAB::Construct(){

        // --------------------------
        // Materials
        // --------------------------
        G4Material *GAS;
        if (gastype_ == "xenon"){
            std::cout << "Using Xenon! "<< gas_pressure_/bar << " bar"  << std::endl;
            GAS = materials::GXeEnriched(gas_pressure_, 293. * kelvin);
            G4double e_lifetime  = 100*ms;
            GAS->SetMaterialPropertiesTable(opticalprops::GXe(gas_pressure_, 293*kelvin, sc_yield_, e_lifetime));
        }
        else if (gastype_ == "argon"){
            std::cout << "Using Argon! "<< gas_pressure_/bar << " bar"  << std::endl;
            GAS = materials::GAr(gas_pressure_, 293. * kelvin);
            G4double e_lifetime  = 100*ms;
            GAS->SetMaterialPropertiesTable(opticalprops::GAr(sc_yield_, e_lifetime));
        }
        else 
            std::cout << "Error in specified gas" << std::endl;
        
        G4Material *Steel=materials::Steel();
        Steel->SetMaterialPropertiesTable(new G4MaterialPropertiesTable());

        G4Material* Cu = G4NistManager::Instance()->FindOrBuildMaterial("G4_Cu");
        G4Material* PTFE = G4NistManager::Instance()->FindOrBuildMaterial("G4_POLYETHYLENE");


        // --------------------------
        // Optical Surfaces
        // --------------------------
        G4OpticalSurface* gas_steel_opsur = new G4OpticalSurface("GAS_STEEL_OPSURF", unified, ground, dielectric_metal);
        gas_steel_opsur->SetSigmaAlpha(0.0);
        // [local 2026-12-01] default NoRef as on KingCRAB; reflective tables only if wall_reflections or metal_vuv_reflectivity >= 0
        const G4bool reflective_walls = wall_reflections_ || metal_vuv_refl_ >= 0.;
        gas_steel_opsur->SetMaterialPropertiesTable(reflective_walls ? opticalprops::Steel() : opticalprops::NoRef());

        G4OpticalSurface* gas_copper_opsur = new G4OpticalSurface("GAS_COPPER_OPSURF", unified, ground, dielectric_metal);
        gas_copper_opsur->SetSigmaAlpha(0.0);
        gas_copper_opsur->SetMaterialPropertiesTable(reflective_walls ? opticalprops::Copper() : opticalprops::NoRef());
        G4cout << "[KingCRAB] steel/copper walls: " << (reflective_walls ? "reflective" : "NoRef (KingCRAB default)")
               << ", meshes: " << (mesh_t90_ ? "T90 effective" : "steel hex (KingCRAB default)")
               << ", touching-volume fix: " << (fix_touching_volumes_ ? "on" : "off (KingCRAB default)")
               << ", II photocathode surface: " << (ii_pc_surface_ ? "on" : "off (KingCRAB default)") << G4endl;

        // [local 2026-11-12] metal_vuv_reflectivity: override the steel AND copper reflectivity over the whole Xe
        // emission band (lambda <= 200 nm) with one flat value. Visible part of the tables, the 75% specular spike /
        // 25% Lambertian split and all other surfaces (mirrors, photocathode, poly) are unchanged. Default -1 = off.
        if (metal_vuv_refl_ >= 0.) {
            auto set_vuv = [](G4MaterialPropertiesTable* mpt, G4double R) {
                G4MaterialPropertyVector* v = mpt->GetProperty("REFLECTIVITY");
                const G4double e200 = h_Planck * c_light / (200. * nm);
                std::vector<G4double> e, r;
                for (std::size_t i = 0; i < v->GetVectorLength(); ++i)
                    if (v->Energy(i) < e200) { e.push_back(v->Energy(i)); r.push_back((*v)[i]); }
                const G4double emax = v->GetMaxEnergy();
                e.push_back(e200); r.push_back(R);
                e.push_back(emax); r.push_back(R);
                mpt->RemoveProperty("REFLECTIVITY");
                mpt->AddProperty("REFLECTIVITY", e, r);
            };
            set_vuv(gas_steel_opsur->GetMaterialPropertiesTable(),  metal_vuv_refl_);
            set_vuv(gas_copper_opsur->GetMaterialPropertiesTable(), metal_vuv_refl_);
            G4cout << "[KingCRAB] metal_vuv_reflectivity: steel and copper R = " << metal_vuv_refl_
                   << " for lambda <= 200 nm" << G4endl;
        }

        G4OpticalSurface* gas_poly_opsurf = new G4OpticalSurface("GAS_POLY_OPSURF", unified, ground, dielectric_dielectric, .01);
        gas_poly_opsurf->SetMaterialPropertiesTable(opticalprops::NoRef()); // No Reflections
        // gas_poly_opsurf->SetMaterialPropertiesTable(opticalprops::PTFE()); // With Reflections


        // --------------------------
        // Lab Space
        // --------------------------
        G4String lab_name="LAB";
        G4Box * lab_solid_volume = new G4Box(lab_name,Lab_size/2.,Lab_size/2.,Lab_size/2.);
        G4LogicalVolume * lab_logic_volume= new G4LogicalVolume(lab_solid_volume,G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR"),lab_name) ;
        auto labPhysical= new G4PVPlacement(0,G4ThreeVector(), lab_logic_volume, lab_logic_volume->GetName(), 0, false, 0, false);
    

        // --------------------------
        // Vessel, Flanges, Endcaps
        // --------------------------
        G4double vessel_OD      = 50.8*cm;
        G4double vessel_length  = 135.255*cm;
        G4double vessel_thickn  = 1.27*cm;

        G4double vessel_OR = vessel_OD/2.0;
        G4double vessel_IR = vessel_OR - vessel_thickn;

        G4double anode_pos = 13*cm; // Distance from anode-side vessel wall to EL center
        G4double z_shift   = vessel_length/2.0 - anode_pos; // Shifts so the center of the EL gap is z=0

        G4Tubs* vessel_solid = new G4Tubs("VESSEL", vessel_IR, vessel_OR, vessel_length/2.0, 0, twopi);
        G4LogicalVolume* vessel_logic = new G4LogicalVolume(vessel_solid, Steel, "VESSEL");
        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(0., 0., z_shift), vessel_logic, "VESSEL", lab_logic_volume, false, 0, true);
        new G4LogicalSkinSurface("GAS_VESSEL_OPSURF", vessel_logic, gas_steel_opsur);

        G4double flange_diam  = 71.12*cm;
        G4double flange_thick = 3.81*cm;

        G4Tubs* flange_solid = new G4Tubs("FLANGE_RING", vessel_IR, flange_diam/2.0, flange_thick/2.0, 0, twopi);
        G4LogicalVolume* flange_logic = new G4LogicalVolume(flange_solid, Steel, "FLANGE_RING");

        G4double z_vessel_plus_end  = z_shift + vessel_length/2.0;
        G4double z_vessel_minus_end = z_shift - vessel_length/2.0;

        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(0., 0., z_vessel_plus_end  + flange_thick/2.0), flange_logic, "FLANGE_RING_PLUS",  lab_logic_volume, false, 0, true);
        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(0., 0., z_vessel_minus_end - flange_thick/2.0), flange_logic, "FLANGE_RING_MINUS", lab_logic_volume, false, 1, true);
        new G4LogicalSkinSurface("GAS_FLANGE_OPSURF", flange_logic, gas_steel_opsur);

        G4double endcap_thick = 3.81*cm;

        G4double detector_hole_diam = 2.0*2.54*cm;
        G4double detector_hole_rad  = detector_hole_diam/2.0;
        G4double detector_hole_xpos = -8.255*cm;
        G4double detector_hole_ypos = 14.3002*cm;

        G4double gas_clearance = 0.1*mm;

        G4Tubs* endcap_solid = new G4Tubs("ENDCAP", 0., flange_diam/2.0, endcap_thick/2.0, 0, twopi);
        G4Tubs* detector_hole_solid = new G4Tubs("DETECTOR_ENDCAP_HOLE", 0., detector_hole_rad + gas_clearance, endcap_thick, 0, twopi);
        G4SubtractionSolid* endcap_plus_solid = new G4SubtractionSolid("ENDCAP_PLUS_WITH_HOLE", endcap_solid, detector_hole_solid, 0, G4ThreeVector(detector_hole_xpos, detector_hole_ypos, 0.));

        G4LogicalVolume* endcap_plus_logic  = new G4LogicalVolume(endcap_plus_solid, Steel, "ENDCAP_PLUS");
        G4LogicalVolume* endcap_minus_logic = new G4LogicalVolume(endcap_solid, Steel, "ENDCAP_MINUS");

        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(0., 0., z_vessel_plus_end + flange_thick + endcap_thick/2.0), endcap_plus_logic, "ENDCAP_PLUS", lab_logic_volume, false, 0, true);
        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(0., 0., z_vessel_minus_end - flange_thick - endcap_thick/2.0), endcap_minus_logic, "ENDCAP_MINUS", lab_logic_volume, false, 1, true);

        new G4LogicalSkinSurface("GAS_ENDCAP_PLUS_OPSURF",  endcap_plus_logic,  gas_steel_opsur);
        new G4LogicalSkinSurface("GAS_ENDCAP_MINUS_OPSURF", endcap_minus_logic, gas_steel_opsur);


        // --------------------------
        // Image Intensifier Region Parameters
        // --------------------------
        G4double II_OD     = 10.0*2.54*cm;
        G4double II_OR     = II_OD/2.0;
        G4double II_thickn = vessel_thickn;
        G4double II_IR     = II_OR - II_thickn;

        G4double II_length = 10.0*2.54*cm;
        G4double II_xpos   = detector_hole_xpos;
        G4double II_ypos   = detector_hole_ypos;

        G4double z_cathode_endcap_outer = z_vessel_plus_end + flange_thick + endcap_thick;
        G4double II_zpos = z_cathode_endcap_outer + II_length/2.0;


        // --------------------------
        // Gas Volume
        // --------------------------
        G4Tubs* gas_main_solid = new G4Tubs("GAS_MAIN", 0, vessel_IR, vessel_length/2.0 + flange_thick, 0, twopi);
        G4Tubs* detector_hole_gas_solid = new G4Tubs("DETECTOR_ENDCAP_HOLE_GAS_SOLID", 0., detector_hole_rad, endcap_thick/2.0 + gas_clearance, 0, twopi);

        G4double detector_hole_gas_zpos = z_vessel_plus_end + flange_thick + endcap_thick/2.0 - z_shift;

        G4UnionSolid* gas_plus_hole_solid = new G4UnionSolid("GAS_PLUS_DETECTOR_HOLE", gas_main_solid, detector_hole_gas_solid, 0, G4ThreeVector(detector_hole_xpos, detector_hole_ypos, detector_hole_gas_zpos));

        // Keep the II gas boundary, endcap, and window geometry unchanged in
        // direct-light mode. That mode removes only the periscope optics and
        // adds a virtual photon-scoring plane inside the existing gas volume.
        G4double II_gas_length = II_length;
        G4Tubs* II_gas_solid =
            new G4Tubs("II_REGION_GAS_SOLID", 0., II_IR,
                       II_gas_length/2.0, 0, twopi);
        G4double II_gas_zpos = II_zpos - z_shift;

        G4UnionSolid* gas_solid = new G4UnionSolid("GAS", gas_plus_hole_solid, II_gas_solid, 0, G4ThreeVector(II_xpos, II_ypos, II_gas_zpos));

        G4LogicalVolume* gas_logic = new G4LogicalVolume(gas_solid, GAS, "GAS");

        // [local 2026-11-23] CaF2 viewport window in the end-cap detector hole (between mirror 2 and lens 2).
        // Hard-coded size: 6 mm thick, fills the 2-inch hole (10 um radial clearance), centred in the hole.
        // Installed only when /Geometry/KingCRAB/window true.
        if (window_) {
            G4double window_thick = 6.*mm;
            G4double window_rad   = detector_hole_rad - 10.*um;
            G4Material* window_mat = materials::CaF2();
            if (!window_mat->GetMaterialPropertiesTable())
                window_mat->SetMaterialPropertiesTable(opticalprops::CaF2());
            G4Tubs* window_solid = new G4Tubs("VIEWPORT_WINDOW", 0., window_rad, window_thick/2.0, 0., twopi);
            G4LogicalVolume* window_logic = new G4LogicalVolume(window_solid, window_mat, "VIEWPORT_WINDOW");
            new G4PVPlacement(0, G4ThreeVector(detector_hole_xpos, detector_hole_ypos, detector_hole_gas_zpos),
                              window_logic, "VIEWPORT_WINDOW", gas_logic, false, 0, true);
            G4cout << "Viewport window: CaF2, " << window_thick/mm << " mm thick, r = " << window_rad/mm
                   << " mm, centre = (" << detector_hole_xpos/mm << ", " << detector_hole_ypos/mm << ", "
                   << (z_shift + detector_hole_gas_zpos)/mm << ") mm" << G4endl;
        }
        // [local fix 2026-11-10] fix_touching_volumes (OPTICAL STUDIES ONLY): the steel parts touching GAS
        // (vessel, flanges, endcaps, II shell, II endcap) were siblings of GAS in LAB with exactly coincident
        // faces, which Geant4 and Opticks resolve differently. Replace them by ONE steel cylinder enclosing
        // the whole gas volume and make GAS its daughter, so every gas/steel interface is a single
        // mother/daughter boundary with the same optical surface (gas_steel_opsur) the parts used.
        // A single G4Tubs is used (not a union of the parts) because old Geant4 polyhedron meshing used by
        // Opticks fails on that union. CAUTION: the envelope adds steel OUTSIDE the real outer surfaces
        // (radius = flange radius over the full length), so its MASS IS NOT PHYSICAL -- do not use this
        // switch for neutron/gamma/background studies. Optical transport is unaffected (photons stay in GAS).
        G4LogicalVolume* gas_mother_logic = lab_logic_volume;
        G4ThreeVector gas_pos(0., 0., z_shift);
        if (fix_touching_volumes_) {
            const G4double zp    = vessel_length/2.0;                    // GAS frame
            const G4double zbot  = -zp - flange_thick - endcap_thick;    // bottom of ENDCAP_MINUS
            const G4double ztop  = II_zpos - z_shift + II_length/2.0 + vessel_thickn; // top of II endcap
            const G4double renv  = flange_diam/2.0;                      // encloses II region (165 + 127 mm)
            G4Tubs* env = new G4Tubs("STEEL_ENVELOPE", 0., renv, (ztop - zbot)/2.0, 0, twopi);
            auto* env_logic = new G4LogicalVolume(env, Steel, "STEEL_ENVELOPE");
            new G4PVPlacement(0, G4ThreeVector(0., 0., z_shift + (ztop + zbot)/2.0), env_logic, "STEEL_ENVELOPE", lab_logic_volume, false, 0, true);
            new G4LogicalSkinSurface("GAS_STEEL_ENVELOPE_OPSURF", env_logic, gas_steel_opsur);
            gas_mother_logic = env_logic;
            gas_pos = G4ThreeVector(0., 0., -(ztop + zbot)/2.0);
        }
        G4VPhysicalVolume * gas_phys= new G4PVPlacement(0, gas_pos, gas_logic, gas_solid->GetName(), gas_mother_logic, false, 0, true);

        IonizationSD* gasSD = new IonizationSD("/KingCRAB/GAS");
        gas_logic->SetSensitiveDetector(gasSD);
        G4SDManager::GetSDMpointer()->AddNewDetector(gasSD);
        gas_logic->SetUserLimits(new G4UserLimits(max_step_size_));
        this->SetLogicalVolume(lab_logic_volume);


        // --------------------------
        // EL / Cathode / Drift Geometry Parameters
        // --------------------------
        G4double EL_ring_ID    = 382*mm;
        G4double EL_ring_OD    = 437*mm;
        G4double EL_ring_thick = 14*mm;
        G4double mesh_thick    = 130*um;
        G4double el_gap        = 7*mm;

        // Legacy Opticks does not implement the GDML TRANSMITTANCE surface
        // property. Model the mesh as a thin xenon-derived optical material
        // instead. Matching RINDEX suppresses artificial Fresnel reflection.
        // Beer-Lambert: T = exp(-d/L), hence L = -d/log(0.90).
        constexpr G4double mesh_normal_transmission = 0.90;
        G4double mesh_abs_length =
            -mesh_thick / std::log(mesh_normal_transmission);

        // Build the mesh material with GAS as a COMPONENT, not as a base material.
        // Geant4's base-material constructor shares the base material's
        // G4MaterialPropertiesTable pointer, so SetMaterialPropertiesTable() below
        // would delete GAS's optical table (use-after-free: GAS later appeared to
        // carry the CaF2 table that reused the freed memory).
        auto* MESH_GAS =
            new G4Material("KingCRABMeshGas", GAS->GetDensity(), 1,
                           GAS->GetState(), GAS->GetTemperature(),
                           GAS->GetPressure());
        MESH_GAS->AddMaterial(GAS, 1.0);
        auto* mesh_gas_mpt = new G4MaterialPropertiesTable();
        auto* gas_mpt = GAS->GetMaterialPropertiesTable();
        auto* gas_rindex = gas_mpt ? gas_mpt->GetProperty("RINDEX") : nullptr;
        if (!gas_rindex) {
            G4Exception("KingCRAB::Construct", "MissingGasRindex",
                        FatalException,
                        "Cannot create mesh material without gas RINDEX");
        }

        std::vector<G4double> mesh_rindex_energy;
        std::vector<G4double> mesh_rindex_value;
        mesh_rindex_energy.reserve(gas_rindex->GetVectorLength());
        mesh_rindex_value.reserve(gas_rindex->GetVectorLength());
        for (std::size_t i = 0; i < gas_rindex->GetVectorLength(); ++i) {
            mesh_rindex_energy.push_back(gas_rindex->Energy(i));
            mesh_rindex_value.push_back((*gas_rindex)[i]);
        }
        mesh_gas_mpt->AddProperty("RINDEX", mesh_rindex_energy.data(),
                                  mesh_rindex_value.data(),
                                  mesh_rindex_energy.size());

        G4double mesh_energy[2] = {1.0*eV, 10.0*eV};
        G4double mesh_abslength[2] = {mesh_abs_length, mesh_abs_length};
        mesh_gas_mpt->AddProperty("ABSLENGTH", mesh_energy,
                                  mesh_abslength, 2);
        // [local fix 2026-11-10] Electroluminescence::PostStepDoIt takes ELSPECTRUM from the POST-step
        // material. Ionization electrons end their EL-gap step on the anode mesh (this material), so without
        // the gas EL spectrum here all EL light was silently dropped (no S2). Copy it from the gas.
        if (const G4MaterialPropertyVector* el_spec = gas_mpt->GetProperty("ELSPECTRUM")) {
            std::vector<G4double> el_e, el_v;
            for (std::size_t i = 0; i < el_spec->GetVectorLength(); ++i) {
                el_e.push_back(el_spec->Energy(i)); el_v.push_back((*el_spec)[i]);
            }
            mesh_gas_mpt->AddProperty("ELSPECTRUM", el_e, el_v, true);
        }
        MESH_GAS->SetMaterialPropertiesTable(mesh_gas_mpt);

        G4cout << "Effective mesh model: normal-incidence transmission = "
               << mesh_normal_transmission
               << ", thickness = " << mesh_thick/um << " um"
               << ", absorption length = " << mesh_abs_length/mm
               << " mm" << G4endl;

        G4double cathode_ring_ID    = 321*mm;
        G4double cathode_ring_OD    = 373*mm;
        G4double cathode_ring_thick = 14*mm;

        G4double z_cathode_wall = +vessel_length/2.0;
        G4double cathode_inset_face = 39*cm;
        G4double z_cathode_mesh = z_cathode_wall - (cathode_inset_face + mesh_thick/2.0);
        G4double z_cathode_ring = z_cathode_mesh - (mesh_thick/2.0 + cathode_ring_thick/2.0);

        G4double z_anode_mesh = -el_gap/2. - mesh_thick/2. - z_shift;
        G4double z_gate_mesh  = +el_gap/2. + mesh_thick/2. - z_shift;

        G4double z_active_min = z_gate_mesh + mesh_thick/2.;
        G4double z_active_max = z_cathode_mesh - mesh_thick/2.;
        G4double active_length = z_active_max - z_active_min;
        G4double active_zpos   = 0.5 * (z_active_min + z_active_max);

        G4double el_gap_posZ = 0.5 * (z_anode_mesh + z_gate_mesh);

        G4double z_anode_el_face_global   = z_shift + z_anode_mesh + mesh_thick/2.;
        G4double z_gate_el_face_global    = z_shift + z_gate_mesh  - mesh_thick/2.;
        G4double z_active_max_global      = z_shift + z_active_max;
        G4double el_gap_posZ_global       = z_shift + el_gap_posZ;
        G4double z_cathode_mesh_global    = z_shift + z_cathode_mesh;
        G4double active_zpos_global       = z_shift + active_zpos;


        // --------------------------
        // EL Mesh Logic
        // --------------------------
        // The detailed daughter-hole construction made every photon encounter
        // the opaque steel mother before reaching a hole. Use a thin effective
        // mesh material calibrated to 90% normal-incidence transmission.
        // [local 2026-12-01] default (mesh_t90 false) restores the steel hex mesh exactly as on KingCRAB.
        G4double EL_mesh_diam = 2.5*mm;
        G4double hex_circumradius = EL_mesh_diam/std::sqrt(3)*mm;
        G4LogicalVolume* EL_grid_logic = nullptr;
        G4LogicalVolume* EL_hex_logic  = nullptr;
        if (mesh_t90_) {
            G4Tubs* grid_solid = new G4Tubs("EL_GRID_T90", 0., EL_ring_OD/2.0,
                                            mesh_thick/2., 0., twopi);
            EL_grid_logic = new G4LogicalVolume(grid_solid, MESH_GAS, "EL_GRID_T90");
        } else {
            G4int n_hex = (G4int) ((EL_ring_ID/2.0) / hex_circumradius);
            G4Tubs* grid_solid = new G4Tubs("EL_GRID", 0., EL_ring_OD/2.0 , mesh_thick/2., 0., twopi);
            EL_grid_logic = new G4LogicalVolume(grid_solid, Steel, "EL_GRID");
            G4ExtrudedSolid* hex_prism = CreateHexagon(mesh_thick/2.0, hex_circumradius);
            EL_hex_logic  = new G4LogicalVolume(hex_prism, GAS, "MESH_HEX_GAS");
            PlaceHexagons(n_hex, EL_mesh_diam, mesh_thick, EL_grid_logic, EL_hex_logic, EL_ring_ID);
            new G4LogicalSkinSurface("GAS_EL_MESH_OPSURF", EL_grid_logic, gas_steel_opsur);
        }

        CLHEP::HepRotationZ Roty(15*deg);
        G4RotationMatrix* pRot = new G4RotationMatrix();
        pRot->set(Roty);


        // --------------------------
        // Active Drift Volume
        // --------------------------
        // Match the NEXT-100 field architecture: the main drift field belongs
        // only to this gas daughter. Its anode coordinate lies just beyond the
        // active-volume boundary at the EL-gate face, allowing the standard
        // UniformElectricDriftField 1 um safety margin to relocate charge into
        // the separate EL_GAP region.
        G4Tubs* active_solid =
            new G4Tubs("ACTIVE", 0., cathode_ring_ID/2.,
                       active_length/2., 0., twopi);
        G4LogicalVolume* active_logic =
            new G4LogicalVolume(active_solid, GAS, "ACTIVE");
        new G4PVPlacement(0, G4ThreeVector(0., 0., active_zpos),
                          active_logic, "ACTIVE", gas_logic,
                          false, 0, true);
        active_logic->SetSensitiveDetector(gasSD);
        active_logic->SetUserLimits(new G4UserLimits(max_step_size_));


        // --------------------------
        // Drift Field
        // This field transports charge only. Electroluminescence is owned by
        // the independent field attached to EL_GAP below.
        // --------------------------
        if (drift_field_on_) {
            UniformElectricDriftField* drift_field =
                new UniformElectricDriftField();

            drift_field->SetCathodePosition(z_active_max_global);
            drift_field->SetAnodePosition(z_gate_el_face_global);
            drift_field->SetDriftVelocity(drift_v_);
            drift_field->SetLifetime(drift_e_lifetime_);

            G4Region* drift_region = new G4Region("DRIFT");
            drift_region->SetUserInformation(drift_field);
            drift_region->AddRootLogicalVolume(active_logic);
        }


        // --------------------------
        // EL Gap Region
        // --------------------------
       G4Tubs* elgap_solid = new G4Tubs("EL_GAP", 0., EL_ring_ID/2., el_gap/2., 0., twopi);
        G4LogicalVolume* elgap_logic = new G4LogicalVolume(elgap_solid, GAS, "EL_GAP");

        new G4PVPlacement(0, G4ThreeVector(0., 0., el_gap_posZ), elgap_logic, "EL_GAP", gas_logic, false, 0, true);

        elgap_logic->SetUserLimits(new G4UserLimits(max_step_size_));

        // [local 2026-11-10] optional: record energy deposits in the EL region (same SD/label as the gas)
        if (el_region_sd_) { elgap_logic->SetSensitiveDetector(gasSD); EL_grid_logic->SetSensitiveDetector(gasSD); }

        if (el_field_on_ && el_field_int_ > 0.) {
            G4double yield = gastype_ == "argon" ?
                ArgonELLightYield(el_field_int_, gas_pressure_) :
                XenonELLightYield(el_field_int_, gas_pressure_);

            UniformElectricDriftField* el_field = new UniformElectricDriftField();

            el_field->SetCathodePosition(z_gate_el_face_global);
            el_field->SetAnodePosition(z_anode_el_face_global);
            el_field->SetDriftVelocity(EL_drift_v_);
            el_field->SetLightYield(yield);

            G4Region* el_region = new G4Region("EL_GAP");
            el_region->SetUserInformation(el_field);
            el_region->AddRootLogicalVolume(elgap_logic);
        }


        // --------------------------
        // EL Mesh Placements
        // --------------------------
        new G4PVPlacement(0, G4ThreeVector(0., 0., z_anode_mesh),
                          EL_grid_logic, mesh_t90_ ? "EL_MESH_ANODE_T90" : "EL_MESH_ANODE",
                          gas_logic, false, 0, false);
        new G4PVPlacement(pRot, G4ThreeVector(0., 0., z_gate_mesh),
                          EL_grid_logic, mesh_t90_ ? "EL_MESH_GATE_T90" : "EL_MESH_GATE",
                          gas_logic, false, 1, false);


        // --------------------------
        // Anode and EL Rings
        // --------------------------
        // [local fix 2026-11-10] fix_touching_volumes: ring face was exactly coincident with its mesh
        // face (r 191-218.5 mm); pull the mesh-side face back by 10 um (far face unchanged).
        const G4double ring_gap = fix_touching_volumes_ ? 0.01*mm : 0.;
        G4Tubs*          EL_solid    = new G4Tubs("RING_SOLID", EL_ring_ID/2., EL_ring_OD/2., EL_ring_thick/2. - mesh_thick/2. - ring_gap/2., 0, twopi);
        G4LogicalVolume* anode_logic = new G4LogicalVolume(EL_solid, Steel, "ANODE_RING");
        G4LogicalVolume* EL_logic    = new G4LogicalVolume(EL_solid, Steel, "EL_RING");

        new G4PVPlacement(0, G4ThreeVector(0., 0., -el_gap/2.0 - mesh_thick/2. - EL_ring_thick/2.0 - ring_gap/2. - z_shift), anode_logic, "ANODE_RING", gas_logic, false, 0, true);
        new G4PVPlacement(0, G4ThreeVector(0., 0., +el_gap/2.0 + mesh_thick/2. + EL_ring_thick/2.0 + ring_gap/2. - z_shift), EL_logic, "EL_RING", gas_logic, false, 0, true);
        
        new G4LogicalSkinSurface("GAS_ANODE_OPSURF", anode_logic, gas_steel_opsur);
        new G4LogicalSkinSurface("GAS_EL_GATE_OPSURF", EL_logic, gas_steel_opsur);


        // --------------------------
        // Cathode Ring and Mesh
        // --------------------------
        G4Tubs* cathode_solid = new G4Tubs("CATHODE_RING_SOLID", cathode_ring_ID/2., cathode_ring_OD/2., cathode_ring_thick/2. - mesh_thick/2., 0, twopi);
        G4LogicalVolume* cathode_logic = new G4LogicalVolume(cathode_solid, Steel, "CATHODE_RING");

        new G4PVPlacement(0, G4ThreeVector(0., 0., z_cathode_ring), cathode_logic, "CATHODE_RING", gas_logic, false, 0, true);

        G4LogicalVolume* cathode_grid_logic = nullptr;
        if (mesh_t90_) {
            G4Tubs* cathode_grid_solid =
                new G4Tubs("CATHODE_GRID_T90", 0., cathode_ring_OD/2.0,
                           mesh_thick/2., 0, twopi);
            cathode_grid_logic =
                new G4LogicalVolume(cathode_grid_solid, MESH_GAS,
                                    "CATHODE_GRID_T90");
        } else {
            G4int n_hex_cathode = (G4int)((cathode_ring_ID/2.0) / hex_circumradius);
            G4Tubs* cathode_grid_solid = new G4Tubs("CATHODE_GRID", 0., cathode_ring_OD/2.0, mesh_thick/2., 0, twopi);
            cathode_grid_logic = new G4LogicalVolume(cathode_grid_solid, Steel, "CATHODE_GRID");
            PlaceHexagons(n_hex_cathode, EL_mesh_diam, mesh_thick, cathode_grid_logic, EL_hex_logic, cathode_ring_ID);
            new G4LogicalSkinSurface("GAS_CATHODE_MESH_OPSURF", cathode_grid_logic, gas_steel_opsur);
        }

        new G4PVPlacement(0, G4ThreeVector(0., 0., z_cathode_mesh),
                          cathode_grid_logic, mesh_t90_ ? "CATHODE_MESH_T90" : "CATHODE_MESH",
                          gas_logic, false, 0, false);


        // --------------------------
        // Poly Wrap, Field Cage, Staves
        // --------------------------
        G4double poly_inner_diam = 482.6*mm;
        G4double poly_length = 960*mm;
        G4double poly_thickn = 6.35*mm; 
        G4Tubs*  poly_solid = new G4Tubs("POLY_WRAP", poly_inner_diam/2.0, poly_inner_diam/2.0+poly_thickn, poly_length/2.0, 0, twopi);
        G4LogicalVolume* poly_logic = new G4LogicalVolume(poly_solid, Steel, "POLY_WRAP");

        // new G4PVPlacement(0, G4ThreeVector(0., 0., poly_length/2.0 - z_shift - el_gap/2. - mesh_thick/2. - EL_ring_thick), poly_logic, poly_solid->GetName(), gas_logic, false, 0, true);
        new G4LogicalSkinSurface("GAS_POLY_OPSURF", poly_logic, gas_poly_opsurf);

        G4double field_ring_OD = 430*mm;
        G4double field_ring_thickn = 5*mm;
        G4Tubs*  field_ring_solid = new G4Tubs("FIELD_RING", field_ring_OD/2.0 - field_ring_thickn, field_ring_OD/2.0, field_ring_thickn/2.0, 0, twopi);
        G4LogicalVolume* field_ring_logic = new G4LogicalVolume(field_ring_solid, Steel, "FIELD_RING");
        
        G4double field_ring_origin = 46*mm + EL_ring_thick + mesh_thick/2. + el_gap/2. - z_shift; 
        G4double active_ring_sep = 24*mm;
        G4double posz;
        G4double n_active_FR = 31;

        for (G4int i=0; i<n_active_FR; i++) {posz = field_ring_origin + i*active_ring_sep; new G4PVPlacement(0, G4ThreeVector(0., 0., posz), field_ring_logic, field_ring_logic->GetName(), gas_logic, false, i, true);}

        G4double active_buffer_FR_dist = 72*mm;
        G4double buffer_ring_sep = 48*mm;

        for (G4int i=0; i<4; i++) {posz = field_ring_origin + 30*active_ring_sep + active_buffer_FR_dist + i*buffer_ring_sep; new G4PVPlacement(0, G4ThreeVector(0., 0., posz), field_ring_logic, "FIELD_RING", gas_logic, false, i+31, false);}

        new G4LogicalSkinSurface("GAS_FIELDCAGE_OPSURF", field_ring_logic, gas_copper_opsur);

        // [local 2026-11-10, fixed 2026-11-16] Calibration needle: steel rod pointing radially inward from the inner face of
        // field ring needle_ring_ at azimuth needle_phi_. Dimensions are hard-coded in the constructor (no macro commands).
        // The rod is split at the ACTIVE boundary (10 um gaps) so no volume crosses ACTIVE; its outer end stops
        // 10 um short of the ring face. The source itself is placed with specific_vertex_ at the tip.
        if (needle_length_ > 0.) {
            const G4double ring_z = (needle_ring_ < 31) ? field_ring_origin + needle_ring_*active_ring_sep
                : field_ring_origin + 30*active_ring_sep + active_buffer_FR_dist + (needle_ring_ - 31)*buffer_ring_sep;
            const G4double r_face = field_ring_OD/2.0 - field_ring_thickn;
            const G4double r_out  = r_face - 0.01*mm;
            const G4double r_tip  = r_face - needle_length_;
            const G4double r_act  = cathode_ring_ID/2.;
            const G4bool   in_act = ring_z > z_active_min && ring_z < z_active_max;
            G4RotationMatrix rotm; rotm.rotateY(90*deg); rotm.rotateZ(needle_phi_);   // tube axis -> radial direction
            const G4ThreeVector rhat(std::cos(needle_phi_), std::sin(needle_phi_), 0.);
            auto place = [&](G4double r0, G4double r1, G4LogicalVolume* mother, G4double zframe, const G4String& name) -> G4LogicalVolume* {
                if (r1 <= r0) return nullptr;
                auto* sol = new G4Tubs(name, 0., needle_radius_, (r1 - r0)/2., 0., twopi);
                auto* lv  = new G4LogicalVolume(sol, Steel, name);
                G4ThreeVector pos = rhat*(0.5*(r0 + r1)); pos.setZ(zframe);
                new G4PVPlacement(G4Transform3D(rotm, pos), lv, name, mother, false, 0, true);
                new G4LogicalSkinSurface(name + "_OPSURF", lv, gas_steel_opsur);
                return lv;
            };
            if (in_act && r_tip < r_act) {
                place(r_act + 0.01*mm, r_out, gas_logic, ring_z, "NEEDLE_ROD_OUTER");
                G4LogicalVolume* inner = place(r_tip, r_act - 0.01*mm, active_logic, ring_z - active_zpos, "NEEDLE_ROD_INNER");
                // The inner rod sits inside ACTIVE and would inherit the DRIFT region: nexus clustering would then turn
                // energy deposited in the STEEL into drift electrons. Give it its own field-free region: no ionization
                // electrons are made in the rod, and drifting electrons reaching it are stopped (as on a conductor).
                if (inner) { auto* needle_region = new G4Region("NEEDLE_NO_FIELD"); needle_region->AddRootLogicalVolume(inner); }
            } else {
                place(r_tip, r_out, gas_logic, ring_z, "NEEDLE_ROD_OUTER");
            }
            G4cout << "Needle rod: ring " << needle_ring_ << " z(GAS frame) " << ring_z/mm << " mm, tip r " << r_tip/mm
                   << " mm, radius " << needle_radius_/mm << " mm, phi " << needle_phi_/deg << " deg" << G4endl;
        }

        G4double Stave_ID = 6*mm;
        G4double Stave_OD = 44.7*mm;
        G4double Stave_thick = (Stave_OD - Stave_ID)/2.0;
        G4int n_Staves = 11;

        G4double Stave_rpos = field_ring_OD/2.0 + Stave_OD/2.0 + 5*mm;
        G4double z_first_FR = field_ring_origin;
        G4double z_last_FR  = field_ring_origin + 30*active_ring_sep + active_buffer_FR_dist + 3*buffer_ring_sep;
        G4double Stave_length = (z_last_FR - z_first_FR); 
        G4double Stave_zpos   = (z_first_FR + z_last_FR)/2.0;

        G4Tubs*  Stave_solid = new G4Tubs("STAVES", Stave_ID/2.0, Stave_OD/2.0, Stave_length/2.0, 0, twopi);
        G4LogicalVolume* Stave_logic = new G4LogicalVolume(Stave_solid, PTFE, "STAVES");

        for (G4int i=0; i<n_Staves; i++) {G4double phi = i*twopi/n_Staves; G4double xt = Stave_rpos*std::cos(phi); G4double yt = Stave_rpos*std::sin(phi); new G4PVPlacement(0, G4ThreeVector(xt, yt, Stave_zpos), Stave_logic, Stave_solid->GetName(), gas_logic, false, i, true);}


        // --------------------------
        // Fused Silica Plano-Convex Lens
        // --------------------------
        G4Material* fs_mat = materials::CaF2();
        if (!fs_mat->GetMaterialPropertiesTable())   // [local 2026-11-23] may already be set by the viewport window
            fs_mat->SetMaterialPropertiesTable(opticalprops::CaF2());

        G4double Lens_D  = 50.8*mm;
        G4double Lens_R  = 216.9*mm;
        G4double Lens_tc = 4.5*mm;
        G4double Lens_a  = Lens_D/2.0;

        G4double Lens_zc_shift = Lens_tc/2.0 - Lens_R;

        G4Tubs*   Lens_blank  = new G4Tubs("FS_LENS_BLANK",  0., Lens_a, Lens_tc/2.0, 0., twopi);
        G4Sphere* Lens_sphere = new G4Sphere("FS_LENS_SPHERE", 0., Lens_R, 0., twopi, 0., pi);
        G4Tubs*   Lens_big    = new G4Tubs("FS_LENS_BIG",    0., Lens_a, Lens_R,      0., twopi);

        G4SubtractionSolid* Lens_outside = new G4SubtractionSolid("FS_LENS_OUTSIDE", Lens_big, Lens_sphere, 0, G4ThreeVector(0.,0.,Lens_zc_shift));
        G4SubtractionSolid* Lens_solid   = new G4SubtractionSolid("FS_LENS_SOLID",   Lens_blank, Lens_outside, 0, G4ThreeVector(0.,0.,0.));

        G4LogicalVolume* Lens_logic = new G4LogicalVolume(Lens_solid, fs_mat, "FS_LENS");

        // Full-depth absorbing sleeve around the cylindrical lens barrel.
        // It starts exactly at the 25.4 mm clear-aperture radius and catches
        // grazing rays that would otherwise enter, leave, or reflect from the
        // fused-silica rim. The same sleeve is used around both lenses.
        G4double lens_sleeve_width = 1.*mm;
        G4Tubs* lens_sleeve_solid =
            new G4Tubs("FS_LENS_SLEEVE", Lens_a,
                       Lens_a + lens_sleeve_width,
                       Lens_tc/2.0, 0., twopi);
        G4LogicalVolume* lens_sleeve_logic =
            new G4LogicalVolume(lens_sleeve_solid, Steel,
                                "FS_LENS_SLEEVE");
        new G4LogicalSkinSurface("FS_LENS_SLEEVE_ABSORBER",
                                 lens_sleeve_logic, gas_steel_opsur);

        // CaF2 Lens 2: Thorlabs LA5210, 100 mm EFL.  Lens 1 and Lens 2
        // intentionally have different curvatures and thicknesses.
        G4double Lens2_R  = 43.4*mm;
        G4double Lens2_tc = 11.2*mm;
        G4double Lens2_a  = Lens_D/2.0;
        G4double Lens2_zc_shift = Lens2_tc/2.0 - Lens2_R;
        G4Tubs* Lens2_blank = new G4Tubs("FS_LENS2_BLANK", 0., Lens2_a,
                                         Lens2_tc/2.0, 0., twopi);
        G4Sphere* Lens2_sphere = new G4Sphere("FS_LENS2_SPHERE", 0., Lens2_R,
                                               0., twopi, 0., pi);
        G4Tubs* Lens2_big = new G4Tubs("FS_LENS2_BIG", 0., Lens2_a,
                                       Lens2_R, 0., twopi);
        G4SubtractionSolid* Lens2_outside =
            new G4SubtractionSolid("FS_LENS2_OUTSIDE", Lens2_big, Lens2_sphere,
                                   0, G4ThreeVector(0., 0., Lens2_zc_shift));
        G4SubtractionSolid* Lens2_solid =
            new G4SubtractionSolid("FS_LENS2_SOLID", Lens2_blank, Lens2_outside,
                                   0, G4ThreeVector(0., 0., 0.));
        G4LogicalVolume* Lens2_logic =
            new G4LogicalVolume(Lens2_solid, fs_mat, "FS_LENS2");
        G4Tubs* lens2_sleeve_solid =
            new G4Tubs("FS_LENS2_SLEEVE", Lens2_a,
                       Lens2_a + lens_sleeve_width, Lens2_tc/2.0,
                       0., twopi);
        G4LogicalVolume* lens2_sleeve_logic =
            new G4LogicalVolume(lens2_sleeve_solid, Steel, "FS_LENS2_SLEEVE");
        new G4LogicalSkinSurface("FS_LENS2_SLEEVE_ABSORBER",
                                 lens2_sleeve_logic, gas_steel_opsur);

        G4double z_endcap_wall = vessel_length/2.0 + flange_thick;
        // Notebook-selected Lens-1 position: global z = 1082.095 mm.
        G4double lens_offset = 17.6305*cm;
        G4double Lens_zpos = z_endcap_wall - (lens_offset + Lens_tc/2.0);

        G4RotationMatrix* Lens_rot = new G4RotationMatrix();
        Lens_rot->rotateY(180.0*deg);

        if (!direct_light_search_) {
            new G4PVPlacement(Lens_rot, G4ThreeVector(0., 0., Lens_zpos), Lens_logic, "FS_LENS", gas_logic, false, 0, true);
            new G4PVPlacement(Lens_rot, G4ThreeVector(0., 0., Lens_zpos),
                              lens_sleeve_logic, "FS_LENS1_SLEEVE",
                              gas_logic, false, 0, true);
        }


        // --------------------------
        // Mirrors
        // --------------------------
        // Diagnostic test: double the diameter of both mirrors while keeping
        // their centres, rotations and thickness unchanged. This tests
        // whether the curved image is produced by rays grazing the original
        // 50.8 mm mirror apertures.
        G4double Mirror_D = 101.6*mm;
        G4double Mirror_T = .01*mm;
        // Add a narrow fully absorbing collar around the reflective edge to
        // catch grazing photons without materially enlarging the mirror.
        G4double mirror_baffle_width = 1.*mm;
        G4double mirror_baffle_OD = Mirror_D + 2.*mirror_baffle_width;
        // Keep both mirror z positions fixed at their original global
        // position while Lens 1 is allowed to move independently.
        G4double original_lens_offset = 17.44*cm;
        G4double Mirror_zpos = z_endcap_wall
                             - (original_lens_offset + Lens_tc/2.0)
                             + (6.67*cm);

        G4Tubs* Mirror_solid = new G4Tubs("MIRROR", 0., Mirror_D/2.0, Mirror_T/2.0, 0., twopi);
        G4LogicalVolume* Mirror_logic = new G4LogicalVolume(Mirror_solid, Steel, "MIRROR");

        G4Tubs* mirror_baffle_solid =
            new G4Tubs("MIRROR_BAFFLE", Mirror_D/2.0,
                       mirror_baffle_OD/2.0, Mirror_T/2.0, 0., twopi);
        G4LogicalVolume* mirror_baffle_logic =
            new G4LogicalVolume(mirror_baffle_solid, Steel, "MIRROR_BAFFLE");
        new G4LogicalSkinSurface("GAS_MIRROR_BAFFLE_SKIN",
                                 mirror_baffle_logic, gas_steel_opsur);

        G4double theta = -29.9963208064*deg;

        G4RotationMatrix* Mirror_rot = new G4RotationMatrix();
        Mirror_rot->rotateZ(theta);
        Mirror_rot->rotateX(135.0*deg);

        if (!direct_light_search_) {
            new G4PVPlacement(Mirror_rot, G4ThreeVector(0., 0., Mirror_zpos), Mirror_logic, "MIRROR", gas_logic, false, 0, true);
            new G4PVPlacement(Mirror_rot, G4ThreeVector(0., 0., Mirror_zpos),
                              mirror_baffle_logic, "MIRROR1_BAFFLE",
                              gas_logic, false, 0, true);
        }

        auto* mirror1_opsur = new G4OpticalSurface("MIRROR1_OPSURF", unified, polished, dielectric_metal);
        mirror1_opsur->SetMaterialPropertiesTable(opticalprops::MirrorReflectivity());
        new G4LogicalSkinSurface("GAS_MIRROR1_SKIN", Mirror_logic, mirror1_opsur);

        G4double Mirror2_xpos = detector_hole_xpos;
        G4double Mirror2_ypos = detector_hole_ypos;
        G4double Mirror2_zpos = Mirror_zpos;

        G4Tubs* Mirror2_solid = new G4Tubs("MIRROR2", 0., Mirror_D/2.0, Mirror_T/2.0, 0., twopi);
        G4LogicalVolume* Mirror2_logic = new G4LogicalVolume(Mirror2_solid, Steel, "MIRROR2");

        G4RotationMatrix* Mirror2_rot = new G4RotationMatrix();
        Mirror2_rot->rotateZ(theta);
        Mirror2_rot->rotateX(-45.0*deg);

        if (!direct_light_search_) {
            new G4PVPlacement(Mirror2_rot, G4ThreeVector(Mirror2_xpos, Mirror2_ypos, Mirror2_zpos), Mirror2_logic, "MIRROR2", gas_logic, false, 0, true);
            new G4PVPlacement(Mirror2_rot,
                              G4ThreeVector(Mirror2_xpos, Mirror2_ypos, Mirror2_zpos),
                              mirror_baffle_logic, "MIRROR2_BAFFLE",
                              gas_logic, false, 1, true);
        }

        auto* mirror2_opsur = new G4OpticalSurface("MIRROR2_OPSURF", unified, polished, dielectric_metal);
        mirror2_opsur->SetMaterialPropertiesTable(opticalprops::MirrorReflectivity());
        new G4LogicalSkinSurface("GAS_MIRROR2_SKIN", Mirror2_logic, mirror2_opsur);


        // --------------------------
        // Image-Intensifier and Image-Intensifier Lens
        // --------------------------
        G4double image_intensifier_diam = 5.08*cm;
        G4double image_intensifier_thick = 2*mm;

        G4Tubs* image_intensifier_solid =
            new G4Tubs("Image-Intensifier", 0, image_intensifier_diam/2.0,
                       image_intensifier_thick/2.0, 0, twopi);
        G4LogicalVolume* image_intensifier_logic =
            new G4LogicalVolume(image_intensifier_solid, Steel, "Image-Intensifier");
        
        G4OpticalSurface* image_intensifier_opsur =
            new G4OpticalSurface("Image-Intensifier", unified, polished, dielectric_metal);
        image_intensifier_opsur->SetMaterialPropertiesTable(opticalprops::Absorber());
        new G4LogicalSkinSurface("Image-Intensifier", image_intensifier_logic, image_intensifier_opsur);

        G4RotationMatrix* image_intensifier_rot = nullptr;
        // The virtual focal scan found the compact-image focus at global
        // z ~= 1443 mm. Place the upstream detector face on that plane;
        // the G4Tubs placement coordinate is its centre.
        G4double image_intensifier_focal_plane_global = 1443*mm;
        G4double image_intensifier_zpos =
            image_intensifier_focal_plane_global
            + image_intensifier_thick/2.0 - z_shift;
        G4ThreeVector image_intensifier_pos(II_xpos, II_ypos, image_intensifier_zpos);

        // The absorbing image-intensifier solid is intentionally not placed:
        // the normal periscope configuration uses a transparent scoring plane
        // at its focal surface so photons can also traverse the focal-scan
        // cylinder. The score plane is placed below as a daughter of that
        // cylinder to avoid overlapping GAS-in-GAS sibling volumes.
        G4double ii_score_thick = 10.*um;
        G4Tubs* ii_score_solid =
            new G4Tubs("II_PHOTOCATHODE_SCORE", 0.,
                       image_intensifier_diam/2.0,
                       ii_score_thick/2.0, 0., twopi);
        G4LogicalVolume* ii_score_logic =
            new G4LogicalVolume(ii_score_solid, GAS,
                                "II_PHOTOCATHODE_SCORE");

        // Ideal arrival counter for optical-transport validation. This is a
        // scoring surface, not the final measured photocathode quantum
        // efficiency; detector-response efficiency is applied separately.
        constexpr G4int ii_photocathode_entries = 2;
        G4double ii_photocathode_energy[ii_photocathode_entries] =
            {1.0*eV, 10.0*eV};
        G4double ii_photocathode_reflectivity[ii_photocathode_entries] =
            {0.0, 0.0};
        G4double ii_photocathode_efficiency[ii_photocathode_entries] =
            {1.0, 1.0};

        auto* ii_photocathode_mpt = new G4MaterialPropertiesTable();
        ii_photocathode_mpt->AddProperty(
            "REFLECTIVITY", ii_photocathode_energy,
            ii_photocathode_reflectivity, ii_photocathode_entries);
        ii_photocathode_mpt->AddProperty(
            "EFFICIENCY", ii_photocathode_energy,
            ii_photocathode_efficiency, ii_photocathode_entries);

        auto* ii_photocathode_surface = new G4OpticalSurface(
            "II_PHOTOCATHODE_DETECT", unified, polished, dielectric_metal);
        ii_photocathode_surface->SetMaterialPropertiesTable(
            ii_photocathode_mpt);
        if (ii_pc_surface_)   // [local 2026-12-01] off by default, as on KingCRAB
            new G4LogicalSkinSurface(
                "II_PHOTOCATHODE_DETECT_SKIN", ii_score_logic,
                ii_photocathode_surface);
        G4double ii_score_zpos = image_intensifier_zpos
                               - image_intensifier_thick/2.0
                               - ii_score_thick/2.0;

        // Notebook-selected Lens-2 position: 215.3 mm downstream of Mirror 2.
        // This is inside the II gas region and remains within +/-30 mm of the
        // original Lens-2 position. The calculated focus is global z=1443 mm.
        G4double II_lens_from_mirror2 = 215.3*mm;
        G4double II_lens_zpos = Mirror2_zpos + II_lens_from_mirror2;

        G4RotationMatrix* II_Lens_rot = new G4RotationMatrix();
        II_Lens_rot->rotateY(180.0*deg);

        if (!direct_light_search_) {
            new G4PVPlacement(II_Lens_rot, G4ThreeVector(II_xpos, II_ypos, II_lens_zpos), Lens2_logic, "Image-Intensifier-FS-Lens", gas_logic, false, 1, true);
            new G4PVPlacement(II_Lens_rot,
                              G4ThreeVector(II_xpos, II_ypos, II_lens_zpos),
                              lens2_sleeve_logic, "FS_LENS2_SLEEVE",
                              gas_logic, false, 1, true);
        }


        // --------------------------
        // Temporary Transparent Focal-Scan Cylinder
        // --------------------------
        // Its only purpose is to identify
        // steps in the focal region for SaveAllSteppingAction. Crossings of any
        // desired z plane can then be interpolated from /DEBUG/steps.
        // DIAGNOSTIC OVERSIZE: this 100 mm radius is intentionally much
        // larger than the physical 25.4 mm II aperture. It is only intended
        // to reveal rays that miss the II and must not be interpreted as the
        // detector's active or accepted area.
        G4double focal_scan_radius = 100.*mm;
        G4double focal_scan_z_min_global = 1430.*mm;
        G4double focal_scan_z_max_global = 1450.*mm;
        G4double focal_scan_length =
            focal_scan_z_max_global - focal_scan_z_min_global;
        G4double focal_scan_zpos =
            0.5 * (focal_scan_z_min_global + focal_scan_z_max_global) - z_shift;

        G4Tubs* focal_scan_solid =
            new G4Tubs("FOCAL_SCAN", 0., focal_scan_radius,
                       focal_scan_length/2., 0., twopi);
        G4LogicalVolume* focal_scan_logic =
            new G4LogicalVolume(focal_scan_solid, GAS, "FOCAL_SCAN");

        // Provide closely spaced straight-line samples without changing the
        // optical physics. The analysis can use a different virtual-plane
        // spacing by interpolating between these stored step endpoints.
        // A 0.25 mm step is sufficient for virtual-plane interpolation while
        // limiting output size across the enlarged 20 mm diagnostic depth.
        focal_scan_logic->SetUserLimits(new G4UserLimits(0.25*mm));

        if (!direct_light_search_) {
            new G4PVPlacement(0,
                              G4ThreeVector(II_xpos, II_ypos, focal_scan_zpos),
                              focal_scan_logic, "FOCAL_SCAN", gas_logic,
                              false, 0, true);

            // The normal periscope mode contains both diagnostic detectors:
            // the full focal-scan cylinder and this thin plane at the focused
            // image-intensifier surface. Since the plane is a daughter of the
            // cylinder, its z coordinate is relative to the cylinder centre.
            G4double ii_score_z_in_focal_scan =
                ii_score_zpos - focal_scan_zpos;
            new G4PVPlacement(nullptr,
                              G4ThreeVector(0., 0.,
                                            ii_score_z_in_focal_scan),
                              ii_score_logic, "II_PHOTOCATHODE_SCORE",
                              focal_scan_logic, false, 0, true);
        }


        // --------------------------
        // Direct-Light One-Inch Scoring Plane
        // --------------------------
        // The plane is GAS in GAS and has no optical surface. It records
        // photon arrivals without replacing or modifying the physical II
        // endcap/window geometry.
        if (direct_light_search_) {
            G4double direct_score_radius = 0.5*2.54*cm;
            G4double direct_score_thick = 10.*um;
            G4double II_endcap_far_z_global =
                II_zpos + II_length/2.0 + vessel_thickn;
            // Move the direct-light detector from the outside end of the II
            // to the mesh-side end: one complete II length toward -z.
            G4double direct_score_zpos = II_endcap_far_z_global - z_shift
                                       - direct_score_thick/2.0
                                       - II_length;

            G4Tubs* direct_score_solid =
                new G4Tubs("II_ONE_INCH_SCORE", 0., direct_score_radius,
                           direct_score_thick/2.0, 0., twopi);
            G4LogicalVolume* direct_score_logic =
                new G4LogicalVolume(direct_score_solid, GAS,
                                    "II_ONE_INCH_SCORE");
            new G4PVPlacement(0,
                              G4ThreeVector(II_xpos, II_ypos,
                                            direct_score_zpos),
                              direct_score_logic, "II_ONE_INCH_SCORE",
                              gas_logic, false, 0, true);
            G4cout << "Direct-light score plane: center = ("
                   << II_xpos/mm << ", " << II_ypos/mm << ", "
                   << (z_shift + direct_score_zpos)/mm
                   << ") mm; diameter = " << 2.*direct_score_radius/mm
                   << " mm" << G4endl;
        }


        // ------------------------
        // Needle
        // ------------------------
        G4double needle_diam = 0.7*mm;
        G4double needle_length = 2.54*cm;
        G4double needle_xpos = 13.97*cm;
        G4Tubs* needle_solid = new G4Tubs("NEEDLE", 0, needle_diam/2.0, needle_length/2.0, 0, twopi);
        G4LogicalVolume* needle_logic  = new G4LogicalVolume(needle_solid, Steel, "NEEDLE_BODY");

        // new G4PVPlacement(0,G4ThreeVector(needle_xpos/2, 0., z_cathode_ring-needle_length/4), needle_logic, "NEEDLE_BODY", gas_logic, false, 0, true);


        // --------------------------
        // Image Intensifier Region Shell
        // --------------------------
        G4Tubs* II_shell_solid = new G4Tubs("II_REGION_SHELL", II_IR, II_OR, II_length/2.0, 0, twopi);
        G4LogicalVolume* II_shell_logic = new G4LogicalVolume(II_shell_solid, Steel, "II_REGION_SHELL");

        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(II_xpos, II_ypos, II_zpos), II_shell_logic, "II_REGION_SHELL", lab_logic_volume, false, 0, true);
        new G4LogicalSkinSurface("GAS_II_REGION_SHELL_OPSURF", II_shell_logic, gas_steel_opsur);

        G4double II_endcap_thick = vessel_thickn;
        G4Tubs* II_endcap_solid = new G4Tubs("II_REGION_ENDCAP", 0., II_OR, II_endcap_thick/2.0, 0, twopi);
        G4LogicalVolume* II_endcap_logic = new G4LogicalVolume(II_endcap_solid, Steel, "II_REGION_ENDCAP");

        G4double II_endcap_zpos = II_zpos + II_length/2.0 + II_endcap_thick/2.0;

        // Retain the physical endcap in direct-light mode. The virtual score
        // plane changes only what is recorded, not the II material boundary.
        if (!fix_touching_volumes_) new G4PVPlacement(0, G4ThreeVector(II_xpos, II_ypos, II_endcap_zpos), II_endcap_logic, "II_REGION_ENDCAP", lab_logic_volume, false, 0, true);
        new G4LogicalSkinSurface("GAS_II_REGION_ENDCAP_OPSURF", II_endcap_logic, gas_steel_opsur);


        // --------------------------
        // Vertex Generators 
        // --------------------------
        anode_gen_ = new CylinderPointSampler(4*mm, EL_ring_ID/2, 0.5*um, 0., twopi, nullptr, G4ThreeVector(0.,0.,el_gap_posZ_global));
        cathode_gen_ = new CylinderPointSampler(0.0, cathode_ring_ID/2.0, 0.5*um, 0.0, twopi, nullptr, G4ThreeVector(0., 0., z_cathode_mesh_global));
        active_volume_gen_ = new CylinderPointSampler(0.0, cathode_ring_ID/2.0, active_length/2.0, 0.0, twopi, nullptr, G4ThreeVector(0., 0., active_zpos_global));
        practice_track_ = new BoxPointSampler(0, 0, 0 , 0);

        // [local 2026-11-10] source vertex at the tip of the calibration needle (region "NEEDLE_TIP"):
        // a single point 10 um beyond the tip face (in the gas), global coordinates; follows needle_ring/needle_phi.
        if (needle_length_ > 0.) {
            const G4double ring_z = (needle_ring_ < 31) ? field_ring_origin + needle_ring_*active_ring_sep
                : field_ring_origin + 30*active_ring_sep + active_buffer_FR_dist + (needle_ring_ - 31)*buffer_ring_sep;
            const G4double r_tip = field_ring_OD/2.0 - field_ring_thickn - needle_length_ - 0.01*mm;
            const G4ThreeVector tip(r_tip*std::cos(needle_phi_), r_tip*std::sin(needle_phi_), ring_z + z_shift);
            needle_tip_ = new CylinderPointSampler(0., 0., 0., 0., 0., nullptr, tip);
            G4cout << "Needle tip vertex (global): " << tip/mm << " mm" << G4endl;
        }

       
        // --------------------------
        // Visuals 
        // --------------------------
        AssignVisuals();

    }


    void KingCRAB::AssignVisuals() {
        G4LogicalVolumeStore* lvStore = G4LogicalVolumeStore::GetInstance();

        G4LogicalVolume* Lab = lvStore->GetVolume("LAB");
        Lab->SetVisAttributes(G4VisAttributes::GetInvisible());

        G4VisAttributes *VesselVa=new G4VisAttributes(nexus::TitaniumGreyAlpha());
        VesselVa->SetForceSolid(true);
        
        G4LogicalVolume* Vessel = lvStore->GetVolume("VESSEL");
        Vessel->SetVisAttributes(VesselVa);

        G4LogicalVolume* FlangeRing = lvStore->GetVolume("FLANGE_RING");
        if (FlangeRing) FlangeRing->SetVisAttributes(VesselVa);

        G4LogicalVolume* EndcapPlus = lvStore->GetVolume("ENDCAP_PLUS");
        if (EndcapPlus) EndcapPlus->SetVisAttributes(VesselVa);

        G4LogicalVolume* EndcapMinus = lvStore->GetVolume("ENDCAP_MINUS");
        if (EndcapMinus) EndcapMinus->SetVisAttributes(VesselVa);

        G4LogicalVolume* EL_Gate = lvStore->GetVolume("EL_RING");
        if (EL_Gate) EL_Gate->SetVisAttributes(VesselVa);
        
        G4LogicalVolume* Anode = lvStore->GetVolume("ANODE_RING");
        if (Anode) Anode->SetVisAttributes(VesselVa);

        G4VisAttributes *PolyWrapVa=new G4VisAttributes(nexus::WhiteAlpha());
        PolyWrapVa->SetForceSolid(true);
        G4LogicalVolume* PolyWrap = lvStore->GetVolume("POLY_WRAP");
        if (PolyWrap) PolyWrap->SetVisAttributes(PolyWrapVa);

        G4VisAttributes *ImageIntensifierVa=new G4VisAttributes(nexus::Red());
        ImageIntensifierVa->SetForceSolid(true);
        G4LogicalVolume* ImageIntensifier = lvStore->GetVolume("Image-Intensifier");
        if (ImageIntensifier) ImageIntensifier->SetVisAttributes(ImageIntensifierVa);

        // Scoring planes are physically only 10 um thick.  Give them their
        // own opaque, high-contrast style and force the circular edge to be
        // drawn so that they remain identifiable in an otherwise crowded
        // detector view.  These attributes affect visualization only.
        auto* PhotonScoreVa =
            new G4VisAttributes(G4Colour(1.0, 0.0, 1.0, 1.0));
        PhotonScoreVa->SetForceSolid(true);
        PhotonScoreVa->SetForceAuxEdgeVisible(true);
        PhotonScoreVa->SetForceLineSegmentsPerCircle(96);

        G4LogicalVolume* DirectScore =
            lvStore->GetVolume("II_ONE_INCH_SCORE", false);
        if (DirectScore) DirectScore->SetVisAttributes(PhotonScoreVa);

        G4LogicalVolume* PhotocathodeScore =
            lvStore->GetVolume("II_PHOTOCATHODE_SCORE", false);
        if (PhotocathodeScore)
            PhotocathodeScore->SetVisAttributes(PhotonScoreVa);

        G4VisAttributes *FieldRingVa=new G4VisAttributes(nexus::CopperBrownAlpha());
        FieldRingVa->SetForceSolid(true);
        G4LogicalVolume* FieldRing = lvStore->GetVolume("FIELD_RING");
        if (FieldRing) FieldRing->SetVisAttributes(FieldRingVa);

        G4LogicalVolume* Gas = lvStore->GetVolume("GAS");
        G4VisAttributes *GasVa=new G4VisAttributes(nexus::BlueAlpha());
        GasVa->SetForceCloud(true);
        if (Gas) Gas->SetVisAttributes(GasVa);

        G4LogicalVolume* Active = lvStore->GetVolume("ACTIVE");
        if (Active) Active->SetVisAttributes(GasVa);

        G4LogicalVolume* ELGap = lvStore->GetVolume("EL_GAP");
        if (ELGap) ELGap->SetVisAttributes(GasVa);

        // Mesh mother disks and their gas-filled hexagons need separate
        // attributes; otherwise the hexagonal structure inherits an
        // indistinguishable default style when the meshes are enabled.
        auto* MeshVa =
            new G4VisAttributes(G4Colour(0.95, 0.75, 0.05, 1.0));
        MeshVa->SetForceSolid(true);
        MeshVa->SetForceAuxEdgeVisible(true);
        MeshVa->SetForceLineSegmentsPerCircle(96);
        G4LogicalVolume* ELMesh = lvStore->GetVolume("EL_GRID");
        if (ELMesh) ELMesh->SetVisAttributes(MeshVa);

        auto* MeshGasVa =
            new G4VisAttributes(G4Colour(0.1, 0.9, 0.9, 0.35));
        MeshGasVa->SetForceSolid(true);
        MeshGasVa->SetForceAuxEdgeVisible(true);
        G4LogicalVolume* MeshGas = lvStore->GetVolume("MESH_HEX_GAS");
        if (MeshGas) MeshGas->SetVisAttributes(MeshGasVa);

        G4VisAttributes *StaveVa =new G4VisAttributes(nexus::WhiteAlpha());
        StaveVa-> SetForceSolid(true);
        G4LogicalVolume* Tube = lvStore->GetVolume("STAVES");
        if (Tube) Tube->SetVisAttributes(StaveVa);

        G4VisAttributes* fsVa = new G4VisAttributes(nexus::Blue());
        fsVa->SetForceSolid(true);
        G4LogicalVolume* fsLV = lvStore->GetVolume("FS_LENS");
        if (fsLV) fsLV->SetVisAttributes(fsVa);
        G4LogicalVolume* fsL2LV = lvStore->GetVolume("FS_LENS2");
        if (fsL2LV) fsL2LV->SetVisAttributes(fsVa);

        // Bright yellow makes the 1 mm absorbing barrel sleeves easy to
        // distinguish from the blue CaF2 lenses in geometry views.
        G4VisAttributes* LensSleeveVa =
            new G4VisAttributes(nexus::Yellow());
        LensSleeveVa->SetForceSolid(true);
        G4LogicalVolume* LensSleeve =
            lvStore->GetVolume("FS_LENS_SLEEVE");
        if (LensSleeve) LensSleeve->SetVisAttributes(LensSleeveVa);
        G4LogicalVolume* Lens2Sleeve =
            lvStore->GetVolume("FS_LENS2_SLEEVE");
        if (Lens2Sleeve) Lens2Sleeve->SetVisAttributes(LensSleeveVa);

        G4VisAttributes* MirrorVa = new G4VisAttributes(nexus::Blue());
        MirrorVa->SetForceSolid(true);

        G4LogicalVolume* Mirror1 = lvStore->GetVolume("MIRROR");
        if (Mirror1) Mirror1->SetVisAttributes(MirrorVa);

        G4LogicalVolume* Mirror2 = lvStore->GetVolume("MIRROR2");
        if (Mirror2) Mirror2->SetVisAttributes(MirrorVa);

        G4VisAttributes* MirrorBaffleVa = new G4VisAttributes(nexus::Red());
        MirrorBaffleVa->SetForceSolid(true);
        G4LogicalVolume* MirrorBaffle = lvStore->GetVolume("MIRROR_BAFFLE");
        if (MirrorBaffle) MirrorBaffle->SetVisAttributes(MirrorBaffleVa);

        // The diagnostic focal volume is transparent cyan.  It is distinct
        // from the opaque magenta photon-score disk and from the blue GAS
        // mother volume.
        auto* FocalScanVa =
            new G4VisAttributes(G4Colour(0.0, 1.0, 1.0, 0.15));
        FocalScanVa->SetForceSolid(true);
        FocalScanVa->SetForceAuxEdgeVisible(true);
        FocalScanVa->SetForceLineSegmentsPerCircle(96);
        G4LogicalVolume* FocalScan = lvStore->GetVolume("FOCAL_SCAN");
        if (FocalScan) FocalScan->SetVisAttributes(FocalScanVa);

        auto* ELVa = new G4VisAttributes(G4Colour(0.0, 1.0, 0.0, 1.0));
        ELVa->SetForceSolid(true);
        if (EL_Gate) EL_Gate->SetVisAttributes(ELVa);

        auto* AnodeVa = new G4VisAttributes(G4Colour(0.0, 1.0, 0.0, 1.0));
        AnodeVa->SetForceSolid(true);
        if (Anode) Anode->SetVisAttributes(AnodeVa);

        G4VisAttributes* CathodeVa = new G4VisAttributes(G4Colour(1.0, 0.0, 1.0));
        CathodeVa->SetForceSolid(true);

        G4LogicalVolume* CathodeRingLV = lvStore->GetVolume("CATHODE_RING");
        if (CathodeRingLV) CathodeRingLV->SetVisAttributes(CathodeVa);

        G4LogicalVolume* CathodeMeshLV = lvStore->GetVolume("CATHODE_GRID");
        if (CathodeMeshLV) CathodeMeshLV->SetVisAttributes(CathodeVa);

        G4VisAttributes* NeedleVa = new G4VisAttributes(G4Colour(0, 1.0, 2.0));
        NeedleVa->SetForceSolid(true);

        G4LogicalVolume* needleLV  = lvStore->GetVolume("NEEDLE_BODY");
        if (needleLV) needleLV->SetVisAttributes(NeedleVa);

        G4LogicalVolume* IIRegionShell = lvStore->GetVolume("II_REGION_SHELL");
        if (IIRegionShell) IIRegionShell->SetVisAttributes(VesselVa);

        G4LogicalVolume* IIRegionEndcap = lvStore->GetVolume("II_REGION_ENDCAP");
        if (IIRegionEndcap) IIRegionEndcap->SetVisAttributes(VesselVa);
    }


    void KingCRAB::PrintParam() {
    }


    G4ThreeVector KingCRAB::GenerateVertex(const G4String& region) const
    {
            G4ThreeVector pos;
            if (region == "AD_HOC") {
                pos = specific_vertex_;
            }
            else if((region == "ANODE")){
                pos = anode_gen_->GenerateVertex(VOLUME);
            }
            else if((region == "CATHODE")){
                pos = cathode_gen_->GenerateVertex(VOLUME);
            }
            else if((region == "ACTIVE")){
                pos = active_volume_gen_->GenerateVertex(VOLUME);
            }
            else if (region == "NEEDLE_TIP") {   // [local 2026-11-10]
                if (!needle_tip_)
                    G4Exception("[KingCRAB]", "GenerateVertex()", FatalException,
                                "NEEDLE_TIP requested but /Geometry/KingCRAB/needle_length is 0");
                pos = needle_tip_->GenerateVertex(VOLUME);
            }
            else if (region == "PRACTICE") {
                G4double t = G4UniformRand();

                G4double Lx = 10.0 * mm;
                G4double Ay = 2.0 * mm;
                G4double nwiggles = 3.0;

                G4double x = -0.5 * Lx + Lx * t;
                G4double y = Ay * std::sin(2.0 * pi * nwiggles * t);
                G4double z = 0.0;

                pos = G4ThreeVector(x, y, z);
            }
            else {
                G4Exception("[KingCRAB]", "GenerateVertex()", JustWarning, "Unknown vertex generation region. Setting default region as 0,0,0");
                pos=specific_vertex_;
            }
        return pos;
    }
}
