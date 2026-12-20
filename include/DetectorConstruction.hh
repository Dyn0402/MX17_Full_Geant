#pragma once
// DetectorConstruction.hh
// Builds: He-3 target at origin + 4 identical detector arms at ±X and ±Z.
// Beam axis = +Y (floor to ceiling).

#include "G4VUserDetectorConstruction.hh"
#include "G4LogicalVolume.hh"
#include "G4VPhysicalVolume.hh"
#include "G4ThreeVector.hh"
#include "SimConfig.hh"
#include <map>
#include <string>
#include <array>
#include <vector>

class G4Material;

// Region holding the drift and amplification gas (PAI ionisation, PhysicsList).
inline constexpr const char* kGasRegionName = "GasRegion";

// Per-arm axis info for local-coordinate computation in SteppingAction
struct ArmAxes {
    G4ThreeVector frontFace; // world position of arm front face centre
    G4ThreeVector uHat;      // local u direction in world frame
    G4ThreeVector vHat;      // local v direction in world frame (always +Y)
    G4ThreeVector wHat;      // local w direction in world frame (depth, outward)
};

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
    explicit DetectorConstruction(const SimConfig& cfg);
    ~DetectorConstruction() override = default;

    G4VPhysicalVolume* Construct() override;
    void ConstructSDandField() override;

    // Accessors for SteppingAction
    const std::array<ArmAxes, 5>& GetArmAxes() const { return fArmAxes; }

private:
    void DefineMaterials();
    G4Material* GetMat(const std::string& name) const;
    // Low-pressure ³He cell (--target cell; HANDOFF_SIM.md §5b).
    void BuildCell(G4LogicalVolume* worldLV);
    void BuildSlab(G4LogicalVolume* worldLV);   // --slab (V1 check)
    void BuildLiTarget(G4LogicalVolume* worldLV);  // --target li (LNL)
    void BuildLiShape(G4LogicalVolume* worldLV);   // --target li --shape dome|window
    // --layers / --layer-endcap (TAU3): the stack behind the flat target's backing, in the chamber bore
    void BuildLayers(G4LogicalVolume* vacLV, G4double yBackEnd, G4double rBore, G4double halfLen);
    struct MechBox { std::string name, kind; double fill, c[3], h[3]; };
    std::vector<MechBox> ReadMechanics() const;                // --mechanics: the CAD table
    void BuildTelescopes(G4LogicalVolume* worldLV);            // --telescopes atomki2016
    void BuildMechanics(G4LogicalVolume* worldLV, const std::vector<MechBox>& boxes);
    G4Material* CellMat(const std::string& name);

    const SimConfig& fConfig;
    std::map<std::string, G4Material*> fMats;

    // Sensitive logical volumes (shared across all 4 arms via copy numbers)
    G4LogicalVolume* fDriftGasLV    = nullptr;
    G4LogicalVolume* fAmpGasLV      = nullptr;
    G4LogicalVolume* fPlScintLV     = nullptr;   // SiPM wall scint bar (placed 16×/arm)
    G4LogicalVolume* fLS1LV         = nullptr;   // single 2cm LAB layer
    // Back plastic scints: two bars per arm (L=left/−u, R=right/+u in arm frame)
    // Each placed 4× (copyNo = armID); separate LVs so volume name encodes L/R.
    G4LogicalVolume* fBackScintLLV  = nullptr;
    G4LogicalVolume* fBackScintRLV  = nullptr;

    G4LogicalVolume* fHe3GasLV      = nullptr;   // target gas: nCapture-bias host
    G4LogicalVolume* fCapsuleAlLV   = nullptr;   // --bias-capsule host
    G4LogicalVolume* fSlabLV        = nullptr;   // --bias-slab host
    std::vector<G4LogicalVolume*> fCellWallLVs;  // --bias-wall hosts (thin)
    std::vector<G4LogicalVolume*> fCellThickLVs; // --bias-thick hosts
    G4LogicalVolume* fWorldLV       = nullptr;   // --bias-air host
    // --conv-bias (TAU3) hosts, by group name: backing, layers, wrap, endcap, frame, holder, wall, film
    std::map<std::string, std::vector<G4LogicalVolume*>> fConvBiasLVs;

    std::array<ArmAxes, 5> fArmAxes;
};
