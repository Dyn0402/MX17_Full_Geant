// DetectorConstruction.cc
// 4-arm X17 experiment geometry.
// Beam axis = +Y. Arms at ±X (arm 0,1) and ±Z (arm 2,3).
//
// Stack per arm, inside → out (measured 2026-07-15; depths from the MM
// drift-mylar front face; see GEOMETRY_CHANGE_CHECKLIST.md):
//   MM window layers | MM drift gas (30 mm, scored) | amp gas | resistive paste
//   PCB stack
//   [air]  — gap grows so the SiPM container front lands 11 cm from mylar front
//   SiPM trigger wall: 16 of 20 plastic scint bars (2.5 cm each), scored as
//     "PlasticScint", centered on the STRUCTURE (u=0), read-out window shifted
//     1 bar toward the MM.  3 mm scint centered in a 3.3 cm container.
//   [air, per-arm gap measured 2026-07-17]
//   Plastics: 2× (black-mylar tape envelope | 20×30×2.5cm plastic scint (scored))
//     side-by-side in u, centered on the MM (pinwheel-shifted).
//   [air]
//   LS vessel (STEP "LS X17.step"): 2.6 mm CFRP shell — 45×45 cm slab +
//     funnel + Ø50 mm neck with half-inserted PMT; LAB liquid (scored) fills
//     slab+funnel+neck and bulges the slab faces (6.5 L fill).  Surveyed
//     2026-07-17: per-arm depth (flat slab face from SiPM back), per-arm
//     height offset, VERTICAL (PMT up) on B/C, HORIZONTAL (PMT +u) on A/D.

#include "DetectorConstruction.hh"
#include "SensitiveDetector.hh"
#include "NCaptureBiasingOperator.hh"
#include "MX17ModuleGeometry.hh"
#include "GasProperties.hh"
#include "G4Region.hh"

#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4Isotope.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Trd.hh"
#include "RoomBuilder.hh"
#include "G4Ellipsoid.hh"
#include "G4Polycone.hh"
#include "G4UnionSolid.hh"
#include "G4Transform3D.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4VisAttributes.hh"
#include "G4Color.hh"
#include "G4SDManager.hh"
#include "G4UserLimits.hh"

#include <stdexcept>
#include <fstream>
#include <map>
#include <cmath>
#include <sstream>
#include <vector>
#include <utility>
#include <algorithm>
#include <tuple>

DetectorConstruction::DetectorConstruction(const SimConfig& cfg)
    : G4VUserDetectorConstruction(), fConfig(cfg) {}

// ─────────────────────────────────────────────────────────────────────────────
void DetectorConstruction::DefineMaterials() {
    G4NistManager* nist = G4NistManager::Instance();

    // --ts-h: Geant4 selects S(a,b) by element name; hydrogen bound in polymers behaves like that of polyethylene
    G4Element* elH  = fConfig.tsHydrogen ? new G4Element("TS_H_of_Polyethylene", "H", 1., 1.00794*g/mole) : nist->FindOrBuildElement("H");
    if (fConfig.tsHydrogen) {
        auto* pvt = new G4Material("PVT_tsH", 1.032*g/cm3, 2);
        pvt->AddElement(elH, 0.085); pvt->AddElement(nist->FindOrBuildElement("C"), 0.915);
        fMats["PVT_tsH"] = pvt;
    }
    G4Element* elC  = nist->FindOrBuildElement("C");
    G4Element* elN  = nist->FindOrBuildElement("N");
    G4Element* elO  = nist->FindOrBuildElement("O");
    G4Element* elSi = nist->FindOrBuildElement("Si");
    G4Element* elCl = nist->FindOrBuildElement("Cl");

    // ── Counting gases, all from GasProperties (ideal gas at 20 C, 1 atm) ──
    // Fixed 2026-10-15 (ported from MX17_Geant e17c72c): densities used to be
    // 0 C STP values on materials declared at 293.15 K (every gas 7.3 % too
    // dense), and the volume fractions were passed to AddMaterial, which takes
    // mass fractions.  See GasProperties.hh.
    {
        std::map<std::string, G4Material*> component;
        for (const auto& c : gas::Components()) {
            auto* m = new G4Material(c.material, gas::ComponentDensity(c.name)*g/cm3,
                                     static_cast<G4int>(c.atoms.size()), kStateGas,
                                     gas::kTemperatureK*kelvin, gas::pressurePa*pascal);
            for (const auto& [el, n] : c.atoms) m->AddElement(nist->FindOrBuildElement(el), n);
            component[c.name] = m;
        }
        for (const auto& mix : gas::Mixtures()) {
            if (mix.parts.size() == 1) {            // PureAr, PureIso, ...
                fMats[mix.name] = component.at(mix.parts[0].first);
                continue;
            }
            auto* m = new G4Material(mix.name, gas::MixtureDensity(mix)*g/cm3,
                                     static_cast<G4int>(mix.parts.size()), kStateGas,
                                     gas::kTemperatureK*kelvin, gas::pressurePa*pascal);
            for (std::size_t i = 0; i < mix.parts.size(); ++i)
                m->AddMaterial(component.at(mix.parts[i].first), gas::MassFraction(mix, i));
            fMats[mix.name] = m;
        }
    }

    // ── He-3 gas at 500 bar ──────────────────────────────────
    {
        auto* isoHe3 = new G4Isotope("He3_iso", 2, 3, 3.0160293*g/mole);
        auto* elHe3  = new G4Element("Helium3_elem", "3He", 1);
        elHe3->AddIsotope(isoHe3, 1.0);
        auto* m = new G4Material("He3Gas_500bar", 62.7e-3*g/cm3, 1,
                                  kStateGas, 293.15*kelvin, 500*atmosphere);
        m->AddElement(elHe3, 1);
        fMats["He3Gas"] = m;
    }

    // ── Structural / detector materials ─────────────────────
    {
        auto* m = new G4Material("CFRP", 1.55*g/cm3, 3);
        m->AddElement(elC, 0.8968); m->AddElement(elH, 0.0207); m->AddElement(elO, 0.0826);
        fMats["CFRP"] = m;
    }
    {
        auto* m = new G4Material("ResistivePaste", 1.4*g/cm3, 3);
        m->AddElement(elC, 0.65); m->AddElement(elH, 0.08); m->AddElement(elO, 0.27);
        fMats["ResistivePaste"] = m;
    }
    {
        auto* m = new G4Material("FR4", 1.85*g/cm3, 4);
        m->AddElement(elSi, 0.2805); m->AddElement(elO, 0.4195);
        m->AddElement(elC,  0.2750); m->AddElement(elH, 0.0250);
        fMats["FR4"] = m;
    }
    {
        auto* m = new G4Material("Rohacell51", 0.052*g/cm3, 4);
        m->AddElement(elC, 0.5783); m->AddElement(elH, 0.0602);
        m->AddElement(elN, 0.1687); m->AddElement(elO, 0.1928);
        fMats["Rohacell51"] = m;
    }
    {
        auto* m = new G4Material("LAB_LiqScint", 0.86*g/cm3, 2);
        m->AddElement(elC, 0.8780); m->AddElement(elH, 0.1220);
        fMats["LAB"] = m;
    }
    // Black mylar tape: used for trigger scint wall wrapping and back scint wrapping.
    // PET (polyethylene terephthalate), density 1.38 g/cm3.
    // Black dye negligible for radiation; treated as pure PET.
    fMats["BlackMylar"] = nist->FindOrBuildMaterial("G4_MYLAR");
}

G4Material* DetectorConstruction::GetMat(const std::string& name) const {
    auto it = fMats.find(name);
    if (it == fMats.end())
        throw std::runtime_error("DetectorConstruction: unknown material '" + name + "'");
    return it->second;
}

// ─────────────────────────────────────────────────────────────────────────────
G4VPhysicalVolume* DetectorConstruction::Construct() {
    DefineMaterials();

    G4NistManager* nist = G4NistManager::Instance();
    G4Material* matAir    = nist->FindOrBuildMaterial("G4_AIR");
    G4Material* matMylar  = nist->FindOrBuildMaterial("G4_MYLAR");
    G4Material* matAl     = nist->FindOrBuildMaterial("G4_Al");
    G4Material* matKapton = nist->FindOrBuildMaterial("G4_KAPTON");
    G4Material* matCu     = nist->FindOrBuildMaterial("G4_Cu");
    G4Material* matSteel  = nist->FindOrBuildMaterial("G4_STAINLESS-STEEL");
    G4Material* matGas    = GetMat(fConfig.gas);
    G4Material* matPlScint= fConfig.tsHydrogen ? GetMat("PVT_tsH") : nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
    G4Material* matBlkMylar = GetMat("BlackMylar");

    fMats["_Gas"] = matGas;

    // ── MM + readout stack (shared description, MX17_Geant/shared/) ──────────
    // Built once; the pieces are placed per arm below. tMM / tPCB keep their
    // historical meaning for the depth-chain arithmetic.

    // SiPM trigger wall: bare plastic scint bar (2.5 cm wide, 50 cm long)
    G4double tSipmScint = fConfig.sipm_scint_thick_cm * cm;  // 3 mm active depth

    // LS vessel (STEP "LS X17.step"; see SimConfig.hh note).  Vessel local
    // frame: x = u (slab width), y = v (long axis, neck at +v), z = w (depth).
    G4double lsUo   = fConfig.ls_slab_u_cm     * cm / 2;  // slab outer half-width
    G4double lsVo   = fConfig.ls_slab_v_cm     * cm / 2;  // slab outer half-length
    G4double lsTo   = fConfig.ls_slab_thick_cm * cm / 2;  // slab outer half-thickness
    G4double lsWall = fConfig.ls_wall_mm       * mm;      // CFRP wall
    G4double lsFunL = fConfig.ls_funnel_len_cm * cm;      // funnel length
    G4double lsNkL  = fConfig.ls_neck_len_cm   * cm;      // neck length
    G4double lsNkR  = fConfig.ls_neck_r_cm     * cm;      // neck outer radius
    // Interior (liquid) dims: outer shrunk by the wall
    G4double lsUi   = lsUo - lsWall;
    G4double lsTi   = lsTo - lsWall;
    G4double lsNkRi = lsNkR - lsWall;
    G4double lsSlabInHV  = lsVo - lsWall/2;   // interior slab half-length (v)
    G4double lsSlabInCen = lsWall/2;          // its centre offset toward the neck
    // PMT: window inserted ls_pmt_insert_frac into the neck
    G4double pmtR     = fConfig.ls_pmt_r_cm     * cm;
    G4double pmtGlass = fConfig.ls_pmt_glass_mm * mm;
    G4double pmtIns   = fConfig.ls_pmt_insert_frac * lsNkL;
    G4double pmtOut   = std::max(0.0, fConfig.ls_pmt_len_cm * cm - pmtIns);
    G4double pmtFaceV = lsVo + lsFunL + pmtIns;   // PMT window plane (from slab centre)
    // Interior funnel: the outer loft shrunk by the wall, truncated one wall
    // thickness before the neck so the funnel's square end keeps CFRP at the
    // corners; a round stub bridges from there to the PMT window.
    G4double stubStartV = lsVo + lsFunL - lsWall;
    G4double funSlopeU  = (lsUi - lsNkRi) / lsFunL;
    G4double funSlopeT  = (lsNkRi - lsTi) / lsFunL;
    G4double iFunHL = (lsFunL - lsWall) / 2;           // interior funnel half-length
    G4double iFunU2 = lsNkRi + funSlopeU * lsWall;     // half-width at its narrow end
    G4double iFunT2 = lsNkRi - funSlopeT * lsWall;     // half-thickness at its narrow end
    // Bulge: the fill volume exceeds the flat interior; the excess is carried
    // by two ellipsoidal domes on the slab faces (height solved from volume).
    G4double vSlabIn = (2*lsUi) * (2*lsSlabInHV) * (2*lsTi);
    G4double fA1 = (2*lsUi)*(2*lsTi), fA2 = (2*iFunU2)*(2*iFunT2);
    G4double fAm = (lsUi + iFunU2) * (lsTi + iFunT2);
    G4double vFunIn  = (2*iFunHL)/6.0 * (fA1 + 4*fAm + fA2);   // prismatoid
    G4double vStubIn = pi * lsNkRi*lsNkRi * (pmtFaceV - stubStartV);
    G4double vFill   = fConfig.ls_fill_liters * 1000.0 * cm3;
    G4double hCap    = std::max(0.5*mm,
        (vFill - vSlabIn - vFunIn - vStubIn) / 2.0 / (2.0/3.0 * pi * lsUi * lsSlabInHV));

    // Plastic scint wrapping: tape (outer) → Al foil → PVT
    G4double tTape    = fConfig.backscint_tape_um * um;  // 200 µm black mylar
    G4double tBscAl   = fConfig.backscint_al_um   * um;  // 20 µm Al foil

    // ── Half-sizes in arm local frame (u, v) ────────────────
    G4double mmU_hf  = fConfig.mm_size_u_cm    * cm / 2;
    G4double mmV_hf  = fConfig.mm_size_v_cm    * cm / 2;

    // SiPM bar half-sizes
    G4double sipmBar_hu = fConfig.sipm_bar_width_cm * cm / 2;  // 1.25 cm
    G4double sipmBar_hv = fConfig.sipm_size_v_cm    * cm / 2;  // 25 cm
    G4double sipmBar_hw = tSipmScint / 2;

    // Plastic bar: PVT wrapped in Al foil then black mylar tape
    // --big-plastic: one oversized slab per arm in place of the two bars.
    const bool bigPl = fConfig.bigPlastic_u_cm > 0;
    G4double bsc_u  = (bigPl ? fConfig.bigPlastic_u_cm     : fConfig.backscint_u_cm)     * cm;
    G4double bsc_v  = (bigPl ? fConfig.bigPlastic_v_cm     : fConfig.backscint_v_cm)     * cm;
    G4double bsc_th = (bigPl ? fConfig.bigPlastic_thick_cm : fConfig.backscint_thick_cm) * cm;
    G4double bsc_gap= fConfig.backscint_gap_cm   * cm;
    // Al envelope half-sizes (Al foil directly on scint surface)
    G4double bscAl_hu = (bsc_u  + 2*tBscAl) / 2;
    G4double bscAl_hv = (bsc_v  + 2*tBscAl) / 2;
    G4double bscAl_hw = (bsc_th + 2*tBscAl) / 2;
    // Tape envelope half-sizes (outer, wraps Al+scint)
    G4double bscTape_hu = (bsc_u  + 2*tBscAl + 2*tTape) / 2;
    G4double bscTape_hv = (bsc_v  + 2*tBscAl + 2*tTape) / 2;
    G4double bscTape_hw = (bsc_th + 2*tBscAl + 2*tTape) / 2;
    // --plastic-shield MAT:mm — neutron absorber wrapped around each plastic
    G4double tBscSh = 0.0;
    std::string bscShMat;
    if (!fConfig.plasticShield.empty()) {
        auto c = fConfig.plasticShield.find(':');
        if (c == std::string::npos)
            throw std::runtime_error("--plastic-shield: expected MAT:mm");
        bscShMat = fConfig.plasticShield.substr(0, c);
        tBscSh   = std::stod(fConfig.plasticShield.substr(c + 1)) * mm;
    }

    // ── World volume ─────────────────────────────────────────
    // Per-axis MM front-face distances (target at mylar-box centre) and the
    // per-arm tangential pinwheel shift.  Arm order: 0=D(+X) 1=B(−X) 2=A(+Z) 3=C(−Z).
    G4double distX     = fConfig.mm_distance_x_cm * cm;
    G4double distZ     = fConfig.mm_distance_z_cm * cm;
    G4double distMax   = std::max(distX, distZ);

    // ── Depth chain (all measured from the MM drift-mylar front face) ────────
    MX17::Materials mmMats;
    mmMats.mylar    = matMylar;
    mmMats.al       = matAl;
    mmMats.kapton   = matKapton;
    mmMats.cu       = matCu;
    mmMats.steel    = matSteel;
    mmMats.fr4      = GetMat("FR4");
    mmMats.resPaste = GetMat("ResistivePaste");
    mmMats.rohacell = GetMat("Rohacell51");
    mmMats.gas      = matGas;
    // As-built module (shared spec). The window bulge is disabled here: the
    // terraced-dome model is square, and its outer terraces would falsely
    // collide with the neighbouring arm's window flange in the pinwheel — the
    // real (round-edged) dome clears it. Bulge matters for single-module
    // transmission studies (MX17_Geant); in-gas path length here is unaffected.
    MX17::ModuleSpec mmSpec = MX17::AsBuiltSpec(/*bulgeSag_mm=*/0.0);
    // Front-end M1 cards off: they straddle the board edge out to 260.4 mm
    // from the active axis, which interpenetrates the neighbouring arm's
    // window flange at the surveyed arm distances (CAD-vs-survey clash; the
    // real assembly fits — see MX17_Full_Geant/docs/HANDOFF_ARM_GEOMETRY.md).
    // Peripheral material, outside every beam path.
    mmSpec.feThick_mm = 0.0;
    MX17::Module mmModule = MX17::BuildModule(mmSpec, mmMats);
    fDriftGasLV = mmModule.driftGasLV;
    fAmpGasLV   = mmModule.ampGasLV;
    fGasLVs[0] = {fDriftGasLV};
    fGasLVs[1] = {fAmpGasLV};
    // --drift-gaps: arms whose gap differs from the frame height get a module of their own (sim arm order D B A C).
    std::map<int, MX17::Module> armModule;
    for (int i = 0; i < 4; ++i) {
        const double g = fConfig.mm_drift_gap_mm[i];
        if (g <= 0.0 || g == mmSpec.drift_mm) continue;
        MX17::ModuleSpec s = mmSpec;
        s.drift_mm      = g;
        s.flangeGap_mm += mmSpec.drift_mm - g;
        // the frame and its cage boards take the height of the gap; the last field-cage ring (25-30 mm above the mesh)
        // must stay on the board, so a shorter gap closes the ring pitch (passive copper outside the active area)
        if (s.cageRingN > 1)
            s.cageRingPitch_mm = std::min(s.cageRingPitch_mm,
                (g - s.cageRing1_mm - s.cageRingW_mm) / (s.cageRingN - 1));
        if (s.flangeGap_mm <= 0.0)
            throw std::runtime_error("--drift-gaps: the cathode would pass the window");
        MX17::Module m = MX17::BuildModule(s, mmMats);
        if (std::abs(m.mmDepth - mmModule.mmDepth) > 1e-6*mm)
            throw std::runtime_error("--drift-gaps: the mesh plane moved");
        fGasLVs[0].push_back(m.driftGasLV);
        fGasLVs[1].push_back(m.ampGasLV);
        armModule.emplace(i, std::move(m));
        G4cout << "  Drift gap    : arm " << i << " (" << "DBAC"[i] << ") " << g << " mm, window-cathode gap "
               << s.flangeGap_mm << " mm" << G4endl;
    }

    G4double tMM   = mmModule.mmDepth;
    G4double tPCB  = mmModule.readoutDepth;
    G4double mmPcbBack   = tMM + tPCB;                                  // ≈ 3.60 cm
    // SiPM wall: container front measured 11 cm from mylar; scint plane centered.
    G4double sipmFront   = fConfig.sipm_front_from_mylar_cm * cm;       // 11 cm
    G4double sipmContD   = fConfig.sipm_container_depth_cm  * cm;       // 3.3 cm
    G4double sipmScintW  = sipmFront + sipmContD / 2.0;                 // scint depth (center)
    G4double sipmBack    = sipmFront + sipmContD;                       // container back
    // Plastics + LS vessel: per-arm depths (measured 2026-07-17 from the SiPM
    // container back; arm order 0=D 1=B 2=A 3=C).  The LS reference plane is
    // the FLAT slab front face — the front bulge apex sits hCap closer in.
    G4double plasticEnvD = 2 * (bscTape_hw + tBscSh);                  // wrapped-bar depth
    G4double plasticWA[4], lsSlabFrontA[4];
    G4double stackDepth = 0.0;                                          // outermost extent
    for (int i = 0; i < 4; ++i) {
        G4double pf = sipmBack + (fConfig.july ? fConfig.julyPl_cm : fConfig.gap_sipm_to_plastic_cm[i]) * cm;   // --july: bars outside the liquid cells
        plasticWA[i]    = pf + plasticEnvD / 2.0;                       // plastics centre depth
        lsSlabFrontA[i] = sipmBack + (fConfig.july ? fConfig.julyLs_cm : fConfig.ls_front_from_sipm_back_cm[i]) * cm;
        stackDepth = std::max({stackDepth, lsSlabFrontA[i] + 2*lsTo + hCap, pf + plasticEnvD});
    }

    G4double lsVExtent   = lsVo + lsFunL + lsNkL + pmtOut;  // vessel+PMT reach along v
    G4double worldHalfXZ = distMax + stackDepth + 5.0*cm;
    G4double worldHalfY  = std::max({sipmBar_hv, lsVExtent, bscTape_hv}) + 5.0*cm;
    if (fConfig.cellTarget) {
        // The cell and (ILL beam) the gun plane upstream of it must fit along Y.
        G4double yLo = fConfig.cellYw_mm*mm - fConfig.cellRingThick_mm*mm
                     - fConfig.cellScraperT_mm*mm
                     - (fConfig.illBeam ? fConfig.illGunDist_mm*mm : 0.0);
        G4double yHi = (fConfig.cellYw_mm + fConfig.cellLength_mm)*mm + 30.0*mm;
        worldHalfY = std::max({worldHalfY, std::abs(yLo) + 5.0*cm, std::abs(yHi) + 5.0*cm});
    }
    if (fConfig.liTarget) {   // the chamber and its flanges must fit along Y
        const G4double tF = std::stod(fConfig.liFlange.substr(fConfig.liFlange.find(':') + 1)) * mm;
        worldHalfY = std::max(worldHalfY, fConfig.liChamberHalfLen_mm*mm + tF + 5.0*cm);
    }

    if (fConfig.cosmic) {   // the muon plane must sit inside the world
        const G4double need = std::max(fConfig.cosmicHeight_mm, fConfig.cosmicPlane_mm / 2) * mm
                              + 10.0*cm;
        worldHalfXZ = std::max(worldHalfXZ, need);
        worldHalfY  = std::max(worldHalfY,  need);
    }
    // --mechanics: the passive arm mechanics must fit in the world (the corner posts reach 475 mm upstream)
    std::vector<MechBox> mech;
    if (!fConfig.mechanicsFile.empty()) {
        mech = ReadMechanics();
        for (const auto& b : mech) {
            worldHalfXZ = std::max({worldHalfXZ, (std::abs(b.c[0]) + b.h[0]) * mm + 5.0*cm,
                                    (std::abs(b.c[2]) + b.h[2]) * mm + 5.0*cm});
            worldHalfY  = std::max(worldHalfY, (std::abs(b.c[1]) + b.h[1]) * mm + 5.0*cm);
        }
    }
    if (fConfig.gunStart_cm < 1e8) worldHalfY = std::max(worldHalfY, std::abs(fConfig.gunStart_cm)*cm + 5.*cm);
    if (!fConfig.roomFile.empty()) { worldHalfXZ = 640.*cm; worldHalfY = 720.*cm; }
    auto* worldBox = new G4Box("World", worldHalfXZ, worldHalfY, worldHalfXZ);
    auto* worldLV  = new G4LogicalVolume(worldBox, matAir, "World");
    fWorldLV = worldLV;
    worldLV->SetVisAttributes(G4VisAttributes::GetInvisible());
    auto* worldPV  = new G4PVPlacement(nullptr, G4ThreeVector(), worldLV,
                                        "World", nullptr, false, 0, true);

    // ── He-3 pressurised capsule at origin ───────────────────
    // Source geometry: STEP file "MASTINU X17 HPRV 00 01 (Cylinder D20 L40 mm)"
    // Polycone axis = local Z; the placement rotation maps local Z onto the
    // world Y beam axis.  NOSE-FIRST mounting (2026-07-23 audit): rotateX(+90°)
    // in the (passive) G4PVPlacement convention maps local +z → world +y, so
    // the domed tip (local z = −35 mm) faces the incoming beam and the
    // neck/valve (local z = +51 mm) points downstream.
    // History: the geometry was valve-first from 2026-06-10 (86d557b) through
    // 2026-07-23 — an inherited rotateX(-90°) from the symmetric-G4Tubs era.
    // The audit confirmed the real capsule is mounted tip-into-beam; every
    // result produced before this commit used valve-first (Al capture rate
    // ×1.8 too high).  See docs/al_gamma_yield_check/RESULT.md.
    //
    // Gas bore:   r=10 mm cylinder (±20 mm) + lower hemispherical end +
    //             conical fill channel up the neck to the Ø1.5 mm valve bore
    // Al vessel:  STEP-derived outer profile, z=−35 mm (tip) to z=+51 mm (valve top)
    //             barrel OD 21.2 mm; shoulder taper into the Ø7 mm neck/valve
    // CFRP wrap:  900 µm over the Al outer surface
    // (gas/Al/CFRP profiles extracted by axial sectioning of the STEP solid;
    //  kept in sync with scripts/plot_geometry.py)

    if (fConfig.cellTarget) {
        BuildCell(worldLV);
    } else if (fConfig.liTarget) {
        BuildLiTarget(worldLV);
    } else if (!fConfig.slab.empty()) {
        BuildSlab(worldLV);
    } else {
    auto* capRot = new G4RotationMatrix();
    capRot->rotateX(+90.*deg);   // nose-first: local +z (valve) → world +y

    // ── Gas cavity polycone (full STEP-derived interior) ─────
    // He-3 fills the r=10 mm bore (±20 mm), the lower hemispherical end,
    // and the conical fill channel up the neck, necking to the Ø1.5 mm
    // valve bore (r=0.75 mm) at the top.  Profile extracted from the STEP
    // cavity by axial sectioning (see scripts/plot_geometry.py); nests
    // inside the Al vessel with a ≥0.6 mm wall everywhere.
    static const G4int nGas = 23;
    static const G4double zGas[nGas] = {
        -29.500*mm, -28.000*mm, -26.000*mm, -24.000*mm, -22.000*mm,
        -20.000*mm, -15.000*mm,  -5.000*mm,   5.000*mm,  15.000*mm,
         20.000*mm,  22.000*mm,  24.000*mm,  26.000*mm,  28.000*mm,
         30.000*mm,  32.000*mm,  34.000*mm,  36.000*mm,  38.000*mm,
         40.000*mm,  44.000*mm,  50.700*mm
    };
    static const G4double roGas[nGas] = {
          0.001*mm,   6.000*mm,   8.000*mm,   9.165*mm,   9.798*mm,
         10.000*mm,  10.000*mm,  10.000*mm,  10.000*mm,  10.000*mm,
         10.000*mm,   9.798*mm,   9.165*mm,   8.000*mm,   6.299*mm,
          4.842*mm,   3.660*mm,   2.711*mm,   1.967*mm,   1.410*mm,
          1.026*mm,   0.750*mm,   0.750*mm
    };
    static const G4double riGas[nGas] = {
        0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,
        0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.
    };

    G4double rgP[nGas]; for (G4int i = 0; i < nGas; ++i) rgP[i] = fConfig.pubCapsule ? roGas[i]*1.08 : roGas[i];
    auto* he3Solid = new G4Polycone("He3Gas", 0, 360.*deg, nGas, zGas, riGas, rgP);
    auto* he3LV    = new G4LogicalVolume(he3Solid, GetMat("He3Gas"), "He3Gas");
    fHe3GasLV = he3LV;   // remembered for the nCapture cross-section biasing
    he3LV->SetVisAttributes(new G4VisAttributes(G4Color(0.6, 0.9, 1.0, 0.4)));
    he3LV->SetUserLimits(new G4UserLimits(1.0*mm));

    // ── Aluminium vessel polycone (full STEP-derived profile) ─
    // Outer wall sectioned from the STEP at successive z levels; tip at
    // z=−35 mm, barrel OD 21.2 mm (±20 mm), shoulder taper into the
    // Ø7 mm neck/valve (z up to +51 mm).  Matches scripts/plot_geometry.py.
    static const G4int nAl = 29;
    static const G4double zVessel[nAl] = {
        -35.000*mm, -34.000*mm, -33.000*mm, -31.000*mm, -29.000*mm,
        -27.000*mm, -25.000*mm, -23.000*mm, -21.000*mm, -20.000*mm,
        -15.000*mm,  -5.000*mm,   5.000*mm,  15.000*mm,  20.000*mm,
         21.000*mm,  23.000*mm,  25.000*mm,  27.000*mm,  29.000*mm,
         31.000*mm,  33.000*mm,  35.000*mm,  37.000*mm,  39.000*mm,
         40.000*mm,  45.000*mm,  50.000*mm,  51.000*mm
    };
    static const G4double roAl[nAl] = {
          0.000*mm,   3.803*mm,   5.287*mm,   7.206*mm,   8.480*mm,
          9.375*mm,   9.994*mm,  10.386*mm,  10.600*mm,  10.600*mm,
         10.600*mm,  10.600*mm,  10.600*mm,  10.600*mm,  10.600*mm,
         10.600*mm,  10.386*mm,   9.994*mm,   9.375*mm,   8.480*mm,
          7.206*mm,   5.747*mm,   4.708*mm,   4.015*mm,   3.621*mm,
          3.500*mm,   3.500*mm,   3.500*mm,   3.500*mm
    };
    static const G4double riAl[nAl] = {
        0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,
        0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.
    };

    G4Material* matVessel = fConfig.disableAlCapsule
                                ? nist->FindOrBuildMaterial("G4_Galactic")
                                : matAl;
    G4double raP[nAl]; for (G4int i = 0; i < nAl; ++i) raP[i] = fConfig.pubCapsule ? roAl[i]*11.3/10.6 : roAl[i];
    if (fConfig.pubCapsule) G4cout << "  --pub-capsule: bore " << 2*rgP[6]/mm << " mm, liner " << 2*raP[10]/mm << " mm" << G4endl;
    auto* alSolid = new G4Polycone("He3Cap_Al", 0, 360.*deg, nAl, zVessel, riAl, raP);
    auto* alLV    = new G4LogicalVolume(alSolid, matVessel, "He3Cap_Al");
    fCapsuleAlLV  = alLV;   // --bias-capsule host
    alLV->SetVisAttributes(new G4VisAttributes(G4Color(0.7, 0.7, 0.7, 0.8)));

    // ── CFRP wrap polycone (Al outer + 0.9 mm) ───────────────
    static const G4double roCFRP[nAl] = {
          0.000*mm,   4.703*mm,   6.187*mm,   8.106*mm,   9.380*mm,
         10.275*mm,  10.894*mm,  11.286*mm,  11.500*mm,  11.500*mm,
         11.500*mm,  11.500*mm,  11.500*mm,  11.500*mm,  11.500*mm,
         11.500*mm,  11.286*mm,  10.894*mm,  10.275*mm,   9.380*mm,
          8.106*mm,   6.647*mm,   5.608*mm,   4.915*mm,   4.521*mm,
          4.400*mm,   4.400*mm,   4.400*mm,   4.400*mm
    };
    // --wrap-mm: another wrap thickness, same rule as drawn (radially over the Al, nothing added on the axis at the tip)
    G4double roWrap[nAl];
    for (G4int i = 0; i < nAl; ++i) roWrap[i] = roCFRP[i] > 0. ? roCFRP[i] + (fConfig.wrap_mm - 0.9)*mm + (raP[i] - roAl[i]) : 0.;
    if (fConfig.wrap_mm != 0.9) G4cout << "  --wrap-mm: capsule wrap " << fConfig.wrap_mm << " mm, barrel diameter " << 2*roWrap[10]/mm << " mm" << G4endl;

    G4Material* wrapMat = GetMat("CFRP");
    if (fConfig.cfrpScale != 1.) {
        auto* m = new G4Material("CFRPWrapScaled", wrapMat->GetDensity() * fConfig.cfrpScale, 1);
        m->AddMaterial(wrapMat, 1.); wrapMat = m;
        G4cout << "  --cfrp-scale: capsule wrap density " << m->GetDensity() / (g/cm3) << " g/cm3" << G4endl;
    }
    std::vector<G4double> wz(zVessel, zVessel + nAl), wr(roWrap, roWrap + nAl);
    if (!fConfig.wrapProfile.empty()) {      // --wrap-profile: may extend beyond the liner
        std::ifstream in(fConfig.wrapProfile); double a, b; wz.clear(); wr.clear();
        while (in >> a >> b) { wz.push_back(a*mm); wr.push_back(b*mm); }
        if (wz.size() < 3) G4Exception("DetectorConstruction", "wrapProfile", FatalException, ("cannot read " + fConfig.wrapProfile).c_str());
        G4cout << "  --wrap-profile: " << wz.size() << " planes, z " << wz.front()/mm << " to " << wz.back()/mm << " mm" << G4endl;
    }
    const std::vector<G4double> wi(wz.size(), 0.);
    auto* wrapS0 = new G4Polycone("w0", 0, 360.*deg, (G4int)wz.size(), wz.data(), wi.data(), wr.data());
    if (fConfig.wrapBr_g > 0.) {      // --wrap-br-g: this mass of bromine added to the wrap (ref3: 0.4 g, 0.3-0.6, if it is spread over the aluminium's length)
        const G4double V = wrapS0->GetCubicVolume() - alSolid->GetCubicVolume(), m0 = wrapMat->GetDensity() * V, mb = fConfig.wrapBr_g * g;
        auto* m = new G4Material("CFRPWrapBr", (m0 + mb) / V, 2); m->AddMaterial(wrapMat, m0 / (m0 + mb)); m->AddElement(G4NistManager::Instance()->FindOrBuildElement("Br"), mb / (m0 + mb)); wrapMat = m;
        G4cout << "  --wrap-br-g: wrap " << m0 / g << " g + bromine " << fConfig.wrapBr_g << " g" << G4endl;
    }
    G4cout << "  WRAP mass " << wrapMat->GetDensity() * (wrapS0->GetCubicVolume() - alSolid->GetCubicVolume()) / g << " g" << G4endl;
    auto* cfrpSolid = new G4Polycone("He3Cap_CFRP", 0, 360.*deg, (G4int)wz.size(), wz.data(), wi.data(), wr.data());
    auto* cfrpLV    = new G4LogicalVolume(cfrpSolid, wrapMat, "He3Cap_CFRP");
    cfrpLV->SetVisAttributes(new G4VisAttributes(G4Color(0.15, 0.15, 0.15, 0.9)));

    // Place: CFRP in world, Al inside CFRP, gas inside Al
    if (fConfig.CapsuleMoved()) {
        // active transform: valve (+z local) to +y, then lean, then shift
        const double* q = fConfig.capsulePose;
        const G4ThreeVector up(0., 1., 0.), axis = G4ThreeVector(q[3], 1., q[4]).unit();
        G4RotationMatrix R;
        R.rotateX(-90.*deg);
        if (axis.angle(up) > 0.) R.rotate(axis.angle(up), up.cross(axis));
        new G4PVPlacement(G4Transform3D(R, G4ThreeVector(q[0], q[1], q[2]) * mm),
                          cfrpLV, "He3Cap_CFRP", worldLV, false, 0, true);
        const G4ThreeVector tip = R * G4ThreeVector(0., 0., -35.) + G4ThreeVector(q[0], q[1], q[2]);
        const G4ThreeVector top = R * G4ThreeVector(0., 0., 51.) + G4ThreeVector(q[0], q[1], q[2]);
        G4cout << "  --capsule-pose: tip at " << tip << " mm, valve at " << top << " mm" << G4endl;
    } else {
        new G4PVPlacement(capRot, G4ThreeVector(), cfrpLV, "He3Cap_CFRP", worldLV, false, 0, true);
    }
    new G4PVPlacement(nullptr, G4ThreeVector(), alLV,  "He3Cap_Al",   cfrpLV,  false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), he3LV, "He3Gas",      alLV,    false, 0, true);

    G4cout << "\n=== X17 Full-Experiment Geometry ===" << G4endl;
    G4cout << "  Beam axis    : +Y" << G4endl;
    G4cout << "  He-3 target  : r=10 mm bore, L=40 mm + dome + neck fill channel, 500 bar" << G4endl;
    G4cout << "  Al vessel    : STEP profile, z=-35 to +51 mm (tip to valve)" << G4endl;
    G4cout << "  Capsule mount: NOSE-FIRST (tip at y=-35 mm faces the beam, "
              "valve at y=+51 mm downstream)" << G4endl;
    }   // capsule
    G4cout << "  Gas mixture  : " << fConfig.gas
           << "  (rho=" << matGas->GetDensity()/(mg/cm3) << " mg/cm3)" << G4endl;
    {   // Volume fractions, so every log states the gas it ran (2026-12-17: the n_TOF
        // libraries until then ran "ArIso" = 95/5, while the n_TOF gas is 90/10).
        G4cout << "  Gas (vol.)   :";
        for (const auto& [c, f] : gas::FindMixture(fConfig.gas).parts)
            G4cout << " " << c << " " << f;
        G4cout << "  at " << gas::kTemperatureK << " K, " << gas::pressurePa << " Pa" << G4endl;
    }
    {   // The MX17 module as built (shared/MX17ModuleGeometry.hh), so a frozen binary can be
        // checked against the ground-truth ledger from its own log (added 2026-12-17).
        const auto& s = mmSpec;
        double wMesh = -1.0, meshRho = 0.0;
        for (const auto& pc : mmModule.pieces)
            if (pc.advance && pc.lv->GetName() == "Micromesh") {
                wMesh   = pc.pos.z() - pc.thick / 2.0;
                meshRho = pc.lv->GetMaterial()->GetDensity();
            }
        const G4Material* l3 = G4Material::GetMaterial("MX17PCBCuOuter_L3", false);
        G4cout << "  MX17 module  : window " << s.winMylar_um << " um mylar + " << s.winAl_um
               << " um Al (" << (s.winAlOutside ? "outside" : "drift side") << "), gap "
               << s.flangeGap_mm << " mm; cathode " << s.cathKapton_um << " um kapton + "
               << s.cathCu_um << " um Cu; drift " << s.drift_mm << " mm" << G4endl
               << "                 cage " << s.cageThick_mm << " mm FR4, " << s.cageRingN << " rings "
               << s.cageRingCu_um << " um Cu x " << s.cageRingW_mm << " mm from " << s.cageRing1_mm
               << " mm, pitch " << s.cageRingPitch_mm << " mm" << G4endl
               << "                 mesh wire " << s.meshWire_um << " um open " << s.meshOpen_um
               << " um, " << s.meshThick_um << " um thick, rho_eff " << meshRho/(g/cm3) << " g/cm3"
               << "; amp " << s.amp_um << " um; pillars D " << s.pillarD_mm << " mm on "
               << s.pillarPitch_mm << " mm, " << s.pillarN << "x" << s.pillarN << G4endl
               << "                 ESL strips " << s.pasteStripW_mm*1000 << " on " << s.pasteStripPitch_mm*1000
               << " um, " << s.paste_um << " um thick, " << MX17::ResistStripCount(s) << " strips"
               << (s.patternedResist ? " (real strips)" : " (slab)") << G4endl
               << "                 board: polyimide " << s.pcbKapton_um << " um, Cu";
        for (double t : s.pcbCuThick_um) G4cout << " " << t;
        G4cout << " um, diel";
        for (double t : s.pcbDielThick_um) G4cout << " " << t;
        G4cout << " um, back polyimide " << s.pcbBackKapton_um << " um; L3 outer rho "
               << (l3 ? l3->GetDensity()/(g/cm3) : 0.0) << " g/cm3"
               << (s.patternedReadout ? "; real 512x512 pads" : "; homogenized readout") << G4endl
               << "                 rohacell " << s.rohacell_mm << " mm, back foil " << s.backMylar_um
               << " um mylar + " << s.backAl_um << " um Al, plate " << s.plate_mm << " mm (aperture "
               << s.plateAp_mm << " mm), M1 cards " << s.feThick_mm << " mm, bulge " << s.bulgeSag_mm
               << " mm" << G4endl
               << "                 mesh plane at " << wMesh/mm << " mm behind the window face: "
               << (distX + wMesh)/mm << " mm from the beam axis on B/D, " << (distZ + wMesh)/mm
               << " mm on A/C" << G4endl;
    }
    G4cout << "  Stack depth  : " << stackDepth/cm << " cm" << G4endl;
    G4cout << "  LS vessel    : slab " << 2*lsUo/cm << "x" << 2*lsVo/cm << " cm, "
           << 2*lsTo/mm << " mm + bulge domes h=" << hCap/mm << " mm/side; "
           << "funnel " << lsFunL/cm << " cm; neck r=" << lsNkR/mm << " mm x "
           << lsNkL/cm << " cm, PMT in " << pmtIns/cm << " cm"
           << " (fill target " << fConfig.ls_fill_liters << " L)" << G4endl;

    // ── Helper: create a named logical volume (box) ──────────
    auto MakeLV = [&](const std::string& name, G4double hu, G4double hv,
                       G4double hw, G4Material* mat,
                       const G4Color& col, bool solid=false) -> G4LogicalVolume* {
        auto* box = new G4Box(name, hu, hv, hw);
        auto* lv  = new G4LogicalVolume(box, mat, name);
        auto* vis = new G4VisAttributes(col);
        if (solid) vis->SetForceSolid(true);
        lv->SetVisAttributes(vis);
        return lv;
    };

    // ── Logical volumes ──────────────────────────────────────
    // MM + PCB layers come from the shared module (mmModule.pieces),
    // placed 4× with copy number = arm ID.

    // SiPM trigger wall — one plastic scint bar (2.5 cm wide, 50 cm long),
    // placed 16× per arm along u (copyNo = arm).  Scored as "PlasticScint".
    fPlScintLV = MakeLV("PlasticScint", sipmBar_hu, sipmBar_hv, sipmBar_hw,
                         matPlScint, G4Color(0.9,0.9,0.2,0.7));

    // ── LS vessel (STEP "LS X17.step") ───────────────────────
    // CFRP shell = slab + funnel loft (Trd approximation of the STEP B-spline
    // loft) + neck + two ellipsoid bulge domes; the LAB liquid (scored) is the
    // matching interior union placed as a daughter of the shell; the neck bore
    // beyond the liquid holds the half-inserted PMT.  All solids are built in
    // the arm local frame (x=u, y=v with the neck at +v, z=w).  Placements and
    // boolean displacements below use G4Transform3D, which is the DIRECT
    // (active) transform of the solid — unlike the pRot constructor, which
    // rotates the frame.  kToV turns the Trd/Tubs z-axes onto local +v.
    const G4Transform3D kToV = G4RotateX3D(-90.*deg);

    auto* oSlab = new G4Box("LS_oSlab", lsUo, lsVo, lsTo);
    auto* oFun  = new G4Trd("LS_oFunnel", lsUo, lsNkR, lsTo, lsNkR, lsFunL/2);
    auto* oNeck = new G4Tubs("LS_oNeck", 0, lsNkR, lsNkL/2, 0, twopi);
    auto* oCap  = new G4Ellipsoid("LS_oCap", lsUo, lsVo, hCap);
    G4VSolid* lsShellS = new G4UnionSolid("LS_v1", oSlab, oFun,
        G4Translate3D(0, lsVo + lsFunL/2, 0) * kToV);
    lsShellS = new G4UnionSolid("LS_v2", lsShellS, oNeck,
        G4Translate3D(0, lsVo + lsFunL + lsNkL/2, 0) * kToV);
    lsShellS = new G4UnionSolid("LS_v3", lsShellS, oCap, G4Translate3D(0, 0, +lsTo));
    lsShellS = new G4UnionSolid("LS_Vessel", lsShellS, oCap, G4Translate3D(0, 0, -lsTo));

    // Liquid interior — built in the frame of its first solid (the interior
    // slab, whose centre sits at +lsSlabInCen in the vessel frame; the daughter
    // placement below restores that offset).
    G4double stubHalf = (pmtFaceV - stubStartV) / 2;
    auto* iSlab = new G4Box("LS_iSlab", lsUi, lsSlabInHV, lsTi);
    auto* iFun  = new G4Trd("LS_iFunnel", lsUi, iFunU2, lsTi, iFunT2, iFunHL);
    auto* iStub = new G4Tubs("LS_iStub", 0, lsNkRi, stubHalf, 0, twopi);
    auto* iCap  = new G4Ellipsoid("LS_iCap", lsUi, lsSlabInHV, hCap);
    G4VSolid* lsLiqS = new G4UnionSolid("LS_l1", iSlab, iFun,
        G4Translate3D(0, lsVo + iFunHL - lsSlabInCen, 0) * kToV);
    lsLiqS = new G4UnionSolid("LS_l2", lsLiqS, iStub,
        G4Translate3D(0, stubStartV + stubHalf - lsSlabInCen, 0) * kToV);
    lsLiqS = new G4UnionSolid("LS_l3", lsLiqS, iCap, G4Translate3D(0, 0, +lsTi));
    lsLiqS = new G4UnionSolid("LiqScint_1", lsLiqS, iCap, G4Translate3D(0, 0, -lsTi));

    auto* lsShellLV = new G4LogicalVolume(lsShellS, GetMat("CFRP"), "LS_VesselCFRP");
    lsShellLV->SetVisAttributes(new G4VisAttributes(G4Color(0.15,0.15,0.15,0.9)));
    fLS1LV = new G4LogicalVolume(lsLiqS, GetMat("LAB"), "LiqScint_1");
    fLS1LV->SetVisAttributes(new G4VisAttributes(G4Color(0.3,0.8,0.9,0.4)));

    // PMT bore (air) fills the neck from just past the liquid to just short of
    // the neck opening (0.05 mm insets keep daughter surfaces off the shell
    // boundary; the resulting ~0.1 mm CFRP films are negligible).
    G4double boreLen = lsNkL - pmtIns - 0.1*mm;
    auto* boreS  = new G4Tubs("LS_PMTBore", 0, lsNkRi, boreLen/2, 0, twopi);
    auto* boreLV = new G4LogicalVolume(boreS, matAir, "LS_PMTBoreAir");
    boreLV->SetVisAttributes(G4VisAttributes::GetInvisible());

    // PMT: borosilicate envelope + vacuum, split at the neck opening into an
    // inserted segment (daughter of the bore) and a protruding segment (world).
    G4Material* matPyrex = nist->FindOrBuildMaterial("G4_Pyrex_Glass");
    G4Material* matVac   = nist->FindOrBuildMaterial("G4_Galactic");
    G4double pmtInsHL = boreLen/2 - 0.05*mm;
    auto* pmtInGlassLV = new G4LogicalVolume(
        new G4Tubs("LS_PMTGlassIn", 0, pmtR, pmtInsHL, 0, twopi),
        matPyrex, "LS_PMTGlassIn");
    auto* pmtInVacLV = new G4LogicalVolume(
        new G4Tubs("LS_PMTVacIn", 0, pmtR - pmtGlass, pmtInsHL - pmtGlass, 0, twopi),
        matVac, "LS_PMTVacIn");
    auto* pmtOutGlassLV = new G4LogicalVolume(
        new G4Tubs("LS_PMTGlassOut", 0, pmtR, pmtOut/2, 0, twopi),
        matPyrex, "LS_PMTGlassOut");
    auto* pmtOutVacLV = new G4LogicalVolume(
        new G4Tubs("LS_PMTVacOut", 0, pmtR - pmtGlass, pmtOut/2 - pmtGlass, 0, twopi),
        matVac, "LS_PMTVacOut");
    for (auto* lv : {pmtInGlassLV, pmtOutGlassLV})
        lv->SetVisAttributes(new G4VisAttributes(G4Color(0.75,0.75,0.78,0.8)));
    for (auto* lv : {pmtInVacLV, pmtOutVacLV})
        lv->SetVisAttributes(G4VisAttributes::GetInvisible());

    // Vessel-internal nesting (shared by all four arms)
    new G4PVPlacement(nullptr, G4ThreeVector(0, lsSlabInCen, 0), fLS1LV,
                      "LiqScint_1_in_vessel", lsShellLV, false, 0, true);
    new G4PVPlacement(G4Translate3D(0, pmtFaceV + 0.05*mm + boreLen/2, 0) * kToV,
                      boreLV, "LS_PMTBore_in_vessel", lsShellLV, false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), pmtInGlassLV,
                      "LS_PMTGlassIn_in_bore", boreLV, false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), pmtInVacLV,
                      "LS_PMTVacIn_in_glass", pmtInGlassLV, false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), pmtOutVacLV,
                      "LS_PMTVacOut_in_glass", pmtOutGlassLV, false, 0, true);

    // Back plastic scint bars: tape (outer, 200µm mylar) → Al foil (20µm) → PVT scint
    // Two LVs per component (L/R) so volume name encodes which bar.
    auto* bscTapeLLV = MakeLV("BackScintTapeL", bscTape_hu,bscTape_hv,bscTape_hw,
                               matBlkMylar, G4Color(0.1,0.1,0.1,0.7));
    auto* bscTapeRLV = MakeLV("BackScintTapeR", bscTape_hu,bscTape_hv,bscTape_hw,
                               matBlkMylar, G4Color(0.1,0.1,0.1,0.7));
    auto* bscAlLLV   = MakeLV("BackScintAlL",   bscAl_hu,  bscAl_hv,  bscAl_hw,
                               matAl,       G4Color(0.7,0.7,0.7,0.6));
    auto* bscAlRLV   = MakeLV("BackScintAlR",   bscAl_hu,  bscAl_hv,  bscAl_hw,
                               matAl,       G4Color(0.7,0.7,0.7,0.6));
    fBackScintLLV    = MakeLV("BackScintL",  bsc_u/2,bsc_v/2,bsc_th/2,
                               matPlScint, G4Color(0.9,0.5,0.1,0.8));
    fBackScintRLV    = MakeLV("BackScintR",  bsc_u/2,bsc_v/2,bsc_th/2,
                               matPlScint, G4Color(0.9,0.5,0.1,0.8));

    // Nesting: tape → Al → PVT (all centred at parent origin)
    new G4PVPlacement(nullptr, G4ThreeVector(), bscAlLLV,    "BackScintAlL_in_tape", bscTapeLLV, false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), bscAlRLV,    "BackScintAlR_in_tape", bscTapeRLV, false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), fBackScintLLV,"BackScintL_in_al",    bscAlLLV,   false, 0, true);
    new G4PVPlacement(nullptr, G4ThreeVector(), fBackScintRLV,"BackScintR_in_al",    bscAlRLV,   false, 0, true);
    // Optional neutron shield: the wrapped bar sits inside it
    G4LogicalVolume* bscOutLLV = bscTapeLLV;
    G4LogicalVolume* bscOutRLV = bscTapeRLV;
    if (tBscSh > 0) {
        G4Material* shM = CellMat(bscShMat);
        bscOutLLV = MakeLV("BackScintShieldL", bscTape_hu + tBscSh, bscTape_hv + tBscSh,
                           bscTape_hw + tBscSh, shM, G4Color(0.3,0.6,0.3,0.5));
        bscOutRLV = MakeLV("BackScintShieldR", bscTape_hu + tBscSh, bscTape_hv + tBscSh,
                           bscTape_hw + tBscSh, shM, G4Color(0.3,0.6,0.3,0.5));
        new G4PVPlacement(nullptr, G4ThreeVector(), bscTapeLLV, "BackScintTapeL_in_shield", bscOutLLV, false, 0, true);
        new G4PVPlacement(nullptr, G4ThreeVector(), bscTapeRLV, "BackScintTapeR_in_shield", bscOutRLV, false, 0, true);
        G4cout << "  Plastic neutron shield: " << bscShMat << " " << tBscSh/mm << " mm" << G4endl;
    }

    for (const auto& lvs : fGasLVs)
        for (auto* lv : lvs) lv->SetUserLimits(new G4UserLimits(fConfig.score ? (std::getenv("ROOM_STEP") ? std::atof(std::getenv("ROOM_STEP")) : 2.)*mm : 100.*um));

    // ── SiPM read-out window: which of the 20 bars are instrumented ───────────
    // Bars are centered on the STRUCTURE (u = 0).  The MM sits at local −u
    // (pinwheel shift is along −uHat), so "toward the MM" = −u.  Keep the 16
    // bars whose window centre is offset sipm_readout_shift_bars toward −u:
    // drop 3 bars on the far (+u) side and 1 on the near (−u) side.
    const int    Nb  = fConfig.sipm_n_bars;
    const int    Nr  = fConfig.sipm_n_readout;
    const double bw  = fConfig.sipm_bar_width_cm * cm;
    const double barHalf   = (Nr - 1) / 2.0;
    const double barCenter = (Nb - 1) / 2.0 - fConfig.sipm_readout_shift_bars;
    const int    barLo = static_cast<int>(std::lround(barCenter - barHalf));
    const int    barHi = static_cast<int>(std::lround(barCenter + barHalf));

    // ── Arm placement definitions ─────────────────────────────
    struct ArmDef {
        G4RotationMatrix* rot;
        G4ThreeVector     frontFace;
        G4ThreeVector     uHat;    // local u direction in world
        G4ThreeVector     wHat;    // local w (depth) direction in world
    };

    auto* rot0 = new G4RotationMatrix(); rot0->rotateY( 90.*deg);
    auto* rot1 = new G4RotationMatrix(); rot1->rotateY(-90.*deg);
    auto* rot3 = new G4RotationMatrix(); rot3->rotateY(180.*deg);

    ArmDef armDefs[4] = {
        {rot0, {distX,0,0},  {0,0,-1}, {1,0,0}},   // Arm0 +X = D
        {rot1, {-distX,0,0}, {0,0, 1}, {-1,0,0}},  // Arm1 −X = B
        {nullptr, {0,0,distZ}, {1,0,0}, {0,0,1}},  // Arm2 +Z = A
        {rot3, {0,0,-distZ}, {-1,0,0}, {0,0,-1}},  // Arm3 −Z = C
    };

    // ── Place arms ────────────────────────────────────────────
    for (int arm = 0; arm < 4; ++arm) {
        const auto& ad = armDefs[arm];

        // Pinwheel: slide the whole arm tangentially (⟂ its normal) along
        // −uHat by the measured per-MM amount.  This translates the arm's
        // local coordinate origin too, so hit u-coordinates stay centred.
        G4ThreeVector pinShift = -ad.uHat * (fConfig.mm_pinwheel_shift_cm[arm] * cm);
        G4ThreeVector armFront = ad.frontFace + pinShift;

        // The SiPM wall is centred on the mechanical STRUCTURE (un-shifted),
        // while MM / plastics / LS are centred on the pinwheel-shifted MM.
        G4ThreeVector structFront = ad.frontFace;

        // Store arm axes for SteppingAction coordinate transforms (MM frame)
        fArmAxes[arm].frontFace = armFront;
        fArmAxes[arm].uHat      = ad.uHat;
        fArmAxes[arm].vHat      = G4ThreeVector(0, 1, 0);
        fArmAxes[arm].wHat      = ad.wHat;

        // Helper: place lv at local (u, v, w) relative to `base` (arm front).
        auto place = [&](G4LogicalVolume* lv, const G4ThreeVector& base,
                          G4double u, G4double w, const std::string& tag,
                          G4double v = 0.0) {
            G4ThreeVector localPos(u, v, w);
            G4ThreeVector worldPos = base +
                (ad.rot ? (*ad.rot)*localPos : localPos);
            new G4PVPlacement(ad.rot, worldPos, lv,
                               "Arm" + std::to_string(arm) + "_" + tag,
                               worldLV, false, arm, true);
        };

        // 1) MM + PCB stack — relative to the (shifted) arm front face.
        //    Slabs keep the historical `zLocal += t; centre = zLocal − t/2`
        //    arithmetic; side structure (rings, dome terraces) is placed at
        //    its module-frame position directly.
        G4double zLocal = 0.0;
        const auto itMod = armModule.find(arm);
        const MX17::Module& mod = itMod == armModule.end() ? mmModule : itMod->second;
        for (const auto& pc : mod.pieces) {
            G4double w;
            if (pc.advance) { zLocal += pc.thick; w = zLocal - pc.thick / 2.0; }
            else            { w = pc.pos.z(); }
            place(pc.lv, armFront, pc.pos.x(), w, pc.lv->GetName(), pc.pos.y());
        }

        // 2) SiPM wall — 16 instrumented bars, centred on the STRUCTURE.
        for (int i = barLo; i <= barHi; ++i) {
            G4double u_i = bw * (i - (Nb - 1) / 2.0);   // bar centre from structure centre
            place(fPlScintLV, structFront, u_i, sipmScintW,
                  "PlasticScint_bar" + std::to_string(i));
        }

        // 3) Plastics — two wrapped bars side-by-side, centred on the MM;
        //    per-arm front distance (measured 2026-07-17).
        if (bigPl) {
            place(bscOutLLV, armFront, 0.0, plasticWA[arm], "BackTapeL", fConfig.july ? fConfig.julyV_cm * cm : 0.);
        } else {
            G4double uOff = bscTape_hu + tBscSh + bsc_gap / 2.0;
            place(bscOutLLV, armFront, -uOff, plasticWA[arm], "BackTapeL", fConfig.july ? fConfig.julyV_cm * cm : 0.);
            place(bscOutRLV, armFront, +uOff, plasticWA[arm], "BackTapeR", fConfig.july ? fConfig.julyV_cm * cm : 0.);
        }

        // 4) LS vessel — surveyed 2026-07-17/18: flat slab front face at the
        //    measured per-arm depth; slab centre at the surveyed height
        //    (ls_offset_v) and surveyed tangential position (ls_center_u,
        //    referenced to the STRUCTURE, not the pinwheel-shifted MM).
        //    ls_rot_deg rotates the vessel about its depth axis: 0 =
        //    vertical, neck/PMT up (B, C); −90 = horizontal, neck/PMT along
        //    +u (A, D).  Placed with G4Transform3D (the direct/active-
        //    rotation constructor), matching the active use of ad.rot in the
        //    position math above.
        if (fConfig.noLS) {
            G4cout << "  Arm " << arm << " front face at " << armFront/cm
                   << " cm; SiPM bars " << barLo << "-" << barHi << "; no LS" << G4endl;
            continue;
        }
        G4RotationMatrix lsRz; lsRz.rotateZ(fConfig.ls_rot_deg[arm] * deg);
        G4RotationMatrix lsArmR = (ad.rot ? *ad.rot : G4RotationMatrix()) * lsRz;
        G4double lsSlabCenW = lsSlabFrontA[arm] + lsTo;
        G4ThreeVector lsLocal(fConfig.ls_center_u_cm[arm] * cm,
                              fConfig.ls_offset_v_cm[arm] * cm, lsSlabCenW);
        G4ThreeVector lsOrigin = structFront + (ad.rot ? (*ad.rot)*lsLocal : lsLocal);
        new G4PVPlacement(G4Transform3D(lsArmR, lsOrigin), lsShellLV,
                          "Arm" + std::to_string(arm) + "_LS_Vessel",
                          worldLV, false, arm, true);
        if (pmtOut > 0.1*mm) {   // protruding PMT segment beyond the neck opening
            G4RotationMatrix rxm90; rxm90.rotateX(-90.*deg);   // solid z → vessel +y
            G4ThreeVector pmtPos = lsOrigin +
                lsArmR * G4ThreeVector(0, lsVo + lsFunL + lsNkL + pmtOut/2, 0);
            new G4PVPlacement(G4Transform3D(lsArmR * rxm90, pmtPos), pmtOutGlassLV,
                              "Arm" + std::to_string(arm) + "_LS_PMT",
                              worldLV, false, arm, true);
        }

        G4cout << "  Arm " << arm << " front face at " << armFront/cm
               << " cm  (pinwheel " << fConfig.mm_pinwheel_shift_cm[arm]
               << " cm); SiPM bars " << barLo << "-" << barHi << G4endl;
    }

    G4cout << "=====================================" << G4endl;

    // Counting gas as its own region, so PhysicsList can put the PAI
    // ionisation model there (ported from MX17_Geant e17c72c): option4's
    // Urban fluctuations put the thin-gas-layer peak ~10 % high in primaries;
    // PAI matches Heed to <1 %.  Its own production cuts are set in
    // PhysicsList::SetCuts (required, see the note there).
    if (fDriftGasLV || fAmpGasLV) {
        auto* region = new G4Region(kGasRegionName);
        for (const auto& lvs : fGasLVs)
            for (auto* lv : lvs) if (lv) region->AddRootLogicalVolume(lv);
    }
    if (!mech.empty()) BuildMechanics(worldLV, mech);
    if (!fConfig.roomFile.empty()) room::Build(worldLV, fConfig);
    return worldPV;
}

// ─────────────────────────────────────────────────────────────────────────────
void DetectorConstruction::ConstructSDandField() {
    if (fConfig.score) return;     // RoomScorer does the scoring
    auto RegisterSD = [&](G4LogicalVolume* lv, const std::string& sdName) {
        if (!lv) return;
        auto* sd = new SensitiveDetector(sdName, sdName + "Hits",
                                          lv->GetName(), fConfig);
        G4SDManager::GetSDMpointer()->AddNewDetector(sd);
        SetSensitiveDetector(lv, sd);
    };
    RegisterSD(fDriftGasLV,   "DriftGasSD");
    RegisterSD(fAmpGasLV,     "AmpGasSD");
    for (const auto& lvs : fGasLVs)          // --drift-gaps: the other arms' gas shares the same detector
        for (std::size_t i = 1; i < lvs.size(); ++i)
            SetSensitiveDetector(lvs[i], lvs[0]->GetSensitiveDetector());
    RegisterSD(fPlScintLV,    "PlasticScintSD");
    RegisterSD(fLS1LV,        "LiqScint1SD");
    RegisterSD(fBackScintLLV, "BackScintLSD");
    RegisterSD(fBackScintRLV, "BackScintRSD");

    // Cross-section biasing for the rare ³He(n,γ) channel.  ConstructSDandField
    // runs once per worker thread, so each thread gets its own operator instance
    // attached to the (shared) gas volume — the thread-safe GB06 pattern.
    // Analog runs (factor == 1) attach nothing and are unchanged.
    if (fConfig.biasNCaptureFactor > 1.0 && fHe3GasLV) {
        auto* biasOperator =
            new NCaptureBiasingOperator(fConfig.biasNCaptureFactor);
        biasOperator->AttachTo(fHe3GasLV);
        G4cout << "DetectorConstruction: nCapture cross-section biased ×"
               << fConfig.biasNCaptureFactor << " in He3Gas" << G4endl;
    }
    if (fConfig.biasCapsuleFactor > 1.0 && fCapsuleAlLV) {
        auto* op = new NCaptureBiasingOperator(fConfig.biasCapsuleFactor);
        op->AttachTo(fCapsuleAlLV);
        G4cout << "DetectorConstruction: nCapture biased ×" << fConfig.biasCapsuleFactor
               << " in the ³He capsule Al (He3Cap_Al)" << G4endl;
    }
    if (fConfig.biasSlabFactor > 1.0 && fSlabLV) {
        auto* op = new NCaptureBiasingOperator(fConfig.biasSlabFactor);
        op->AttachTo(fSlabLV);
        G4cout << "DetectorConstruction: nCapture biased ×" << fConfig.biasSlabFactor
               << " in the slab" << G4endl;
    }
    if (fConfig.biasWallFactor > 1.0 && !fCellWallLVs.empty()) {
        auto* op = new NCaptureBiasingOperator(fConfig.biasWallFactor);
        for (auto* lv : fCellWallLVs) op->AttachTo(lv);
        G4cout << "DetectorConstruction: nCapture biased ×" << fConfig.biasWallFactor
               << " in " << fCellWallLVs.size() << " thin cell wall volumes" << G4endl;
    }
    if (fConfig.biasThickFactor > 1.0 && !fCellThickLVs.empty()) {
        auto* op = new NCaptureBiasingOperator(fConfig.biasThickFactor);
        for (auto* lv : fCellThickLVs) op->AttachTo(lv);
        G4cout << "DetectorConstruction: nCapture biased ×" << fConfig.biasThickFactor
               << " in " << fCellThickLVs.size() << " thick cell volumes" << G4endl;
    }
    if (fConfig.biasAirFactor > 1.0 && fWorldLV) {
        auto* op = new NCaptureBiasingOperator(fConfig.biasAirFactor);
        op->AttachTo(fWorldLV);
        G4cout << "DetectorConstruction: nCapture biased ×" << fConfig.biasAirFactor
               << " in the World air" << G4endl;
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Low-pressure ³He cell for the ILL (HANDOFF_SIM.md §5b, x17_facility_search).
// Beam = +Y; everything is a G4Tubs on the beam axis, built in the tube frame
// (local z = world +y via the same rotateX(+90°) frame rotation as the
// capsule, so local (x, y) = world (x, −z)).  Along the beam, upstream first:
//
//   ⁶LiF scraper ring  [rin_s, Rout]        y ∈ [y_w − tRing − tScr, y_w − tRing]
//   Al end ring        [r_ap,  Rout]        y ∈ [y_w − tRing, y_w]
//   entrance window    [0,     r_ap]        y ∈ [y_w − tWin, y_w]   (in the ring's aperture)
//   He3Gas             [0,     R]           y ∈ [y_w, y_w + L]
//     rods (daughters of the gas): 1 flat 12 × 1.5 mm + (N−1) Ø2 mm CFRP,
//     outer faces on r = R, the flat one at the top (+vertical axis)
//   skin               [R,     R + tSkin]   y ∈ [y_w, y_w + L]
//   end cap layers     [0,     Rout]        y from y_w + L outward; ⁶LiF first
//
// Rout = R + tSkin + land.  The skin is modelled as a cylinder; the real mylar
// wrap is the taut convex hull of the rod cage (vessel_design/mylar_wrap_vessel.py),
// which differs from it by < 1 mm in radius for these rod counts.
// Logical-volume names are what thermal_accounting.py classifies on.
G4Material* DetectorConstruction::CellMat(const std::string& name) {
    G4NistManager* nist = G4NistManager::Instance();
    // Be / Al / C / Fe are built from elements named for the G4NDL thermal-
    // scattering tables (G4ParticleHPThermalScatteringNames keys on the
    // ELEMENT name: TS_Beryllium_Metal → be_metal, ...), so S(α,β) applies to
    // them when thermal scattering is on; with it off they are ordinary
    // natural-isotope materials.  The detector's own G4_Al is left alone.
    struct TsDef { const char* elem; const char* sym; double Z, A, rho; };
    static const std::map<std::string, TsDef> kTs = {
        {"Be", {"TS_Beryllium_Metal", "Be",  4., 9.0122,  1.848}},
        {"Al", {"TS_Aluminium_Metal", "Al", 13., 26.9815, 2.699}},
        {"C",  {"TS_C_of_Graphite",   "C",   6., 12.011,  2.21 }},
        {"Fe", {"TS_Iron_Metal",      "Fe", 26., 55.845,  7.874}},
    };
    if (auto t = kTs.find(name); t != kTs.end()) {
        const std::string key = "TS_" + name;
        if (auto it = fMats.find(key); it != fMats.end()) return it->second;
        const auto& d = t->second;
        auto* el = new G4Element(d.elem, d.sym, d.Z, d.A*g/mole);
        auto* m  = new G4Material("Cell_" + name, d.rho*g/cm3, 1);
        m->AddElement(el, 1);
        fMats[key] = m;
        return m;
    }
    if (name == "Mylar")  return nist->FindOrBuildMaterial("G4_MYLAR");
    // LNL target region: natural-Li compounds (NIST densities: Li₂O 2.013,
    // LiF 2.635, Li 0.534 g/cm³), backings and the beam dump.
    if (name == "Li2O")   return nist->FindOrBuildMaterial("G4_LITHIUM_OXIDE");
    if (name == "LiF")    return nist->FindOrBuildMaterial("G4_LITHIUM_FLUORIDE");
    if (name == "Li")     return nist->FindOrBuildMaterial("G4_Li");
    if (name == "Cu")     return nist->FindOrBuildMaterial("G4_Cu");
    if (name == "Ta")     return nist->FindOrBuildMaterial("G4_Ta");
    if (name == "Ti")     return nist->FindOrBuildMaterial("G4_Ti");
    if (name == "Vac")    return nist->FindOrBuildMaterial("G4_Galactic");
    if (name == "Kapton") return nist->FindOrBuildMaterial("G4_KAPTON");
    if (name == "B4C")    return nist->FindOrBuildMaterial("G4_BORON_CARBIDE");
    if (name == "CFRP")   return GetMat("CFRP");
    if (name == "LiF6") {
        auto it = fMats.find("LiF6");
        if (it != fMats.end()) return it->second;
        // 95 % ⁶Li-enriched LiF; density scaled from natural LiF (2.635 g/cm³)
        // by the molar mass, same lattice.
        auto* li6 = new G4Isotope("Li6_iso", 3, 6, 6.0151223*g/mole);
        auto* li7 = new G4Isotope("Li7_iso", 3, 7, 7.0160040*g/mole);
        auto* elLi = new G4Element("Lithium_6enr", "Li6enr", 2);
        elLi->AddIsotope(li6, 0.95 * 6.0151 / (0.95 * 6.0151 + 0.05 * 7.0160));
        elLi->AddIsotope(li7, 0.05 * 7.0160 / (0.95 * 6.0151 + 0.05 * 7.0160));
        auto* m = new G4Material("LiF6", 2.54*g/cm3, 2);
        m->AddElement(elLi, 1);
        m->AddElement(nist->FindOrBuildElement("F"), 1);
        fMats["LiF6"] = m;
        return m;
    }
    throw std::runtime_error("cell: unknown material '" + name + "'");
}

namespace {
// "Be:0.5" → {"Be", 0.5};  "Al:8+LiF6:3" → {{"Al",8},{"LiF6",3}}
std::vector<std::pair<std::string, double>> ParseLayers(const std::string& spec) {
    std::vector<std::pair<std::string, double>> out;
    std::stringstream ss(spec);
    std::string item;
    while (std::getline(ss, item, '+')) {
        auto c = item.find(':');
        if (c == std::string::npos)
            throw std::runtime_error("cell: expected Material:thickness_mm, got '" + item + "'");
        out.emplace_back(item.substr(0, c), std::stod(item.substr(c + 1)));
    }
    return out;
}
}   // namespace

void DetectorConstruction::BuildCell(G4LogicalVolume* worldLV) {
    const auto& c = fConfig;
    const G4double R     = c.cellRadius_mm * mm;
    const G4double L     = c.cellLength_mm * mm;
    const G4double yw    = c.cellYw_mm * mm;
    const G4double rAp   = c.cellApertureR_mm * mm;
    const G4double tRing = c.cellRingThick_mm * mm;
    const auto skin = ParseLayers(c.cellSkin).at(0);
    const auto win  = ParseLayers(c.cellWindow).at(0);
    const G4double tSkin = skin.second * mm;
    const G4double tWin  = win.second * mm;
    const G4double rOut  = R + tSkin + c.cellRingLand_mm * mm;
    if (rAp >= R) throw std::runtime_error("cell: aperture radius must be < cell radius");

    // ³He at the fill pressure, ideal gas at 293.15 K
    const G4double T = 293.15*kelvin;
    const G4double P = c.cellPressure_bar * bar;
    const G4double M = 3.0160293*g/mole;
    const G4double rho = P * M / (k_Boltzmann * Avogadro * T);
    auto* isoHe3 = new G4Isotope("He3_iso_cell", 2, 3, M);
    auto* elHe3  = new G4Element("Helium3_cell", "3He", 1);
    elHe3->AddIsotope(isoHe3, 1.0);
    auto* he3 = new G4Material("He3Gas_cell", rho, 1, kStateGas, T, P);
    he3->AddElement(elHe3, 1);

    auto* rot = new G4RotationMatrix();
    rot->rotateX(+90.*deg);                       // local +z → world +y
    auto atY = [](G4double y) { return G4ThreeVector(0, y, 0); };
    auto vis = [](G4LogicalVolume* lv, G4double r, G4double g, G4double b, G4double a) {
        lv->SetVisAttributes(new G4VisAttributes(G4Color(r, g, b, a)));
    };

    // gas
    auto* gasLV = new G4LogicalVolume(new G4Tubs("He3Gas", 0, R, L/2, 0, twopi), he3, "He3Gas");
    gasLV->SetUserLimits(new G4UserLimits(1.0*mm));
    vis(gasLV, 0.6, 0.9, 1.0, 0.3);
    fHe3GasLV = gasLV;
    new G4PVPlacement(rot, atY(yw + L/2), gasLV, "He3Gas", worldLV, false, 0, true);

    // skin
    auto* skinLV = new G4LogicalVolume(new G4Tubs("He3Cell_Skin", R, R + tSkin, L/2, 0, twopi),
                                       CellMat(skin.first), "He3Cell_Skin");
    vis(skinLV, 0.9, 0.7, 0.2, 0.5);
    fCellWallLVs.push_back(skinLV);
    new G4PVPlacement(rot, atY(yw + L/2), skinLV, "He3Cell_Skin", worldLV, false, 0, true);

    // rods: daughters of the gas, in the tube frame.  World "up" (the
    // vertical axis) in tube-local (x, y): world +x → (1, 0); world +z → (0, −1).
    if (c.cellRods > 0) {
        const G4double up = (c.illVerticalAxis == 'x') ? 0.0 : -halfpi;   // local azimuth of "up"
        const G4double hL = L/2 - 0.001*mm;
        auto* flatLV  = new G4LogicalVolume(
            new G4Box("He3Cell_Rod", c.cellRodFlatW_mm*mm/2, c.cellRodFlatT_mm*mm/2, hL),
            CellMat("CFRP"), "He3Cell_Rod");
        auto* roundLV = new G4LogicalVolume(
            new G4Tubs("He3Cell_Rod", 0, c.cellRodRound_mm*mm/2, hL, 0, twopi),
            CellMat("CFRP"), "He3Cell_Rod");
        vis(flatLV, 0.15, 0.15, 0.15, 0.9);
        vis(roundLV, 0.15, 0.15, 0.15, 0.9);
        fCellWallLVs.push_back(flatLV);
        fCellWallLVs.push_back(roundLV);
        for (int k = 0; k < c.cellRods; ++k) {
            const G4double th = up + k * twopi / c.cellRods;
            const G4ThreeVector rhat(std::cos(th), std::sin(th), 0);
            if (k == 0) {
                // box local y = radial; rotate so it points along rhat.  The
                // outer face sits where its corners touch r = R (the cylinder
                // stands in for the wrap, which is flat over this rod).
                const G4double hw = c.cellRodFlatW_mm*mm/2;
                const G4double rFace = std::sqrt(R*R - hw*hw) - 0.001*mm;
                G4RotationMatrix rz; rz.rotateZ(th - halfpi);
                new G4PVPlacement(G4Transform3D(rz, rhat * (rFace - c.cellRodFlatT_mm*mm/2)),
                                  flatLV, "He3Cell_Rod", gasLV, false, k, true);
            } else {
                new G4PVPlacement(nullptr, rhat * (R - c.cellRodRound_mm*mm/2 - 0.001*mm), roundLV,
                                  "He3Cell_Rod", gasLV, false, k, true);
            }
        }
    }

    // upstream: window in the aperture of the Al end ring, ⁶LiF scraper before it
    auto* winLV = new G4LogicalVolume(new G4Tubs("He3Cell_Window", 0, rAp, tWin/2, 0, twopi),
                                      CellMat(win.first), "He3Cell_Window");
    vis(winLV, 0.8, 0.8, 0.9, 0.6);
    fCellWallLVs.push_back(winLV);
    new G4PVPlacement(rot, atY(yw - tWin/2), winLV, "He3Cell_Window", worldLV, false, 0, true);

    auto* ringLV = new G4LogicalVolume(new G4Tubs("He3Cell_EndUp", rAp, rOut, tRing/2, 0, twopi),
                                       CellMat(c.cellRingMat), "He3Cell_EndUp");
    vis(ringLV, 0.7, 0.7, 0.7, 0.7);
    fCellThickLVs.push_back(ringLV);
    new G4PVPlacement(rot, atY(yw - tRing/2), ringLV, "He3Cell_EndUp", worldLV, false, 0, true);

    if (c.cellScraperRin_mm > 0) {
        const G4double tS = c.cellScraperT_mm * mm;
        auto* scrLV = new G4LogicalVolume(
            new G4Tubs("He3Cell_Scraper", c.cellScraperRin_mm*mm, rOut, tS/2, 0, twopi),
            CellMat("LiF6"), "He3Cell_Scraper");
        vis(scrLV, 0.9, 0.9, 0.9, 0.8);
        fCellThickLVs.push_back(scrLV);
        new G4PVPlacement(rot, atY(yw - tRing - tS/2), scrLV, "He3Cell_Scraper", worldLV, false, 0, true);
    }

    // optional beam flight tube from just after the gun plane to the cell's
    // upstream face (scraper or ring): He or vacuum instead of the 300 mm of
    // air, with its own wall and an upstream window at the gun end
    if (!c.flightTubeGas.empty()) {
        if (!c.illBeam) throw std::runtime_error("--flight-tube needs the ILL beam (--gun-dist)");
        G4Material* gas = nullptr;
        if (c.flightTubeGas == "He")       gas = G4NistManager::Instance()->FindOrBuildMaterial("G4_He");
        else if (c.flightTubeGas == "Vac") gas = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
        else throw std::runtime_error("--flight-tube: gas must be He or Vac");
        const auto wall = ParseLayers(c.flightTubeWall).at(0);
        const auto twin = ParseLayers(c.flightTubeWin).at(0);
        const G4double rT = c.flightTubeR_mm * mm, tW = wall.second * mm, tTw = twin.second * mm;
        const G4double yEnd = yw - tRing - (c.cellScraperRin_mm > 0 ? c.cellScraperT_mm * mm : 0.0);
        const G4double yBeg = yw - c.illGunDist_mm * mm + 1.0*mm;     // gun plane + 1 mm
        const G4double yGas = yBeg + tTw;
        if (yGas >= yEnd) throw std::runtime_error("--flight-tube: no room between gun and cell");
        const G4double hG = (yEnd - yGas) / 2;
        auto* tgLV = new G4LogicalVolume(new G4Tubs("FlightTube_Gas", 0, rT, hG, 0, twopi), gas, "FlightTube_Gas");
        vis(tgLV, 0.9, 0.9, 0.5, 0.15);
        new G4PVPlacement(rot, atY(yGas + hG), tgLV, "FlightTube_Gas", worldLV, false, 0, true);
        auto* twLV = new G4LogicalVolume(new G4Tubs("FlightTube_Wall", rT, rT + tW, hG + tTw/2, 0, twopi),
                                         CellMat(wall.first), "FlightTube_Wall");
        vis(twLV, 0.6, 0.6, 0.6, 0.5);
        fCellThickLVs.push_back(twLV);
        new G4PVPlacement(rot, atY(yBeg + (yEnd - yBeg)/2), twLV, "FlightTube_Wall", worldLV, false, 0, true);
        auto* tnLV = new G4LogicalVolume(new G4Tubs("FlightTube_Win", 0, rT, tTw/2, 0, twopi),
                                         CellMat(twin.first), "FlightTube_Win");
        vis(tnLV, 0.8, 0.8, 0.9, 0.6);
        fCellWallLVs.push_back(tnLV);
        new G4PVPlacement(rot, atY(yBeg + tTw/2), tnLV, "FlightTube_Win", worldLV, false, 0, true);
        G4cout << "  Flight tube  : " << c.flightTubeGas << " r=" << rT/mm << " mm, y=[" << yBeg/mm << ", "
               << yEnd/mm << "] mm; wall " << wall.first << " " << tW/mm << " mm; window "
               << twin.first << " " << tTw/mm << " mm" << G4endl;
    }

    // optional ⁶LiF liner on the ring's gas side: an annulus inside the gas at
    // its upstream face, r ∈ [r_ap, R − 2.1 mm] (clear of the rods), so neutrons
    // scattered back toward the ring are absorbed by ⁶Li(n,t)α (no γ)
    if (c.cellRingLiner_mm > 0) {
        const G4double tL = c.cellRingLiner_mm * mm;
        const G4double rLo = (c.cellRods > 0) ? R - 2.1*mm : R - 0.001*mm;
        auto* linLV = new G4LogicalVolume(new G4Tubs("He3Cell_RingLiner", rAp, rLo, tL/2, 0, twopi),
                                          CellMat("LiF6"), "He3Cell_RingLiner");
        vis(linLV, 0.9, 0.9, 0.9, 0.8);
        fCellThickLVs.push_back(linLV);
        new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -L/2 + tL/2), linLV, "He3Cell_RingLiner",
                          gasLV, false, 0, true);
    }

    // downstream end cap: ⁶LiF liner (if any) on the gas side, then the rest
    auto layers = ParseLayers(c.cellEndCap);
    std::stable_partition(layers.begin(), layers.end(),
                          [](const auto& l) { return l.first == "LiF6"; });
    G4double y = yw + L;
    for (const auto& l : layers) {
        const G4double t = l.second * mm;
        const std::string nm = (l.first == "LiF6") ? "He3Cell_LiF" : "He3Cell_EndDown";
        auto* lv = new G4LogicalVolume(new G4Tubs(nm, 0, rOut, t/2, 0, twopi), CellMat(l.first), nm);
        vis(lv, 0.7, 0.7, 0.7, 0.7);
        fCellThickLVs.push_back(lv);
        new G4PVPlacement(rot, atY(y + t/2), lv, nm, worldLV, false, 0, true);
        y += t;
    }

    G4cout << "\n=== X17 Full-Experiment Geometry ===" << G4endl;
    G4cout << "  Beam axis    : +Y" << G4endl;
    G4cout << "  He-3 target  : CELL " << c.cellPressure_bar << " bar (rho="
           << rho/(mg/cm3) << " mg/cm3), R=" << R/mm << " mm, gas y=[" << yw/mm << ", "
           << (yw + L)/mm << "] mm" << G4endl;
    G4cout << "  Skin         : " << skin.first << " " << tSkin/mm << " mm; rods "
           << c.cellRods << " (flat at +" << c.illVerticalAxis << ")" << G4endl;
    G4cout << "  Window       : " << win.first << " " << tWin/mm << " mm, aperture r="
           << rAp/mm << " mm; " << c.cellRingMat << " ring " << tRing/mm << " mm to r=" << rOut/mm << " mm" << G4endl;
    G4cout << "  Scraper      : " << (c.cellScraperRin_mm > 0
                                       ? "6LiF r>" + std::to_string(c.cellScraperRin_mm) + " mm"
                                       : std::string("none")) << G4endl;
    G4cout << "  End cap      : " << c.cellEndCap << " (to y=" << y/mm << " mm)" << G4endl;
}

// ─────────────────────────────────────────────────────────────────────────────
// Bare slab for the V1 thermal-scattering check (HANDOFF_SIM.md §6): a disk
// (Ø100 mm unless --slab-radius) of the given material and thickness centred at
// the origin, normal to the beam.  Volume name "Slab"; the primary's first interaction (EventTree
// first_vol / first_proc) gives the uncollided transmission directly.
void DetectorConstruction::BuildSlab(G4LogicalVolume* worldLV) {
    const auto sl = ParseLayers(fConfig.slab).at(0);
    const G4double t = sl.second * mm;
    auto* rot = new G4RotationMatrix();
    rot->rotateX(+90.*deg);
    const G4double r = fConfig.slabRadius_mm * mm;
    auto* lv = new G4LogicalVolume(new G4Tubs("Slab", 0, r, t/2, 0, twopi),
                                   CellMat(sl.first), "Slab");
    new G4PVPlacement(rot, G4ThreeVector(fConfig.slabPos[0]*mm, fConfig.slabPos[1]*mm, fConfig.slabPos[2]*mm), lv, "Slab", worldLV, false, 0, true);
    fSlabLV = lv;
    G4cout << "\n=== X17 Full-Experiment Geometry ===" << G4endl;
    G4cout << "  Target       : SLAB " << sl.first << " " << t/mm << " mm, Ø"
           << 2*r/mm << " mm (" << lv->GetMaterial()->GetName() << ") at the origin" << G4endl;
}

// ─────────────────────────────────────────────────────────────────────────────
// LNL ⁷Li(p,e⁺e⁻)⁸Be target region (--target li; x17_facility_search/lnl/GEANT_PREP.md §2a).
// A vacuum bore of radius r along the beam, |y| ≤ H, inside a tube wall of the
// chamber material, closed by two flanges (the upstream one with a beam hole).
// Inside the bore, along +Y: the Li film ⊥ beam with its downstream face at
// y = 0, the backing foil behind it, the holder annulus behind the backing,
// and the beam dump downstream.  The proton beam is not tracked; the generator
// puts the pair / γ vertices in the film (X17PrimaryGenerator SampleHe3Vertex).
// Logical-volume names are what the reductions classify on.
void DetectorConstruction::BuildLiTarget(G4LogicalVolume* worldLV) {
    const auto& c = fConfig;
    auto parse3 = [](const std::string& s) {   // "CFRP:0.4:25" → {CFRP, 0.4, 25}
        const auto a = s.find(':'), b = s.find(':', a + 1);
        if (a == std::string::npos || b == std::string::npos)
            throw std::runtime_error("li: expected Mat:t_mm:r_mm, got '" + s + "'");
        return std::make_tuple(s.substr(0, a), std::stod(s.substr(a + 1, b - a - 1)),
                               std::stod(s.substr(b + 1)));
    };
    const auto [wallMat, tWall_mm, rBore_mm] = parse3(c.liChamber);
    const G4double rB = rBore_mm * mm, tW = tWall_mm * mm, H = c.liChamberHalfLen_mm * mm;
    const auto fl = ParseLayers(c.liFlange).at(0);
    const G4double tF = fl.second * mm;

    auto* rot = new G4RotationMatrix();
    rot->rotateX(+90.*deg);                       // local +z → world +y
    auto atY = [](G4double y) { return G4ThreeVector(0, y, 0); };
    auto atZ = [](G4double z) { return G4ThreeVector(0, 0, z); };   // in the bore frame, z = world y
    auto vis = [](G4LogicalVolume* lv, G4double r, G4double g, G4double b, G4double a) {
        lv->SetVisAttributes(new G4VisAttributes(G4Color(r, g, b, a)));
    };

    // chamber: wall tube, flanges, vacuum bore
    auto* wallLV = new G4LogicalVolume(new G4Tubs("LiChamber_Wall", rB, rB + tW, H, 0, twopi),
                                       CellMat(wallMat), "LiChamber_Wall");
    vis(wallLV, 0.3, 0.3, 0.3, 0.4);
    new G4PVPlacement(rot, G4ThreeVector(), wallLV, "LiChamber_Wall", worldLV, false, 0, true);
    auto* flUpLV = new G4LogicalVolume(new G4Tubs("LiChamber_Flange", c.liFlangeHoleR_mm*mm, rB + tW, tF/2, 0, twopi),
                                       CellMat(fl.first), "LiChamber_Flange");
    auto* flDnLV = new G4LogicalVolume(new G4Tubs("LiChamber_Flange", 0, rB + tW, tF/2, 0, twopi),
                                       CellMat(fl.first), "LiChamber_Flange");
    vis(flUpLV, 0.7, 0.7, 0.7, 0.6);
    vis(flDnLV, 0.7, 0.7, 0.7, 0.6);
    new G4PVPlacement(rot, atY(-H - tF/2), flUpLV, "LiChamber_Flange", worldLV, false, 0, true);
    new G4PVPlacement(rot, atY(+H + tF/2), flDnLV, "LiChamber_Flange", worldLV, false, 1, true);
    auto* vacLV = new G4LogicalVolume(new G4Tubs("LiChamber_Vac", 0, rB, H, 0, twopi),
                                      CellMat("Vac"), "LiChamber_Vac");
    vacLV->SetVisAttributes(G4VisAttributes::GetInvisible());
    new G4PVPlacement(rot, G4ThreeVector(), vacLV, "LiChamber_Vac", worldLV, false, 0, true);

    // film: areal density → thickness through the material density
    const auto film = ParseLayers(c.liFilm).at(0);
    G4Material* filmMat = CellMat(film.first);
    const G4double tFilm = film.second * 1e-6 * g/cm2 / filmMat->GetDensity();
    // film and backing disks span the holder's outer radius (the generator keeps
    // vertices inside 0.95 of it)
    const G4double rDisk = c.liHolderRout_mm * mm;
    if (rDisk > rB - 0.1*mm || c.liHolderRin_mm >= c.liHolderRout_mm)
        throw std::runtime_error("li: need holder rin < rout <= chamber bore - 0.1 mm");
    auto* filmLV = new G4LogicalVolume(new G4Tubs("LiTarget_Film", 0, rDisk, tFilm/2, 0, twopi),
                                       filmMat, "LiTarget_Film");
    vis(filmLV, 0.9, 0.2, 0.2, 0.9);
    new G4PVPlacement(nullptr, atZ(-tFilm/2), filmLV, "LiTarget_Film", vacLV, false, 0, true);
    G4double z = 0;
    std::string backDesc = "none", holdDesc = "none", dumpDesc = "none";
    if (c.liBacking != "none") {
        const auto bk = ParseLayers(c.liBacking).at(0);
        const G4double t = bk.second * um;
        auto* lv = new G4LogicalVolume(new G4Tubs("LiTarget_Backing", 0, rDisk, t/2, 0, twopi),
                                       CellMat(bk.first), "LiTarget_Backing");
        vis(lv, 0.75, 0.75, 0.8, 0.8);
        new G4PVPlacement(nullptr, atZ(z + t/2), lv, "LiTarget_Backing", vacLV, false, 0, true);
        z += t;
        backDesc = bk.first + " " + std::to_string(bk.second) + " um";
    }
    if (c.liHolder != "none") {
        const auto hd = ParseLayers(c.liHolder).at(0);
        const G4double t = hd.second * mm;
        auto* lv = new G4LogicalVolume(new G4Tubs("LiTarget_Holder", c.liHolderRin_mm*mm,
                                                  c.liHolderRout_mm*mm, t/2, 0, twopi),
                                       CellMat(hd.first), "LiTarget_Holder");
        vis(lv, 0.6, 0.6, 0.6, 0.8);
        new G4PVPlacement(nullptr, atZ(z + t/2), lv, "LiTarget_Holder", vacLV, false, 0, true);
        holdDesc = hd.first + " " + std::to_string(hd.second) + " mm, r=[" +
                   std::to_string(c.liHolderRin_mm) + ", " + std::to_string(c.liHolderRout_mm) + "] mm";
        z += t;
    }
    if (c.liDump != "none") {
        const auto dp = ParseLayers(c.liDump).at(0);
        const G4double t = dp.second * mm, y0 = c.liDumpDist_mm * mm;
        if (y0 <= z || y0 + t > H)
            throw std::runtime_error("li: beam dump must sit between the target and the downstream flange");
        auto* lv = new G4LogicalVolume(new G4Tubs("BeamDump", 0, rB - 0.1*mm, t/2, 0, twopi),
                                       CellMat(dp.first), "BeamDump");
        vis(lv, 0.5, 0.3, 0.1, 0.9);
        new G4PVPlacement(nullptr, atZ(y0 + t/2), lv, "BeamDump", vacLV, false, 0, true);
        dumpDesc = dp.first + " " + std::to_string(dp.second) + " mm at y=" + std::to_string(c.liDumpDist_mm) + " mm";
    }

    G4cout << "\n=== X17 Full-Experiment Geometry ===" << G4endl;
    G4cout << "  Beam axis    : +Y (protons, not tracked)" << G4endl;
    G4cout << "  Li target    : " << film.first << " " << film.second << " ug/cm2 = "
           << tFilm/um << " um (" << filmMat->GetName() << "), r=" << rDisk/mm
           << " mm, downstream face at y=0" << G4endl;
    G4cout << "  Backing      : " << backDesc << G4endl;
    G4cout << "  Holder       : " << holdDesc << G4endl;
    G4cout << "  Chamber      : " << wallMat << " " << tW/mm << " mm, bore r=" << rB/mm
           << " mm, |y|<=" << H/mm << " mm; flanges " << c.liFlange
           << " (upstream hole r=" << c.liFlangeHoleR_mm << " mm)" << G4endl;
    G4cout << "  Beam dump    : " << dumpDesc << G4endl;
    G4cout << "  Beam spot    : sigma=" << c.liSpotSigma_mm << " mm (pair / gamma vertices)" << G4endl;
}


// ── Passive n_TOF arm mechanics (--mechanics) ────────────────────────────────
// One box per line of the CAD table (lnl_x17 mechanics/ntof_mechanics.py): name,kind,side,src,fill,cx,cy,cz,hx,hy,hz
// in the world frame [mm].  Aluminium with its density scaled by fill (CAD volume / box volume), so each part has
// the CAD's mass.  Every placement is checked for overlaps; a part that overlaps is reported and left out, so a
// geometry change elsewhere can never put two volumes in the same place.
std::vector<DetectorConstruction::MechBox> DetectorConstruction::ReadMechanics() const
{
    std::ifstream in(fConfig.mechanicsFile);
    if (!in) throw std::runtime_error("--mechanics: cannot open " + fConfig.mechanicsFile);
    std::vector<MechBox> out;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#' || line.rfind("name,", 0) == 0) continue;
        std::stringstream ss(line);
        std::string f[11];
        for (auto& x : f) std::getline(ss, x, ',');
        MechBox b;
        b.name = f[0]; b.kind = f[1]; b.fill = std::stod(f[4]);
        for (int k = 0; k < 3; ++k) { b.c[k] = std::stod(f[5 + k]); b.h[k] = std::stod(f[8 + k]); }
        out.push_back(b);
    }
    if (out.empty()) throw std::runtime_error("--mechanics: no parts in " + fConfig.mechanicsFile);
    return out;
}

void DetectorConstruction::BuildMechanics(G4LogicalVolume* worldLV, const std::vector<MechBox>& boxes)
{
    auto* al = G4NistManager::Instance()->FindOrBuildMaterial("G4_Al");
    std::map<int, G4Material*> mats;               // by fill in per mille
    auto* vis = new G4VisAttributes(G4Colour(0.75, 0.75, 0.78, 0.6));
    int placed = 0, skipped = 0;
    double mass = 0;
    for (const auto& b : boxes) {
        const int key = std::max(1, (int)std::lround(b.fill * 1000));
        if (!mats.count(key)) {
            std::ostringstream n; n << "Al_fill" << key;
            mats[key] = new G4Material(n.str(), al->GetDensity() * key / 1000.0, al, kStateSolid);
        }
        auto* box = new G4Box("Mech_" + b.name, b.h[0]*mm, b.h[1]*mm, b.h[2]*mm);
        auto* lv  = new G4LogicalVolume(box, mats[key], "Mech_" + b.name);
        lv->SetVisAttributes(vis);
        auto* pv = new G4PVPlacement(nullptr, G4ThreeVector(b.c[0]*mm, b.c[1]*mm, b.c[2]*mm), lv,
                                     "Mech_" + b.name, worldLV, false, 0, false);
        if (pv->CheckOverlaps(1000, 0.0, false, 1)) {
            G4cout << "DetectorConstruction: --mechanics: " << b.name << " (" << b.kind
                   << ") overlaps another volume; left out" << G4endl;
            worldLV->RemoveDaughter(pv);
            delete pv;
            ++skipped;
            continue;
        }
        ++placed;
        mass += lv->GetMass(false, false) / kg;
    }
    G4cout << "DetectorConstruction: --mechanics: placed " << placed << " parts (" << mass << " kg of Al), left out "
           << skipped << " that overlap (" << fConfig.mechanicsFile << ")" << G4endl;
}
