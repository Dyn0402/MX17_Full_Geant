#pragma once
// SimConfig.hh — geometry and run parameters for the 4-arm X17 simulation

#include <string>
#include "G4SystemOfUnits.hh"

struct SimConfig {
    // ── Output ─────────────────────────────────────────────
    std::string outFile  = "x17_output";
    long        seed     = 0;
    int         nEvents  = 10000;
    int         nThreads = 1;
    bool        verbose  = false;

    // ── Generator ──────────────────────────────────────────
    // X17 pair mode
    double x17Mass_MeV          = 16.8;   // X17 boson mass [MeV]
    double transition_energy_MeV = 20.58; // 4He* transition energy [MeV] — used by both X17 and IPC
    // X17 proper lifetime [ps] (--x17-tau).  0 = prompt decay at the production
    // vertex (the default, unchanged behaviour).  > 0: the X17 flies
    // ell = betagamma * c * tau * (-ln u) along its direction before it decays
    // (ATOMKI arXiv:2612.11335: tau = 4.9 +- 1.2 ps).  IPC pairs stay prompt.
    double x17Tau_ps = 0.0;

    // Passive mechanics of the n_TOF arms (--mechanics <csv>): the SiPM wall plates and bar frames, the corner
    // brackets and the four corner posts from Pierfrancesco's CAD (received 10 Dec 2026), as aluminium boxes with the
    // density scaled to the CAD mass.  Table: data/geometry/ntof_mechanics_g4.csv, made by lnl_x17
    // mechanics/ntof_mechanics.py (world frame, mm; wall planes aligned onto the measured SiPM wall front).
    // Empty = no mechanics (the default; every earlier result was made without them).
    std::string mechanicsFile;

    // ── Capsule pose (--capsule-pose x,y,z,dx/dy,dz/dy) ──────────────────────
    // World position [mm] of the capsule's own origin (the middle of its 40 mm
    // cylinder) and the lean of its axis.  All zero = as drawn, and then the
    // placement code is the old one.  Applies to the 500 bar capsule and to
    // pair vertices sampled uniformly in its gas.  A --pair-vertex-lib is in
    // world coordinates: make it for the same pose.
    double capsulePose[5] = {0., 0., 0., 0., 0.};
    bool   CapsuleMoved() const {
        for (double v : capsulePose) if (v != 0.) return true;
        return false;
    }

    // IPC fraction: probability that a given pair event is IPC background (vs. X17 signal).
    // 0 = all X17, 1 = all IPC, 0.5 = equal statistics (recommended for building event pools).
    double ipc_fraction = 0.5;

    // IPC kinematics.  "ansatz" (default, the legacy generator): Mee from
    // dN/dMee ∝ 1/Mee, isotropic decay in the γ* frame.  "M1", "E0", "E1":
    // the one-photon-exchange (Born) distribution of that multipole, exact in
    // Mee and in the lepton angle θ* about the γ* direction, from the master
    // formula of nTof_x17/sept26_prelim_analysis/ipc_born.py (long-wavelength
    // nuclear factors; at Z = 2, αZ = 0.015, so Born is essentially exact).
    // Sampled unweighted: ln Mee from the tabulated marginal, cos θ* by
    // accept/reject.  Check: fraction of pairs above 109° = 4.6 % (M1),
    // 11 % (E0), 9.9 % (E1) per ipc_born.validate().
    std::string ipcMultipole = "ansatz";
    // Born IPC only: keep a pair only if its lab opening angle is >= this many
    // degrees (rejection; the nucleus is at rest, so this is exactly the Born
    // distribution conditioned on theta >= cut).  Normalise offline by the Born
    // fraction above the cut (lnl_rates.ipc_vectors).  0 = no cut (default).
    double ipcMinOpenDeg = 0.0;

    // Pair-vertex library: CSV of He3Gas capture positions (volume,x_mm,y_mm,z_mm,
    // from make_capture_library.py --gas-lib).  When set, X17/IPC vertices are
    // sampled from these rows instead of uniformly in the gas — this is how the
    // thermal self-shielding absorption profile (captures within ~mm of the gas
    // entrance face) enters the signal kinematics.  Empty = uniform (default).
    std::string pairVertexLibFile;
    // Library rows whose volume contains this string are used (default the
    // gas; e.g. He3Cell_Window for S2 window internal pairs).
    std::string pairVertexVol = "He3Gas";

    bool        singleParticle            = false;
    std::string singleParticleName        = "e-";
    double      singleParticleEnergy_MeV  = 8.0;
    double      singleParticleTheta_deg   = 90.0;
    double      singleParticlePhi_deg     = 0.0;

    // ── Neutron-beam mode (event_type = 2) ──────────────────
    // Fires neutrons along +Y from y = neutronGunY_cm with energy sampled
    // from the EAR2 evaluated flux and transverse position + direction from
    // the energy-binned 2D beam profile at the station (data/ear2_profile_*).
    bool        neutronMode    = false;
    std::string neutronFluxFile;     // Final_evaluated_flux_Phase4_EAR2.root (or the Ph3 file)
    std::string neutronProfileFile;  // ear2_profile_*.root (nTof_x17/ear2_beam); NOT lamda2DvsEn
    // --beam-turn deg: the profile table is in the axes of n_TOF's FLUKA geometry (z along the EAR1 beam).  The EAR2 hall is turned by 141.84 deg against
    // them (to be confirmed by n_TOF): our x (north, arm D) = -(x sin a + z cos a), our z (east, arm A) = x cos a - z sin a.  Unset (-1) = table axes used as ours, as before.
    double      beamTurn_deg = -1.;
    double      neutronBeamX_mm = 0.0;    // beam-axis offset from the world origin (--beam-offset)
    double      neutronBeamZ_mm = 0.0;
    double      neutronEmin_eV = 1e-3;    // sampling window
    double      neutronEmax_eV = 1000.0;  // default: < 1 keV (X17 ROI)
    double      neutronGunY_cm = -20.0;   // start position upstream of vessel tip

    // ── ILL reactor beam (--beam ill; HANDOFF_SIM.md §5a, x17_facility_search) ──
    // PF1B fed by the H113 ballistic supermirror guide (Abele et al.,
    // nucl-ex/0510072).  λ from the measured spectrum (Eq. 11 fit, particle
    // flux, CSV lambda_A,dPhi_dlambda_per_A,...); a round defining aperture of
    // radius illBeamRadius_mm at the gun plane, illGunDist_mm upstream of the
    // cell entrance window; divergence uniform in |θ_h|,|θ_v| ≤ κ·λ; each ray
    // back-projected illExitDist_mm to the 60 × 200 mm guide exit and rejected
    // if it misses it (weight 1 + grad·x_h/30 mm across the width, applied by
    // rejection so events stay unweighted).  Collimator captures are not
    // tracked (site background).  The 200 mm (vertical) side of the exit maps
    // onto sim axis illVerticalAxis ('x' or 'z'); the beam stays +Y.
    bool        illBeam            = false;
    std::string illSpectrumFile;            // data/beam/h113_spectrum.csv
    double      illBeamRadius_mm   = 10.0;  // defining aperture radius
    double      illGunDist_mm      = 300.0; // aperture → entrance window
    double      illExitDist_mm     = 1200.0;// guide exit → aperture
    double      illExitW_mm        = 60.0;  // exit width (horizontal)
    double      illExitH_mm        = 200.0; // exit height (vertical)
    double      illExitGrad        = 0.05;  // weight 1 + grad·(x_h / half-width)
    double      illKappa_rad_per_A = 0.0017;// κ_eff = 0.017 rad/nm
    char        illVerticalAxis    = 'z';
    double      illLambdaFixed_A   = 0.0;   // >0: mono-λ instead of the spectrum (V1 slabs)

    // ── Cosmic muons (--cosmic; event_type = 4; HANDOFF_SIM.md §5e) ──────────
    // μ± (charge ratio 1.27) from a cosmicPlane_mm square plane cosmicHeight_mm
    // above the target, perpendicular to the vertical axis (illVerticalAxis —
    // at the ILL the zenith is perpendicular to the beam, unlike at n_TOF).
    // Zenith angle from the flux through a horizontal plane, ∝ cos³θ sinθ
    // (cos²θ intensity), θ < 85°; momentum from the Reyna (2006) sea-level
    // vertical spectrum, 0.2–1000 GeV/c (flat in log p below 1 GeV/c, where the
    // fit is not defined).  Live time: N / (J·A), J = 1 cm⁻² min⁻¹ through a
    // horizontal surface (PDG), A = plane area — printed at the end of the run.
    bool        cosmic          = false;
    double      cosmicPlane_mm  = 3000.0;
    double      cosmicHeight_mm = 1500.0;

    // ── Thermal scattering S(α,β) for solids (G4ThermalNeutrons) ──────────────
    // −1 = auto (on with --beam ill / --target cell, off otherwise, so n_TOF
    // runs are unchanged); 0 = off; 1 = on.  Uses the G4NDL TS tables for the
    // NIST materials that have them (G4_Al, G4_Be, G4_GRAPHITE, G4_Fe, ...).
    int         thermalScattering  = -1;

    // ── Target: the 500 bar capsule (default) or a low-pressure ³He cell ──────
    // Cell (--target cell; HANDOFF_SIM.md §5b): ³He gas column of length
    // cellLength_mm and radius cellRadius_mm along +Y, starting at y = cellYw_mm
    // (the entrance window's downstream face).  Cylindrical skin outside the
    // gas, an optional rod cage inside it at the skin radius, a window disk in
    // the aperture of an upstream Al end ring, a ⁶LiF halo scraper upstream of
    // that ring, and a downstream end cap.  Materials are "Name:thickness_mm"
    // with Name ∈ {Be, Al, Mylar, Kapton, LiF6, CFRP, Fe, C}.
    bool        cellTarget         = false;
    double      cellPressure_bar   = 1.0;
    double      cellLength_mm      = 300.0;
    double      cellRadius_mm      = 40.0;
    double      cellYw_mm          = -21.6;
    std::string cellSkin           = "Mylar:0.012";
    int         cellRods           = 0;      // 0 = none; else 1 flat + (N−1) round CFRP
    double      cellRodRound_mm    = 2.0;    // round rod diameter
    double      cellRodFlatW_mm    = 12.0;   // flat rod width (tangential)
    double      cellRodFlatT_mm    = 1.5;    // flat rod thickness (radial)
    std::string cellWindow         = "Be:0.5";
    double      cellApertureR_mm   = 15.0;   // window / upstream-ring aperture radius
    std::string cellEndCap         = "Al:8"; // "Al:8" or "Al:8+LiF6:3" (LiF on the gas side)
    double      cellRingThick_mm   = 8.0;    // upstream end ring thickness
    std::string cellRingMat        = "Al";   // upstream end ring material (CellMat name)
    double      cellRingLiner_mm   = 0.0;    // ⁶LiF annulus on the ring's gas side (0 = none)
    std::string flightTubeGas      = "";     // He / Vac: beam flight tube gun → cell (empty = air)
    double      flightTubeR_mm     = 30.0;   // tube inner radius
    std::string flightTubeWall     = "Al:1"; // tube wall Mat:mm
    std::string flightTubeWin      = "Mylar:0.025"; // tube upstream window (at the gun) Mat:mm
    double      cellRingLand_mm    = 6.0;    // ring/cap radial land beyond the skin
    double      cellScraperRin_mm  = 12.0;   // ⁶LiF scraper inner radius (0 = no scraper)
    double      cellScraperT_mm    = 5.0;    // ⁶LiF scraper thickness

    // ── LNL ⁷Li(p,e⁺e⁻)⁸Be target region (--target li; x17_facility_search/lnl/GEANT_PREP.md) ──
    // A thin vacuum chamber along the beam (+Y) replaces the ³He target.  Inside
    // it, upstream first: the Li film (⊥ beam, downstream face at y = 0, so all
    // vertices sit in it), the backing foil right behind it, an annular holder
    // frame behind the backing outside the beam spot, and the beam dump.  The
    // proton beam itself is not tracked: pairs (--energy/--mass/--ipc) and
    // --gamma-lines start in the film from a Gaussian beam spot.
    //   film     Mat:ug_cm2   Mat ∈ {Li2O, LiF, Li}  (natural Li, Li₂O 2.01, LiF 2.635, Li 0.534 g/cm³)
    //   backing  Mat:um       (Al, C, Cu, ...; "none" = self-supporting film)
    //   holder   Mat:mm       annulus [liHolderRin_mm, liHolderRout_mm] ("none" = no frame)
    //   chamber  Mat:t_mm:r_mm  tube wall around a vacuum bore of radius r, |y| ≤ liChamberHalfLen_mm,
    //            closed by flanges of liFlange (upstream one with a liFlangeHoleR_mm beam hole)
    //   dump     Mat:mm at y = liDumpDist_mm ("none" = beam leaves the chamber)
    // Volume names: LiTarget_Film, LiTarget_Backing, LiTarget_Holder,
    // LiChamber_Vac, LiChamber_Wall, LiChamber_Flange, BeamDump.
    bool        liTarget           = false;
    std::string liFilm             = "Li2O:300";
    std::string liBacking          = "Al:10";
    std::string liHolder           = "Al:1";
    double      liHolderRin_mm     = 10.0;
    double      liHolderRout_mm    = 20.0;
    std::string liChamber          = "CFRP:0.4:25";
    double      liChamberHalfLen_mm = 300.0;
    std::string liFlange           = "Al:5";
    double      liFlangeHoleR_mm   = 10.0;
    std::string liDump             = "Ta:2";
    double      liDumpDist_mm      = 250.0;
    double      liSpotSigma_mm     = 2.0;    // Gaussian beam spot (x, z), as MEG II

    // ── γ-line source (--gamma-lines E:w,E:w,...; event_type 3) ─────────────
    // One isotropic mono-energetic γ per event from the pair-vertex
    // distribution (the beam spot in the film with --target li), the line
    // drawn with probability ∝ w.  EventTree.inv_mass carries E_γ, so each
    // line can be reweighted in analysis.  For EPC, γ singles and accidentals
    // from the target region; does not need a capture library.
    std::string gammaLines;

    // --al-cascade: energy-conserving 27Al(n,gamma) cascade from the measured primaries (AlCaptureCascade.hh)
    // instead of G4NeutronHP's, which emits the 7.72 MeV gamma 2.5 times too often.  Default off.
    bool alCascade = false;
    // --pixe off|k|full: K X-rays after ionisation by electrons.  k = KXrayProcess (Z 13-30, no time cost), full = Geant4's PIXE
    // (all shells, ~20 x slower, K rates equal within 10 %).  X-rays after photoabsorption are always on.
    std::string pixe = "off";
    // --fast-field <sigma.csv> <K_out> <K_caps>: with --neutron, no decays: write 12C(n,p)12B points to <out>_np.csv.  Every neutron step in
    // carbon gives Poisson(K n_C L sigma(E)) points; K_caps applies inside the capsule.  Only neutrons above the threshold are followed.
    double cfrpScale = 1.;                 // --cfrp-scale: density factor of the CAPSULE's CFRP wrap; shape unchanged, so 12B vertex lists stay valid (liquid vessel not scaled)
    std::string fastFieldFile; double fastFieldK = 100., fastFieldKcaps = 5.;
    // --skim <wall MeV>:<plastic MeV>: write only events in which some arm has a wall bar and a plastic bar above these deposits
    double skimWall_MeV = 0., skimPlas_MeV = 0.;
    // --ion Z:A: the primary is an ion at rest at a --pair-vertex-lib point, decayed by G4RadioactiveDecay (event_type 5).
    // n_TOF: --ion 5:12 with CFRP vertices = the 12B of the flash (12C(n,p)), which makes the late triggers.
    int ionZ = 0, ionA = 0;

    // Bare slab (--slab Mat:mm; V1 thermal-scattering check): a disk of radius
    // slabRadius_mm (default 50 mm) and the given thickness centred at the
    // origin, normal to the beam, in place of any target.  Materials as for the
    // cell.  Also the July 2026 B4C target (--slab B4C:2.5).
    std::string slab;
    double      slabPos[3] = {0., 0., 0.};   // --slab-pos x,y,z [mm]
    // ---- the EAR2 room and its scoring (holistic3/room, 2026-12-27) ----
    double      wrap_mm   = 0.9;             // --wrap-mm: thickness of the capsule's CFRP wrap (0.9 = drawn)
    double      wrapBr_g = 0.;               // --wrap-br-g
    // --pub-capsule: the build published in arXiv:2601.01168 p.3 (25 mm outside, 1.2 mm fibre, 0.5 mm Al): bore 21.6 mm, liner 22.6 mm.
    // The drawn radii are scaled and the lengths kept (assumed).  Sets --wrap-mm 1.2 unless that option is given too.
    bool        pubCapsule = false;
    std::string wrapProfile;                 // --wrap-profile FILE: lines "z r" [mm], outer surface of the wrap (replaces --wrap-mm)
    // --crossing <Emin MeV>[:cx,cy,cz[:hx,hy]]: 12B electrons above Emin from the --pair-vertex-lib points (births in the counters), in ALL
    // directions.  Part of them is aimed at a rectangle 2hx x 2hy around (cx,cy,cz); EventTree.weight corrects for it (mean 1 per electron).
    double      crossEmin_MeV = -1.;
    double      crossC[3] = {0., 0., 0.}, crossH[2] = {300., 250.}, crossAimed = 0.7;
    double      skimWall2_MeV = 0.;          // --skim2: a second arm needs a wall bar above this too
    double      pairKill_mm = 0.;            // --pair-kill: stop what can no longer reach a chamber, and what passes |x|,|z| > this
    bool        july = false; double julyPl_cm = 12.7, julyLs_cm = 3., julyV_cm = -4.;   // --july plFront,lsFront,v [cm from the wall's back]: until 14 July the bars stood outside the liquid cells
    std::string roomFile;                    // --room FILE: table of export_room.py
    std::string roomDrop;                    // --room-drop tag,tag
    std::string roomScale;                   // --room-scale tag:factor,...  (density)
    std::string roomCable = "lszh";          // --room-cable lszh|pvc
    double      roomHyd   = 0.01;            // --room-hyd: hydrogen mass fraction of the concrete
    int         roomCheck = 0;               // --room-check N: overlap test with N points per volume
    std::string roomLog;                     // --room-log FILE
    bool        tsHydrogen = false;          // --ts-h: bound hydrogen S(a,b)
    bool        score     = false;           // --score: lean output of RoomScorer (<out>_clu.root, <out>_tally.csv), times since the flash
    double      tkill_ms  = 100.;            // --tkill-ms: neutrons later than this are stopped (--score)
    double      gunStart_cm = 1e9;           // --gun-start-cm: beam neutrons start on this plane, traced back from the profile plane
    std::string haloType = "n";              // --halo-type n | g | all
    std::string halo;                        // --halo FILE: second source, sampled from a phase-space table (see X17PrimaryGenerator)
    std::string hadron = "FTFP_BERT";        // --hadron FTFP_BERT|QGSP_BIC|FTFP_INCLXX (all with HP)
    double      slabRadius_mm = 50.0;

    // Cross-section biasing (variance reduction for the rare ³He(n,γ) channel).
    // >1 scales the nCapture cross-section *in the He3Gas only* (region-scoped
    // operator, so wall/scint H-captures are untouched and transport is intact).
    // Each biased capture carries weight 1/factor; sum weights in analysis.
    double      biasNCaptureFactor = 1.0;   // 1.0 = analog (off)
    // Same occurrence biasing of nCapture, separately, in the cell's solid
    // volumes (window, end ring/cap, skin, rods, ⁶LiF) and in the air (World
    // LV only; daughters are not biased).  High-statistics wall-capture γ
    // background with Geant4's own HP capture photons, in place of a line-list
    // γ-source run.  Every count downstream is weighted by EventTree.weight.
    // Thin parts (window, skin, rods) take biasWallFactor; thick ones (8 mm
    // Al end ring and cap, ⁶LiF) take biasThickFactor, kept small so that
    // B·Σ_c·t ≲ 1 — a large factor on 8 mm Al saturates, and the neutrons
    // that cross it unabsorbed then carry survival weights ~e^(B Σ t).
    double      biasWallFactor     = 1.0;
    // nCapture occurrence biasing in the n_TOF ³He capsule's Al vessel
    // (He3Cap_Al only; not the CFRP, not the gas).  For Al-capture track
    // libraries (nTof_x17 capsule_pose): ~0.3 % of beam neutrons capture in
    // the capsule Al, so the analog run wastes almost every event.  Keep
    // B·Σ_c·t ≲ 1 on the 5.5 mm nose (Σ_c ~0.03-0.07 /cm at 1-25 meV):
    // B ~ 20.  Captures carry weight 1/B (EventTree.weight).
    double      biasCapsuleFactor  = 1.0;
    // nCapture occurrence biasing in the --slab disk.  For B4C, nCapture is the
    // rare ¹⁰B(n,γ) branch (0.29 b against 3840 b of (n,α), which Geant4 runs as
    // neutronInelastic and is not biased), so B ~ 10³ makes the γ branch a few
    // per cent of absorptions.  Captures carry weight 1/B (EventTree.weight).
    double      biasSlabFactor     = 1.0;
    double      biasThickFactor    = 1.0;
    double      biasAirFactor      = 1.0;

    // ── Gamma-source mode (event_type = 3, biased wall-background) ──
    // Re-emits capture-cascade gammas from a capture-vertex library CSV
    // (produced by scripts/make_capture_library.py from a neutron run).
    // CSV columns: volume,x_mm,y_mm,z_mm   (volume ∈ He3Cap_Al, He3Cap_CFRP)
    bool        gammaSourceMode = false;
    std::string captureLibFile;

    // ── Trajectory dump (event-display / cross-check) ───────
    // When set, writes per-step trajectories of neutrons and their charged
    // secondaries for the first trajDumpMaxEvents events to
    // <outFile>_traj[_t<tid>].csv.  Intended for neutron-path event displays
    // in the target; pair with a narrow --emin/--emax window for a
    // ~mono-energetic beam.  Cheap, but neutrons that fully thermalise take
    // thousands of elastic steps — keep the event count small.
    bool        trajDump          = false;
    int         trajDumpMaxEvents = 20;

    // ── Gas mixture ─────────────────────────────────────────
    std::string gas = "ArIso";

    // ── Background cross-check toggles ──────────────────────
    // Swap the He-3 capsule Al vessel for vacuum (G4_Galactic): isolates
    // whether the Al(n,g) 7.72 MeV capture-gamma background actually drives
    // the observed thermal-gate rate. Geometry (CFRP wrap, gas) is unchanged.
    bool   disableAlCapsule = false;
    // Gamma production-cut override (PhysicsList::SetCuts default 100 um).
    // Sensitivity check: does the observed capture/pair physics depend on
    // where Geant4 stops explicitly tracking secondary photons/electrons.
    double gammaCut_um      = 100.0;

    // ── He-3 target dimensions (from STEP file: MASTINU X17 HPRV 00 01) ──
    // Gas bore: cylinder r=10 mm + r=10 mm hemispherical end caps (capsule shape)
    double he3_radius_cm      = 1.0;   // bore radius [cm]  (D=20 mm per STEP)
    double he3_half_length_cm = 2.0;   // half-length of cylinder section [cm]  (L=40 mm per STEP)

    // ── MM + trigger scint wall geometry ────────────────────
    // MM window front-face distance from origin.  Measured 2026-06-30: the
    // beam/target sit at the centre of the (roughly square) box formed by the
    // four inner mylar faces, so each face is half its opposing pair-span from
    // the origin — ±X arms (D,B): 40.8 cm span → 20.40 cm; ±Z arms (A,C):
    // 40.9 cm span → 20.45 cm.  (See GEOMETRY_COORDINATE_CONVENTION.md.)
    double mm_distance_x_cm = 20.40;  // ±X arm (D,B) window front face from origin [cm]
    double mm_distance_z_cm = 20.45;  // ±Z arm (A,C) window front face from origin [cm]

    // Drift gap of each chamber [mm] (--drift-gaps D,B,A,C in sim arm order; 0 = the module's 30 mm frame height).
    // The mesh stays where the frame puts it and the cathode moves, so the window-cathode gas gap takes the difference
    // (5 mm + 30 - gap) and the window-to-mesh depth is unchanged.
    double mm_drift_gap_mm[4] = {0.0, 0.0, 0.0, 0.0};

    // Per-MM tangential "pinwheel" shift [cm]: each MM is slid ⟂ its outward
    // normal in a clockwise (top-down) sense, along −uHat.  Indexed by sim arm:
    //   [0]=D(+X)  [1]=B(−X)  [2]=A(+Z)  [3]=C(−Z).
    // Measured 2026-06-30, halved 2026-07-14 (earlier values were 2× too large).
    double mm_pinwheel_shift_cm[4] = {1.55, 1.575, 1.635, 1.73};

    // ── MM active area (measured 2026-08-11; was an unsourced 38 × 34 cm) ──
    // u is the full metallised strip region: 512 strips at 0.78 mm, 398.58 mm
    // centre to centre plus one pitch of metal = 399.36 mm.  There is NO
    // passivation on this axis.
    // v loses ~19 mm at each end to a passivated band on the strip plane, so
    // the efficient extent is 359.9 ± 1.8 mm.  NOTE THE AXIS: the passivated
    // plane is the chamber's FEU-Y plane, which is the one along the BEAM --
    // putting the small number on u instead is the easy mistake here.
    // The band is centred (midpoint 199.1 mm against a strip-plane centre of
    // 199.3 mm), so no placement offset comes with this.
    //
    // Sources, agreeing to 1-2 mm by two independent methods:
    //   * June 2026 cosmic bench, efficiency 50 % points against the M3
    //     telescope, all five chambers -- nTof_x17/common/mx17_active_area.py.
    //   * n_TOF beam run_79, paired strip clusters, chambers A/B/C, no external
    //     reference -- nTof_x17/ntof_active_area/report.html.
    double mm_size_u_cm    = 39.9;   // MM active area: u [cm]
    double mm_size_v_cm    = 36.0;   // MM active area: v (along beam) [cm]

    // ══════════════════════════════════════════════════════════════════════
    //  Detector stack, inside → out (measured 2026-07-15; see
    //  GEOMETRY_CHANGE_CHECKLIST.md):  MM → SiPM wall → plastics → 1 LS layer.
    //  Depths below are quoted from the MM drift-mylar FRONT face (w = 0).
    //  The MM + PCB build is unchanged; the air gap after the PCB simply grows
    //  so the SiPM container front lands at the measured distance.
    // ══════════════════════════════════════════════════════════════════════

    // ── SiPM trigger-scintillator wall (50×50 cm, 20 bars of 2.5 cm) ────────
    // Centered on the mechanical STRUCTURE (u = 0), NOT on the pinwheel-shifted
    // MM.  Only 16 of the 20 bars are instrumented; the read-out window is
    // shifted 1 bar toward the MM (drop 3 bars on the far side, 1 on the MM
    // side).  Un-read bars are omitted from the sim (drawn transparent in the
    // diagrams).  Bars run along beam (v); array runs along the tangent (u).
    double sipm_front_from_mylar_cm = 11.0;  // mylar front → SiPM container front (measured)
    double sipm_container_depth_cm  = 3.5;   // SiPM container depth (measured 2026-07-17, all walls; was 3.3)
    double sipm_bar_width_cm        = 2.5;   // one bar width (u)
    int    sipm_n_bars              = 20;    // total bars across the 50 cm wall
    int    sipm_n_readout           = 16;    // instrumented bars (rest removed from sim)
    int    sipm_readout_shift_bars  = 1;     // read-out window shift toward the MM [bars]
    double sipm_scint_thick_cm      = 0.3;   // active scint depth (centered in container)
    double sipm_size_v_cm           = 50.0;  // bar length along beam (v)

    // ── Plastic scintillators (2 bars per arm, individually tape-wrapped) ───
    // Two 20×30 cm bars side-by-side in u, behind the SiPM wall.  Centered on
    // the MM (inherit the per-arm pinwheel shift) both horizontally (u) and
    // vertically (v = 0).
    double backscint_u_cm      = 20.0;  // each bar: u [cm]
    double backscint_v_cm      = 30.0;  // each bar: v (along beam) [cm]
    double backscint_thick_cm  = 2.0;   // each bar: depth [cm]  (2.0 cm PVT + 20µm Al + 200µm mylar tape; corrected 2026-07-20, was 2.5)
    double backscint_gap_cm    = 0.3;   // gap between wrapped bars [cm]
    double backscint_tape_um   = 200.0; // black mylar tape (outermost) [µm]
    double backscint_al_um     = 20.0;  // Al foil on scintillator surface [µm]
    // SiPM container back → plastics front, per arm [0]=D [1]=B [2]=A [3]=C
    // (measured 2026-07-17; was a uniform 7 cm placeholder)
    double gap_sipm_to_plastic_cm[4] = {6.5, 6.1, 6.3, 6.1};

    // Trigger-plastic study (x17_facility_search/trigger_plastics): replace the
    // two bars by ONE slab per arm of bigPlastic_u × v × thick cm (same front
    // face, same wrapping, centred on the MM), scored as "BackScintL".  Made
    // deliberately oversized so that any smaller plastic (width, length,
    // thickness) is cut out of its hits offline.  0 = off (the as-built bars).
    double bigPlastic_u_cm     = 0.0;
    double bigPlastic_v_cm     = 0.0;
    double bigPlastic_thick_cm = 0.0;
    // Omit the LS vessels (and their PMTs) — the plastics-replace-LS option.
    bool   noLS = false;
    // Neutron shield wrapped around each plastic (outside the tape), "MAT:mm",
    // MAT = LiF6 (95 % 6Li) or B4C.  Empty = none.  The plastic's front face
    // moves back by the shield thickness.
    std::string plasticShield = "";

    // ── Liquid scintillator vessel (1 per arm, STEP-derived) ───────────────
    // Source: STEP "LS X17.step" (Shapr3D export 2026-06-10, solid 'Corpo 03',
    // products SCINT1/SCINT2).  CFRP vessel: flat slab (45×45 cm face) +
    // 9 cm funnel lofting the slab cross-section down to a Ø50 mm neck where
    // the PMT is inserted halfway.  Liquid = slab + funnel + neck up to the
    // PMT face; filled with 6.5 L, so the slab faces bulge outward — modelled
    // as two ellipsoid domes whose height is solved from the fill volume
    // (≈13 mm/side).  STEP fine details dropped: r=3.5 mm fill tube along the
    // face, r=9 mm boss, r=4–10 mm edge fillets.  Wall = 2.6 mm CFRP
    // (2.0 structural + 0.6 liner; the 40 µm Al liner is neglected).
    // Placement surveyed 2026-07-17 (see the per-arm fields below):
    //   • Orientation: vessels VERTICAL on B and C (neck+PMT up, +v) and
    //     HORIZONTAL on A and D (neck+PMT along +u = "to the right when
    //     looking from behind the wall toward the target").
    //   • Depth: measured SiPM-container back → FLAT slab front face (taken
    //     at the vessel edge, off the bulge), per arm.
    //   • Height (v): from the bottom-bar survey — SiPM enclosures 62 cm
    //     tall with the SiPM bars assumed centred; a bar sits 6.8 cm above
    //     the enclosure bottom (DOUBLE-CHECK this 6.8); LS vessel bottoms
    //     measured above that bar: D 1.6, B 1.7, A 1.7, C 1.6 cm.  Chain:
    //     slab centre v = −31 + 6.8 + bottom + (slab half-height), where the
    //     half-height is 45.06/2 (vertical, B/C) or 45.12/2 (horizontal,
    //     A/D).  All four land within ±0.7 mm of v = 0.
    //   • Tangential (u), surveyed 2026-07-18: measured against a 60 cm
    //     horizontal reference centred on the SiPM wall (structure u = 0),
    //     left/right as seen from behind the wall (right = +u).  Left-edge
    //     distances (reference left edge → slab left edge) D/B/A/C =
    //     8.3/6.1/8.1/5.7 cm ⇒ slab centre u = d_L − 30 + half-width
    //     (22.53 horizontal A/D, 22.56 vertical B/C).  Right-edge
    //     cross-checks close the 60 cm to within 0.2–1.2 mm (B, C) and
    //     2.6–6.6 mm (D, A — likely the rounded slab corner); left trusted.
    //     B/C land on their pinwheel MM centres (≤2.4 mm); A/D sit ~2.3 cm
    //     right of theirs.
    double ls_slab_u_cm        = 45.12;  // slab outer width, u [cm]   (STEP 451.2 mm)
    double ls_slab_v_cm        = 45.06;  // slab outer length, v [cm]  (STEP 450.6 mm)
    double ls_slab_thick_cm    = 2.12;   // slab outer thickness, unbulged [cm] (STEP 21.2 mm)
    double ls_wall_mm          = 2.6;    // CFRP wall [mm] (2.0 structural + 0.6 liner)
    double ls_funnel_len_cm    = 9.0;    // funnel length: slab → neck [cm] (STEP 90 mm)
    double ls_neck_len_cm      = 12.97;  // neck cylinder length [cm]  (STEP 129.7 mm)
    double ls_neck_r_cm        = 2.5;    // neck outer radius [cm]     (STEP r=25 mm)
    double ls_fill_liters      = 6.5;    // liquid fill volume [L] → sets bulge dome height
    double ls_pmt_insert_frac  = 0.5;    // PMT window depth into the neck (fraction of neck)
    double ls_pmt_r_cm         = 2.2;    // PMT envelope radius [cm] (fits Ø44.8 neck bore)
    double ls_pmt_len_cm       = 11.5;   // PMT envelope length [cm]
    double ls_pmt_glass_mm     = 2.0;    // PMT borosilicate wall [mm]
    // Per-arm placement, arm order [0]=D [1]=B [2]=A [3]=C (measured 2026-07-17):
    // SiPM container back → FLAT slab front face (edge measurement, off the bulge):
    double ls_front_from_sipm_back_cm[4] = {12.3, 12.7, 12.3, 12.7};
    // Vessel rotation about the local w (depth) axis:
    //   0 = long axis vertical, neck/PMT up (+v);  −90 = horizontal, neck +u.
    double ls_rot_deg[4] = {-90.0, 0.0, -90.0, 0.0};
    // Slab-centre height relative to the beam (v = 0), from the bottom-bar
    // survey chain above:
    double ls_offset_v_cm[4] = {-0.04, +0.03, +0.06, -0.07};
    // Slab-centre u relative to the STRUCTURE (SiPM-wall centre, u = 0),
    // from the 60-cm-reference survey above (2026-07-18).  NB: the LS is
    // placed against the STRUCTURE, not the pinwheel-shifted MM.
    double ls_center_u_cm[4] = {+0.83, -1.34, +0.63, -1.74};
};
