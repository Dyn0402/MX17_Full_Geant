// mx17_full_sim.cc
// MX17 full 4-arm Geant4 simulation.
// X17 → e+e- pairs tracked through the full detector stack.

#include "G4RunManager.hh"
#include "G4MTRunManager.hh"
#include "G4UImanager.hh"
#include "Randomize.hh"
#include "G4SystemOfUnits.hh"
#include "G4Version.hh"

#include "DetectorConstruction.hh"
#include "PhysicsList.hh"
#include "ActionInitialization.hh"
#include "SimConfig.hh"

#include <iostream>
#include <string>
#include <ctime>
#include <sstream>
#include <vector>
#include <algorithm>

static void PrintUsage() {
    std::cerr << "Usage: mx17_full_sim [options] [macro_file]\n"
              << "Options:\n"
              << "  -n <nevents>     Number of events (default: 10000)\n"
              << "  -o <output>      Output file base name (default: x17_output)\n"
              << "  -s <seed>        Random seed (default: time-based)\n"
              << "  -t <nthreads>    MT threads (default: 1)\n"
              << "  -g <gas>         Gas (default: ArIso). ArIso = Ar/iC4H10 95/5 (cosmic bench);\n"
              << "                   ArIso9010 = 90/10 (n_TOF production runs); ArCO2Iso = 93/5/2\n"
              << "                   (SPS CO2 epoch, NSW); ArCF4Iso = 88/10/2 (SPS CF4 epoch);\n"
              << "                   also ArCF4, ArCO2 (70/30), HeEth, NeIso, NeCF4, Pure*\n"
              << "  -v               Verbose output\n"
              << "  --single <name> <E_MeV> <theta_deg> <phi_deg>\n"
              << "                   Single-particle mode (e.g. --single e- 8 90 0)\n"
              << "  --neutron <flux.root> <profile.root>\n"
              << "                   Neutron-beam mode: EAR2 flux + 2D beam profile table\n"
              << "                   (data/ear2_profile_*.root; lamda2DvsEn is refused)\n"
              << "  --beam-offset <x_mm> <z_mm>  Neutron beam axis offset from the origin\n"
              << "  --gun-y-cm <y>   Neutron gun plane (default -20; = profile table height)\n"
              << "                   (data/fluxEAR2-Ph3_in_different_units.root,\n"
              << "                    data/lamda2DvsEn_EAR2.root)\n"
              << "  --bias-ncapture <factor>\n"
              << "                   Scale the ³He(n,γ) cross-section in the gas by <factor>\n"
              << "                   (variance reduction for the rare radiative channel; each\n"
              << "                   biased capture carries weight 1/factor). Neutron mode only.\n"
              << "  --no-al          Replace the He3 capsule Al vessel with vacuum (cross-check:\n"
              << "                   does removing Al kill the capture-gamma background).\n"
              << "  --bias-wall <f> / --bias-thick <f> / --bias-air <f>\n"
              << "                   Same nCapture biasing in the cell's thin walls (window, skin,\n"
              << "                   rods) / thick parts (Al ring + cap, 6LiF) / the World air\n"
              << "  --bias-slab <f>\n"
              << "                   nCapture biasing in the --slab disk (B4C: the ¹⁰B(n,γ) branch;\n"
              << "                   ~1e3; weight 1/f in EventTree)\n"
              << "  --bias-capsule <f>\n"
              << "                   nCapture biasing in the n_TOF ³He capsule Al vessel only\n"
              << "                   (Al-capture track libraries; ~20; weight 1/f in EventTree)\n"
              << "  --gamma-cut-um <um>\n"
              << "                   Override the gamma production cut (default 100 um).\n"
              << "  --emin <eV>      Neutron sampling window minimum (default: 1e-3)\n"
              << "  --emax <eV>      Neutron sampling window maximum (default: 1000)\n"
              << "  --gamma-source <capture_lib.csv>\n"
              << "                   Biased wall-background mode: capture-cascade gammas\n"
              << "                   from a capture-vertex library (make_capture_library.py)\n"
              << "  --trajdump [N]   Dump per-step neutron(+secondary) trajectories for the\n"
              << "                   first N events (default 20) to <out>_traj[_t<tid>].csv\n"
              << "                   (event displays; use -t 1 + narrow --emin/--emax)\n"
              << "  --mass <MeV>     X17 mass (default: 16.8)\n"
              << "  --mechanics <csv> place the passive n_TOF arm mechanics (wall plates, bar frames, brackets,\n"
              << "                   corner posts) from the CAD table, e.g. data/geometry/ntof_mechanics_g4.csv\n"
              << "  --x17-tau <ps>   X17 proper lifetime: the pair starts betagamma*c*tau*(-ln u)\n"
              << "                   from the production vertex along the X17 (default 0 = prompt)\n"
              << "  --energy <MeV>   4He* transition energy for both X17 and IPC (default: 20.58)\n"
              << "  --ipc <frac>     IPC fraction 0..1 (0=all X17, 1=all IPC, default: 0.5)\n"
              << "  --ipc-multipole ansatz|M1|E0|E1\n"
              << "                   IPC kinematics: legacy 1/M isotropic ansatz (default) or\n"
              << "                   the exact Born distribution of one multipole (ipc_born.py)\n"
              << "  --ipc-min-open <deg>\n"
              << "                   Born IPC only: generate only pairs with lab opening angle >= deg\n"
              << "                   (rejection; normalise by the Born fraction above the cut)\n"
              << "  --pair-vertex-lib <lib.csv>\n"
              << "                   Sample X17/IPC vertices from a He3Gas capture-position\n"
              << "                   library (make_capture_library.py --gas-lib) instead of\n"
              << "                   uniformly in the gas (thermal self-shielding profile)\n"
              << "  --pair-vertex-vol <name>  library volume to use (default He3Gas)\n"
              << "  --dist <cm>      Arm distance from target (default: 22.0)\n"
              << "\n  ILL (HANDOFF_SIM.md in x17_facility_search/ill):\n"
              << "  --beam ill <spectrum.csv>\n"
              << "                   Neutron mode with the PF1B/H113 reactor beam (λ from the\n"
              << "                   CSV, divergence κλ, guide-exit acceptance by back-projection)\n"
              << "  --beam-radius <mm>   defining aperture radius (default 10)\n"
              << "  --gun-dist <mm>      aperture → cell entrance window (default 300)\n"
              << "  --exit-dist <mm>     guide exit → aperture (default 1200)\n"
              << "  --vertical-axis x|z  sim axis carrying the exit's 200 mm side (default z)\n"
              << "  --lambda <A>         mono-wavelength instead of the spectrum\n"
              << "  --kappa <rad/A>      divergence slope (default 0.0017; 0 = pencil)\n"
              << "  --slab <Mat:mm>      bare Ø100 mm slab at the origin instead of a target\n"
              << "  --slab-radius <mm>   slab radius (default 50)\n"
              << "  --ts | --no-ts       force thermal scattering for solids on/off\n"
              << "                       (default: on with --beam ill, --target cell, --slab)\n"
              << "  --cosmic             cosmic muons from a 3 x 3 m plane 1.5 m above the target\n"
              << "                       (zenith along --vertical-axis; event_type 4)\n"
              << "  --target capsule|cell|li\n"
              << "  --cell-pressure <bar> --cell-length <mm> --cell-radius <mm> --cell-yw <mm>\n"
              << "  --skin <Mat:mm>  --rods <N>  --window <Mat:mm>  --aperture <mm>\n"
              << "  --end-cap <Mat:mm[+Mat:mm]>  --scraper <rin_mm:t_mm | none>\n"
              << "  --endcap-ring <t_mm:land_mm>  --ring <Mat>  --ring-liner <mm>\n"
              << "  --flight-tube <He|Vac>[:r_mm]  --tube-wall <Mat:mm>  --tube-window <Mat:mm>\n"
              << "\n  LNL (x17_facility_search/lnl/GEANT_PREP.md), with --target li:\n"
              << "  --film <Li2O|LiF|Li:ug_cm2>   (default Li2O:300)   --backing <Mat:um[+Mat:um..]|none> (Al:10)\n"
              << "  --holder <Mat:mm|none> (Al:1)  --holder-r <rin_mm:rout_mm> (10:20)\n"
              << "  --chamber <Mat:t_mm:r_mm> (CFRP:0.4:25)  --chamber-len <half_mm> (300)\n"
              << "  --flange <Mat:mm> (Al:5)  --dump <Mat:mm|none> (Ta:2)  --dump-dist <mm> (250)\n"
              << "  --spot-sigma <mm>    Gaussian beam spot for pair / gamma vertices (default 2)\n"
              << "  --target-y <mm>      move film + backing + holder (and the vertices) along the beam (0)\n"
              << "  --shape flat|dome|ogive|window  no chamber for dome/ogive/window: the target ends the beam pipe\n"
              << "  --dome <Mat:R_mm:t_um[+Liner:um]> (Cu:11:200)  --dome-rim <w_mm:h_mm>\n"
              << "  --ogive <Mat:t_um[+Liner:um]> (Cu:200)  the 27 Oct CAD shell (OgiveProfile.hh)\n"
              << "  --ogive-liner-r <mm>  liners and film only where the shell radius <= mm (tip region; 0 = all)\n"
              << "  --li-mask-r <mm>      vertices only where the beam lands at r <= mm (Li masked to the tip)\n"
              << "  --win-plane <R_mm:tilt_deg> (10:45)  --win-ring <Mat:t_mm:w_mm> (Ti:0.5:5)\n"
              << "  --win-glue <mm> (0.1)  --win-endpiece <Mat:t_mm:len_mm[:r_mm]|none> (Al:0.5:55)\n"
              << "  --win-plate <Mat:t_mm:r_out_mm>  flange plate in the window plane (wide adapter)\n"
              << "  --line <Mat:rin:rout:y0:y1[,...]>  coaxial beam-line tubes (mm)\n"
              << "  --layers <N:t_um>    stack of N active layers behind the flat target's backing (TAU3; 0 = none)\n"
              << "  --layer-mat PVT|PS  --layer-r <mm> (18)  --layer-wrap <Mat:um|none> (Mylar:6)  --layer-wrap-r <mm> (19.9)\n"
              << "  --layer-gap <um> (25, each side of a foil)  --layer-frame <Mat:w_mm>  --layer-endcap <Mat:t_mm:y_mm>\n"
              << "  --conv-bias <group:F,...>  bias the gamma conversion by F in backing|layers|wrap|endcap|frame|holder|wall|film|dome|rim|line\n"
              << "  --telescopes atomki2016  the five ATOMKI 2016 telescopes in place of the arms (--atomki-dist <mm> 75)\n"
              << "  --layer-truth    write the LayerTree (root leptons and weights) without layers\n"
              << "  --birks <mm/MeV> Birks constant of the PVT for the HitTree branch evis (0.126)\n"
              << "  --gamma-lines <E:w,E:w,...>\n"
              << "                   one isotropic γ per event from the pair vertices, line ∝ w\n"
              << "                   (event_type 3, inv_mass = Eγ).  An entry E1+E2+...:w is a\n"
              << "                   cascade: all its γs, isotropic, from one vertex\n"
              << "  --gamma-kill-escape <R_mm[:rtube_mm:ymin_mm]>  with --gamma-lines: kill the primary γ when it\n"
              << "                   leaves the target region (r < R, or the beam-line cylinder) uninteracted\n"
              << "                   (external-conversion runs; default tube 70 mm, ymin -700 mm)\n"
              << "  --big-plastic <u_cm> <v_cm> <t_cm>  one plastic slab per arm (trigger study)\n"
              << "  --no-ls          omit the LS vessels\n"
              << "  --cal-cell <u_cm> <v_cm> <depth_cm>  one LAB cell per arm in an acrylic box (inner size), in place of the plastics\n"
              << "  --cal-walls <win_mm> <back_mm> <side_mm>  acrylic walls of the cell (default 4 8 10)\n"
              << "  --cal-ribs <n> <mm>  acrylic ribs along v inside the cell (default 5 4)\n"
              << "  --cal-split <cm>     score the front <cm> of the cell / big plastic as BackScintL, the rest as BackScintR\n"
              << "  --plastic-gap <cm>   SiPM container back -> plastics / cell front, all arms\n"
              << "  --arm-phi p0,p1,p2,p3  rotate each arm about the beam axis [deg]\n"
              << "  --arms 2,3       build only these arms\n"
              << "  --sipm-readout <N> <shift>  instrumented SiPM bars (default 16 1; all: 20 0)\n"
              << "  -h               Print this help\n";
}

int main(int argc, char** argv) {
    SimConfig config;
    config.seed = static_cast<long>(std::time(nullptr));
    std::string macroFile;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if      (a == "-h")              { PrintUsage(); return 0; }
        else if (a == "-n" && i+1<argc)  config.nEvents   = std::stoi(argv[++i]);
        else if (a == "-o" && i+1<argc)  config.outFile   = argv[++i];
        else if (a == "-s" && i+1<argc)  config.seed      = std::stol(argv[++i]);
        else if (a == "-t" && i+1<argc)  config.nThreads  = std::stoi(argv[++i]);
        else if (a == "-g" && i+1<argc)  config.gas       = argv[++i];
        else if (a == "-v")              config.verbose   = true;
        else if (a == "--mass"   && i+1<argc) config.x17Mass_MeV           = std::stod(argv[++i]);
        else if (a == "--x17-tau" && i+1<argc) config.x17Tau_ps            = std::stod(argv[++i]);
        else if (a == "--mechanics" && i+1<argc) config.mechanicsFile       = argv[++i];
        else if (a == "--energy" && i+1<argc) config.transition_energy_MeV  = std::stod(argv[++i]);
        else if (a == "--ipc"    && i+1<argc) config.ipc_fraction            = std::stod(argv[++i]);
        else if (a == "--pair-vertex-lib" && i+1<argc) config.pairVertexLibFile = argv[++i];
        else if (a == "--pair-vertex-vol" && i+1<argc) config.pairVertexVol = argv[++i];
        else if (a == "--ipc-min-open" && i+1<argc) {
            config.ipcMinOpenDeg = std::stod(argv[++i]);
        }
        else if (a == "--ipc-multipole" && i+1<argc) {
            config.ipcMultipole = argv[++i];
            if (config.ipcMultipole != "ansatz" && config.ipcMultipole != "M1" &&
                config.ipcMultipole != "E0" && config.ipcMultipole != "E1") {
                std::cerr << "--ipc-multipole must be ansatz, M1, E0 or E1\n"; return 1;
            }
        }
        else if (a == "--dist"   && i+1<argc) {   // uniform override of both MM front-face distances
            config.mm_distance_x_cm = config.mm_distance_z_cm = std::stod(argv[++i]);
        }
        else if (a == "--single" && i+4<argc) {
            config.singleParticle           = true;
            config.singleParticleName       = argv[++i];
            config.singleParticleEnergy_MeV = std::stod(argv[++i]);
            config.singleParticleTheta_deg  = std::stod(argv[++i]);
            config.singleParticlePhi_deg    = std::stod(argv[++i]);
        }
        else if (a == "--neutron" && i+2<argc) {
            config.neutronMode        = true;
            config.neutronFluxFile    = argv[++i];
            config.neutronProfileFile = argv[++i];
        }
        else if (a == "--bias-ncapture" && i+1<argc) config.biasNCaptureFactor = std::stod(argv[++i]);
        else if (a == "--bias-wall" && i+1<argc) config.biasWallFactor = std::stod(argv[++i]);
        else if (a == "--bias-capsule" && i+1<argc) config.biasCapsuleFactor = std::stod(argv[++i]);
        else if (a == "--bias-slab" && i+1<argc) config.biasSlabFactor = std::stod(argv[++i]);
        else if (a == "--slab-radius" && i+1<argc) config.slabRadius_mm = std::stod(argv[++i]);
        else if (a == "--bias-air"  && i+1<argc) config.biasAirFactor  = std::stod(argv[++i]);
        else if (a == "--bias-thick" && i+1<argc) config.biasThickFactor = std::stod(argv[++i]);
        else if (a == "--no-al")                     config.disableAlCapsule  = true;
        else if (a == "--gamma-cut-um" && i+1<argc)  config.gammaCut_um       = std::stod(argv[++i]);
        else if (a == "--emin" && i+1<argc) config.neutronEmin_eV = std::stod(argv[++i]);
        else if (a == "--beam-offset" && i+2<argc) {
            config.neutronBeamX_mm = std::stod(argv[++i]);
            config.neutronBeamZ_mm = std::stod(argv[++i]);
        }
        else if (a == "--gun-y-cm" && i+1<argc) config.neutronGunY_cm = std::stod(argv[++i]);
        else if (a == "--emax" && i+1<argc) config.neutronEmax_eV = std::stod(argv[++i]);
        else if (a == "--gamma-source" && i+1<argc) {
            config.gammaSourceMode = true;
            config.captureLibFile  = argv[++i];
        }
        else if (a == "--trajdump") {
            config.trajDump = true;
            if (i+1 < argc && argv[i+1][0] != '-')
                config.trajDumpMaxEvents = std::stoi(argv[++i]);
        }
        else if (a == "--beam" && i+2<argc) {
            std::string kind = argv[++i];
            if (kind != "ill") { std::cerr << "Unknown beam: " << kind << "\n"; return 1; }
            config.neutronMode     = true;
            config.illBeam         = true;
            config.illSpectrumFile = argv[++i];
        }
        else if (a == "--beam-radius" && i+1<argc) config.illBeamRadius_mm = std::stod(argv[++i]);
        else if (a == "--gun-dist"    && i+1<argc) config.illGunDist_mm    = std::stod(argv[++i]);
        else if (a == "--exit-dist"   && i+1<argc) config.illExitDist_mm   = std::stod(argv[++i]);
        else if (a == "--vertical-axis" && i+1<argc) {
            std::string ax = argv[++i];
            if (ax != "x" && ax != "z") { std::cerr << "--vertical-axis must be x or z\n"; return 1; }
            config.illVerticalAxis = ax[0];
        }
        else if (a == "--lambda" && i+1<argc) config.illLambdaFixed_A   = std::stod(argv[++i]);
        else if (a == "--kappa"  && i+1<argc) config.illKappa_rad_per_A = std::stod(argv[++i]);
        else if (a == "--slab"   && i+1<argc) config.slab               = argv[++i];
        else if (a == "--big-plastic" && i+3<argc) {   // u v thick [cm], one slab per arm
            config.bigPlastic_u_cm     = std::stod(argv[++i]);
            config.bigPlastic_v_cm     = std::stod(argv[++i]);
            config.bigPlastic_thick_cm = std::stod(argv[++i]);
        }
        else if (a == "--no-ls") config.noLS = true;
        else if (a == "--cal-cell" && i+3<argc) {      // inner u v depth [cm]: one LAB cell per arm in an acrylic box
            config.calCell_u_cm     = std::stod(argv[++i]);
            config.calCell_v_cm     = std::stod(argv[++i]);
            config.calCell_depth_cm = std::stod(argv[++i]);
        }
        else if (a == "--cal-walls" && i+3<argc) {     // front window, back plate, side walls [mm]
            config.calCell_win_mm  = std::stod(argv[++i]);
            config.calCell_back_mm = std::stod(argv[++i]);
            config.calCell_wall_mm = std::stod(argv[++i]);
        }
        else if (a == "--cal-ribs" && i+2<argc) {      // number of ribs along v, rib thickness [mm]
            config.calCell_ribs   = std::stoi(argv[++i]);
            config.calCell_rib_mm = std::stod(argv[++i]);
        }
        else if (a == "--cal-split" && i+1<argc) config.calSplit_cm = std::stod(argv[++i]);
        else if (a == "--plastic-gap" && i+1<argc) {   // SiPM container back -> plastics / cell front [cm], all arms
            double v = std::stod(argv[++i]);
            for (int k = 0; k < 4; ++k) config.gap_sipm_to_plastic_cm[k] = v;
        }
        else if (a == "--ls-front" && i+1<argc) {   // LS flat slab front, cm behind the SiPM container back, all arms
            double v = std::stod(argv[++i]);
            for (int k = 0; k < 4; ++k) config.ls_front_from_sipm_back_cm[k] = v;
        }
        else if (a == "--ls-slab" && i+4<argc) {    // u v thick [cm] (outer, unbulged), fill [L]
            config.ls_slab_u_cm     = std::stod(argv[++i]);
            config.ls_slab_v_cm     = std::stod(argv[++i]);
            config.ls_slab_thick_cm = std::stod(argv[++i]);
            config.ls_fill_liters   = std::stod(argv[++i]);
        }
        else if (a == "--arm-phi" && i+1<argc) {   // p0,p1,p2,p3 [deg] about the beam axis
            std::string v = argv[++i]; size_t p0 = 0;
            for (int k = 0; k < 4; ++k) { size_t c = v.find(',', p0);
                config.arm_phi_deg[k] = std::stod(v.substr(p0, c - p0));
                if (c == std::string::npos) break; p0 = c + 1; }
        }
        else if (a == "--arms" && i+1<argc) {      // comma list of the arms to build, e.g. 2,3
            std::string v = argv[++i];
            for (int k = 0; k < 4; ++k) config.arm_on[k] = false;
            for (char ch : v) if (ch >= '0' && ch <= '3') config.arm_on[ch - '0'] = true;
        }
        else if (a == "--plastic-shield" && i+1<argc) config.plasticShield = argv[++i];
        else if (a == "--sipm-readout" && i+2<argc) {  // N instrumented bars, window shift [bars]
            config.sipm_n_readout          = std::stoi(argv[++i]);
            config.sipm_readout_shift_bars = std::stoi(argv[++i]);
        }
        else if (a == "--cosmic") config.cosmic = true;
        else if (a == "--cosmic-disk" && i+1<argc) { config.cosmic = true; config.cosmicDisk_mm = std::stod(argv[++i]); }
        else if (a == "--ts")    config.thermalScattering = 1;
        else if (a == "--no-ts") config.thermalScattering = 0;
        else if (a == "--target" && i+1<argc) {
            std::string t = argv[++i];
            if      (t == "cell")    config.cellTarget = true;
            else if (t == "capsule") config.cellTarget = false;
            else if (t == "li")      config.liTarget   = true;
            else { std::cerr << "Unknown target: " << t << "\n"; return 1; }
        }
        else if (a == "--cell-pressure" && i+1<argc) config.cellPressure_bar = std::stod(argv[++i]);
        else if (a == "--cell-length"   && i+1<argc) config.cellLength_mm    = std::stod(argv[++i]);
        else if (a == "--cell-radius"   && i+1<argc) config.cellRadius_mm    = std::stod(argv[++i]);
        else if (a == "--cell-yw"       && i+1<argc) config.cellYw_mm        = std::stod(argv[++i]);
        else if (a == "--skin"          && i+1<argc) config.cellSkin         = argv[++i];
        else if (a == "--rods"          && i+1<argc) config.cellRods         = std::stoi(argv[++i]);
        else if (a == "--window"        && i+1<argc) config.cellWindow       = argv[++i];
        else if (a == "--aperture"      && i+1<argc) config.cellApertureR_mm = std::stod(argv[++i]);
        else if (a == "--end-cap"       && i+1<argc) config.cellEndCap       = argv[++i];
        else if (a == "--scraper"       && i+1<argc) {
            std::string s = argv[++i];
            if (s == "none") config.cellScraperRin_mm = 0.0;
            else {
                auto c = s.find(':');
                config.cellScraperRin_mm = std::stod(s.substr(0, c));
                if (c != std::string::npos) config.cellScraperT_mm = std::stod(s.substr(c + 1));
            }
        }
        else if (a == "--ring"          && i+1<argc) config.cellRingMat      = argv[++i];
        else if (a == "--ring-liner"    && i+1<argc) config.cellRingLiner_mm = std::stod(argv[++i]);
        else if (a == "--flight-tube"   && i+1<argc) {
            std::string s = argv[++i];
            auto c = s.find(':');
            config.flightTubeGas = s.substr(0, c);
            if (c != std::string::npos) config.flightTubeR_mm = std::stod(s.substr(c + 1));
        }
        else if (a == "--tube-wall"     && i+1<argc) config.flightTubeWall = argv[++i];
        else if (a == "--tube-window"   && i+1<argc) config.flightTubeWin  = argv[++i];
        else if (a == "--endcap-ring"   && i+1<argc) {
            std::string s = argv[++i];
            auto c = s.find(':');
            config.cellRingThick_mm = std::stod(s.substr(0, c));
            if (c != std::string::npos) config.cellRingLand_mm = std::stod(s.substr(c + 1));
        }
        else if (a == "--film"        && i+1<argc) config.liFilm    = argv[++i];
        else if (a == "--backing"     && i+1<argc) config.liBacking = argv[++i];
        else if (a == "--holder"      && i+1<argc) config.liHolder  = argv[++i];
        else if (a == "--holder-r"    && i+1<argc) {
            std::string s = argv[++i];
            auto c = s.find(':');
            if (c == std::string::npos) { std::cerr << "--holder-r needs rin:rout\n"; return 1; }
            config.liHolderRin_mm  = std::stod(s.substr(0, c));
            config.liHolderRout_mm = std::stod(s.substr(c + 1));
        }
        else if (a == "--chamber"     && i+1<argc) config.liChamber = argv[++i];
        else if (a == "--chamber-len" && i+1<argc) config.liChamberHalfLen_mm = std::stod(argv[++i]);
        else if (a == "--flange"      && i+1<argc) config.liFlange  = argv[++i];
        else if (a == "--dump"        && i+1<argc) config.liDump    = argv[++i];
        else if (a == "--dump-dist"   && i+1<argc) config.liDumpDist_mm  = std::stod(argv[++i]);
        else if (a == "--spot-sigma"  && i+1<argc) config.liSpotSigma_mm = std::stod(argv[++i]);
        else if (a == "--target-y"    && i+1<argc) config.liTargetY_mm   = std::stod(argv[++i]);
        else if (a == "--gamma-lines" && i+1<argc) config.gammaLines = argv[++i];
        else if (a == "--gamma-kill-escape" && i+1<argc) {
            std::stringstream ks(argv[++i]); std::string f; std::vector<double> v;
            while (std::getline(ks, f, ':')) v.push_back(std::stod(f));
            if (v.size() >= 1) config.gammaKillR_mm = v[0];
            if (v.size() >= 2) config.gammaKillTubeR_mm = v[1];
            if (v.size() >= 3) config.gammaKillYmin_mm = v[2];
        }
        else if (a == "--layers"      && i+1<argc) {   // N:t_um, or t1,t2,... (um, front to back)
            std::string v = argv[++i];
            if (v.find(',') != std::string::npos) {
                std::stringstream ls(v); std::string f;
                config.layerTs_um.clear();
                while (std::getline(ls, f, ',')) config.layerTs_um.push_back(std::stod(f));
                config.layerN = (int)config.layerTs_um.size();
                config.layerT_um = config.layerTs_um.front();
            } else {
                const auto c = v.find(':');
                config.layerN = std::stoi(v.substr(0, c));
                if (c != std::string::npos) config.layerT_um = std::stod(v.substr(c + 1));
            }
        }
        else if (a == "--layer-mat"   && i+1<argc) config.layerMat      = argv[++i];
        else if (a == "--layer-r"     && i+1<argc) config.layerR_mm     = std::stod(argv[++i]);
        else if (a == "--layer-wrap"  && i+1<argc) config.layerWrap     = argv[++i];
        else if (a == "--layer-wrap-r" && i+1<argc) config.layerWrapR_mm = std::stod(argv[++i]);
        else if (a == "--layer-gap"   && i+1<argc) config.layerGap_um   = std::stod(argv[++i]);
        else if (a == "--layer-frame" && i+1<argc) config.layerFrame    = argv[++i];
        else if (a == "--layer-endcap" && i+1<argc) config.layerEndCap  = argv[++i];
        else if (a == "--conv-bias"   && i+1<argc) config.convBias      = argv[++i];
        else if (a == "--telescopes"  && i+1<argc) config.telescopes    = argv[++i];
        else if (a == "--atomki-dist" && i+1<argc) config.atomkiDist_mm = std::stod(argv[++i]);
        else if (a == "--birks"       && i+1<argc) config.birks_mm_MeV  = std::stod(argv[++i]);
        else if (a == "--layer-truth") config.layerTruth = true;
        else if (a == "--shape"       && i+1<argc) config.liShape    = argv[++i];
        else if (a == "--dome"        && i+1<argc) config.liDome     = argv[++i];
        else if (a == "--ogive"       && i+1<argc) config.liOgive    = argv[++i];
        else if (a == "--ogive-liner-r" && i+1<argc) config.liOgiveLinerR_mm = std::stod(argv[++i]);
        else if (a == "--li-mask-r"   && i+1<argc) config.liMaskR_mm = std::stod(argv[++i]);
        else if (a == "--win-plate"   && i+1<argc) config.liWinPlate = argv[++i];
        else if (a == "--dome-rim"    && i+1<argc) config.liDomeRim  = argv[++i];
        else if (a == "--win-plane"   && i+1<argc) config.liWindow   = argv[++i];
        else if (a == "--win-ring"    && i+1<argc) config.liWinRing  = argv[++i];
        else if (a == "--win-glue"    && i+1<argc) config.liWinGlue_mm = std::stod(argv[++i]);
        else if (a == "--win-endpiece" && i+1<argc) config.liWinEndPiece = argv[++i];
        else if (a == "--line"        && i+1<argc) config.liLine     = argv[++i];
        else if (a[0] != '-') macroFile = a;
        else { std::cerr << "Unknown option: " << a << "\n"; PrintUsage(); return 1; }
    }

    if (config.thermalScattering < 0)
        config.thermalScattering = (config.illBeam || config.cellTarget || !config.slab.empty()) ? 1 : 0;

    CLHEP::HepRandom::setTheEngine(new CLHEP::RanecuEngine);
    CLHEP::HepRandom::setTheSeed(config.seed);

    std::cout << "=== MX17 Full Simulation ===\n"
              << "  Geant4   : " << G4Version << "\n"
              << "  Gas      : " << config.gas << "\n"
              << "  Events   : " << config.nEvents << "\n"
              << "  Output   : " << config.outFile << "\n"
              << "  Seed     : " << config.seed << "\n"
              << "  Threads  : " << config.nThreads << "\n"
              << "  Al vessel: " << (config.disableAlCapsule ? "DISABLED (vacuum)" : "enabled") << "\n"
              << "  Gamma cut: " << config.gammaCut_um << " um\n"
              << "  Therm.sc.: " << (config.thermalScattering ? "on" : "off") << "\n";
    if (config.cellTarget)
        std::cout << "  Target   : 3He cell " << config.cellPressure_bar << " bar, L="
                  << config.cellLength_mm << " mm, R=" << config.cellRadius_mm
                  << " mm, y_w=" << config.cellYw_mm << " mm, skin " << config.cellSkin
                  << ", rods " << config.cellRods << ", window " << config.cellWindow
                  << ", end cap " << config.cellEndCap << ", ring " << config.cellRingMat
                  << (config.cellRingLiner_mm > 0 ? " + 6LiF liner " + std::to_string(config.cellRingLiner_mm) + " mm" : "")
                  << (config.flightTubeGas.empty() ? std::string() : ", flight tube " + config.flightTubeGas
                      + " r=" + std::to_string(config.flightTubeR_mm) + " wall " + config.flightTubeWall
                      + " window " + config.flightTubeWin)
                  << "\n";
    if (config.liTarget)
        std::cout << "  Target   : LNL Li film " << config.liFilm << " ug/cm2 on " << config.liBacking
                  << ", holder " << config.liHolder << ", chamber " << config.liChamber
                  << " |y|<=" << config.liChamberHalfLen_mm << " mm, dump " << config.liDump
                  << ", spot sigma " << config.liSpotSigma_mm << " mm"
                  << (config.liTargetY_mm != 0 ? ", target at y=" + std::to_string(config.liTargetY_mm) + " mm" : "")
                  << "\n";
    if (config.liTarget && config.layerN > 0)
        std::cout << "  Layers   : " << config.layerN << " x " << config.layerT_um << " um"
                  << (config.layerTs_um.empty() ? std::string() : " (graded, see TAU3 layers)") << " " << config.layerMat
                  << ", r=" << config.layerR_mm << " mm, wrap " << config.layerWrap << " (r=" << config.layerWrapR_mm
                  << " mm), gaps " << config.layerGap_um << " um"
                  << (config.layerFrame.empty() ? std::string() : ", frame " + config.layerFrame) << "\n";
    if (config.liTarget && !config.layerEndCap.empty())
        std::cout << "  End cap  : " << config.layerEndCap << " (air behind)\n";
    if (!config.convBias.empty())
        std::cout << "  Conv bias: " << config.convBias << "\n";
    if ((config.layerN > 0 || !config.layerEndCap.empty()) && (!config.liTarget || config.liShape != "flat")) {
        std::cerr << "--layers / --layer-endcap need --target li with the flat shape\n";
        return 1;
    }
    if (config.liTarget && (config.cellTarget || config.neutronMode)) {
        std::cerr << "--target li is for pairs, --gamma-lines, --single or --cosmic, not neutron beams\n";
        return 1;
    }
    if (config.cosmic) {
        const double A_cm2 = config.cosmicPlane_mm * config.cosmicPlane_mm / 100.0;
        std::cout << "  Mode     : cosmic muons, plane " << config.cosmicPlane_mm << " mm at "
                  << config.cosmicHeight_mm << " mm along +" << config.illVerticalAxis
                  << "; live time = N x " << 60.0 / A_cm2 << " s\n";
    }
    else if (config.illBeam)
        std::cout << "  Mode     : ILL PF1B beam  spectrum=" << config.illSpectrumFile
                  << "  aperture r=" << config.illBeamRadius_mm << " mm at "
                  << config.illGunDist_mm << " mm upstream of the window, exit "
                  << config.illExitDist_mm << " mm upstream; vertical="
                  << config.illVerticalAxis << "\n";
    else if (config.neutronMode)
        std::cout << "  Mode     : neutron beam  E=[" << config.neutronEmin_eV
                  << ", " << config.neutronEmax_eV << "] eV\n"
                  << "  Flux     : " << config.neutronFluxFile << "\n"
                  << "  Profile  : " << config.neutronProfileFile << "\n";
    else if (!config.gammaLines.empty())
        std::cout << "  Mode     : gamma lines " << config.gammaLines
                  << (config.gammaKillR_mm > 0 ? "  (kill escaping uninteracted gamma: R " +
                      std::to_string(config.gammaKillR_mm) + " mm, tube " + std::to_string(config.gammaKillTubeR_mm) +
                      " mm, ymin " + std::to_string(config.gammaKillYmin_mm) + " mm)" : std::string()) << "\n";
    else if (config.gammaSourceMode)
        std::cout << "  Mode     : gamma-source (biased wall background)\n"
                  << "  Library  : " << config.captureLibFile << "\n";
    else if (config.singleParticle)
        std::cout << "  Mode     : single-particle " << config.singleParticleName
                  << " " << config.singleParticleEnergy_MeV << " MeV\n";
    else {
        std::cout << "  Mode     : X17+IPC pairs  m_X17=" << config.x17Mass_MeV
                  << " MeV  E_transition=" << config.transition_energy_MeV
                  << " MeV  ipc_fraction=" << config.ipc_fraction
                  << "  ipc=" << config.ipcMultipole
                  << "  x17_tau=" << config.x17Tau_ps << " ps\n";
        if (!config.mechanicsFile.empty())
            G4cout << "  mechanics=" << config.mechanicsFile << "\n";
        if (!config.pairVertexLibFile.empty())
            std::cout << "  Vertices : " << config.pairVertexLibFile << "\n";
    }
    std::cout << "============================\n";

#ifdef G4MULTITHREADED
    auto* runManager = new G4MTRunManager;
    runManager->SetNumberOfThreads(config.nThreads);
#else
    auto* runManager = new G4RunManager;
#endif

    auto* detCon = new DetectorConstruction(config);
    runManager->SetUserInitialization(detCon);
    runManager->SetUserInitialization(new PhysicsList(
        std::max({config.biasNCaptureFactor, config.biasWallFactor, config.biasAirFactor,
                  config.biasThickFactor, config.biasCapsuleFactor, config.biasSlabFactor}),
        config.gammaCut_um,
                                                      config.thermalScattering == 1,
                                                      !config.convBias.empty()));
    runManager->SetUserInitialization(new ActionInitialization(config, detCon));
    runManager->Initialize();

    G4UImanager* UI = G4UImanager::GetUIpointer();
    if (macroFile.empty())
        UI->ApplyCommand("/run/beamOn " + std::to_string(config.nEvents));
    else
        UI->ApplyCommand("/control/execute " + macroFile);

    delete runManager;
    if (config.cosmic)
        std::cout << "Cosmic live time: " << config.nEvents * 60.0 /
                         (config.cosmicPlane_mm * config.cosmicPlane_mm / 100.0)
                  << " s\n";
    std::cout << "Done. Output: " << config.outFile << "\n";
    return 0;
}
