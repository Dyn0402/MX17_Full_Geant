// X17PrimaryGenerator.cc
//
// Reaction: 3He + n  →  4He*  (at rest in the lab, slow neutron capture)
// De-excitation of 4He* at transition_energy_MeV (~20.58 MeV), two modes:
//
//   X17 mode  (event_type = 0):
//     4He* → 4He_gs + X17  (m_X17 = 16.8 MeV, emitted isotropically)
//     X17 → e+ e-  (isotropic decay in X17 rest frame, boosted to lab)
//
//   IPC mode  (event_type = 1):
//     4He* → 4He_gs + γ*  (virtual photon, emitted isotropically)
//     Invariant mass Mee sampled from dN/dMee ∝ 1/Mee  (log-uniform, 2me → E_transition)
//     γ* → e+ e-  (isotropic in γ* rest frame, boosted to lab)
//     Same code structure as X17 — only the "parent mass" differs.
//
//   Single mode  (event_type = -1):
//     One particle at fixed energy/direction (efficiency cross-checks).
//
// The boost direction is always randomly isotropic.  The boost magnitude is:
//   β = sqrt(E_parent² - m_parent²) / E_parent
// where E_parent ≈ transition_energy (nuclear recoil is negligible for 4He).

#include "X17PrimaryGenerator.hh"
#include "G4IonTable.hh"
#include "EventData.hh"

#include "G4Event.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4LorentzVector.hh"
#include "G4ThreeVector.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4Exception.hh"
#include "G4Material.hh"
#include "Randomize.hh"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <mutex>
#include <sstream>
#include <vector>

#ifdef USE_ROOT
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TTree.h"
#include "TString.h"
#endif

X17PrimaryGenerator::X17PrimaryGenerator(const SimConfig& cfg)
    : G4VUserPrimaryGeneratorAction(),
      fConfig(cfg), fGun(std::make_unique<G4ParticleGun>(1))
{
    G4ParticleTable* pt = G4ParticleTable::GetParticleTable();
    fElectron = pt->FindParticle("e-");
    fPositron = pt->FindParticle("e+");
    fNeutron  = pt->FindParticle("neutron");
    fGamma    = pt->FindParticle("gamma");
    fMuPlus   = pt->FindParticle("mu+");
    fMuMinus  = pt->FindParticle("mu-");
}

// ─────────────────────────────────────────────────────────────────────────────
void X17PrimaryGenerator::GeneratePrimaries(G4Event* event) {
    // EventTypeInfo is carried on the G4Event so EndOfEventAction can read it
    // without depending on a cross-action pointer (fragile in Geant4 MT).
    auto* info = new EventTypeInfo();

    if (fConfig.cosmic) {
        info->event_type   = 4;
        info->inv_mass_MeV = GenerateCosmic(event);    // p [GeV/c] in the inv_mass slot
    } else if (fConfig.illBeam) {
        info->event_type   = 2;
        info->neutron_E_eV = GenerateIllNeutron(event, info->n_thrown);
    } else if (fConfig.neutronMode) {
        info->event_type   = 2;
        info->neutron_E_eV = GenerateNeutron(event);
    } else if (fConfig.crossEmin_MeV >= 0.) {
        info->event_type   = 6;
        info->inv_mass_MeV = GenerateCrossing(event, info->weight);
    } else if (fConfig.ionA > 0) {
        info->event_type = 5;
        GenerateIon(event);
    } else if (!fConfig.gammaLines.empty()) {
        info->event_type   = 3;
        info->inv_mass_MeV = GenerateGammaLines(event);
    } else if (fConfig.gammaSourceMode) {
        info->event_type   = 3;
        info->inv_mass_MeV = GenerateGammaSource(event);
    } else if (fConfig.singleParticle) {
        info->event_type = -1;
        GenerateSingle(event);
    } else if (G4UniformRand() < fConfig.ipc_fraction) {
        info->event_type   = 1;
        info->inv_mass_MeV = GenerateIPC(event);
    } else {
        info->event_type   = 0;
        info->inv_mass_MeV = fConfig.x17Mass_MeV;
        GeneratePair(event, info);
    }

    event->SetUserInformation(info);
}

// ─────────────────────────────────────────────────────────────────────────────
// Pair-vertex library (thermal self-shielding): He3Gas capture positions from
// a neutron run (make_capture_library.py --gas-lib).  When configured, pair
// vertices are drawn from these rows instead of uniformly in the gas.
namespace {
std::vector<std::array<double, 3>> gPairVtxLib;   // [mm]
std::once_flag gPairVtxOnce;

void LoadPairVertexLib(const SimConfig& cfg) {
    std::ifstream in(cfg.pairVertexLibFile);
    if (!in) {
        G4Exception("X17PrimaryGenerator", "PairVertexLib", FatalException,
                    ("Cannot open pair-vertex library: " + cfg.pairVertexLibFile).c_str());
        return;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#' || line.rfind("volume", 0) == 0)
            continue;
        std::istringstream ss(line);
        std::string vol, sx, sy, sz;
        if (!std::getline(ss, vol, ',') || !std::getline(ss, sx, ',') ||
            !std::getline(ss, sy, ',')  || !std::getline(ss, sz, ','))
            continue;
        if (vol.find(cfg.pairVertexVol) == std::string::npos) continue;
        gPairVtxLib.push_back({std::stod(sx), std::stod(sy), std::stod(sz)});
    }
    if (gPairVtxLib.empty())
        G4Exception("X17PrimaryGenerator", "PairVertexLib", FatalException,
                    ("Pair-vertex library has no " + cfg.pairVertexVol + " vertices").c_str());
    G4cout << "X17PrimaryGenerator: pair-vertex library — "
           << gPairVtxLib.size() << " " << cfg.pairVertexVol << " vertices" << G4endl;
}
}   // namespace

// Helper: sample a pair vertex.  Library mode (thermal absorption profile)
// when configured; otherwise uniform inside the He-3 gas capsule.
// Capsule = cylinder (r, ±Hl) + two hemispherical end caps of radius r.
// Uses rejection sampling from a bounding cylinder; acceptance ~89%.
static G4ThreeVector SampleHe3Vertex(const SimConfig& cfg) {
    if (!cfg.pairVertexLibFile.empty()) {
        std::call_once(gPairVtxOnce, LoadPairVertexLib, std::cref(cfg));
        const auto& p = gPairVtxLib[static_cast<size_t>(
            G4UniformRand() * gPairVtxLib.size()) % gPairVtxLib.size()];
        return G4ThreeVector(p[0] * mm, p[1] * mm, p[2] * mm);
    }
    if (cfg.liTarget) {     // LNL: Gaussian beam spot, uniform through the film depth
        // film thickness from the areal density and the material DetectorConstruction built
        static const double tFilm_mm = [&cfg] {
            const auto c = cfg.liFilm.find(':');
            const std::string m = cfg.liFilm.substr(0, c);
            const std::string nist = m == "Li2O" ? "G4_LITHIUM_OXIDE" : m == "LiF" ? "G4_LITHIUM_FLUORIDE"
                                   : m == "Li" ? "G4_Li" : "";
            const G4Material* mat = nist.empty() ? nullptr : G4Material::GetMaterial(nist, false);
            if (!mat)
                G4Exception("X17PrimaryGenerator", "LiFilm", FatalException,
                            ("Unknown Li film material: " + m).c_str());
            return std::stod(cfg.liFilm.substr(c + 1)) * 1e-6 * g/cm2 / mat->GetDensity() / mm;
        }();
        const double rMax = 0.95 * cfg.liHolderRout_mm;   // the film disk radius (DetectorConstruction)
        double x, z;
        do {
            x = G4RandGauss::shoot(0.0, cfg.liSpotSigma_mm);
            z = G4RandGauss::shoot(0.0, cfg.liSpotSigma_mm);
        } while (x * x + z * z > rMax * rMax);
        return G4ThreeVector(x * mm, -tFilm_mm * G4UniformRand() * mm, z * mm);
    }
    if (cfg.cellTarget) {   // uniform in the cell's gas column
        G4double r   = cfg.cellRadius_mm * mm * std::sqrt(G4UniformRand());
        G4double phi = CLHEP::twopi * G4UniformRand();
        G4double y   = (cfg.cellYw_mm + cfg.cellLength_mm * G4UniformRand()) * mm;
        return G4ThreeVector(r * std::cos(phi), y, r * std::sin(phi));
    }
    const G4double R  = cfg.he3_radius_cm      * cm;
    const G4double Hl = cfg.he3_half_length_cm * cm;
    while (true) {
        G4double r    = R * std::sqrt(G4UniformRand());
        G4double phiV = CLHEP::twopi * G4UniformRand();
        G4double y    = (Hl + R) * (2.0 * G4UniformRand() - 1.0);
        G4double absY = std::abs(y);
        G4double dCap = absY - Hl;
        if (absY <= Hl || r*r + dCap*dCap <= R*R) {
            G4ThreeVector v(r * std::cos(phiV), y, r * std::sin(phiV));
            if (cfg.CapsuleMoved()) {       // the gas of a moved capsule
                const double* q = cfg.capsulePose;
                const G4ThreeVector up(0., 1., 0.), axis = G4ThreeVector(q[3], 1., q[4]).unit();
                if (axis.angle(up) > 0.) v.rotate(axis.angle(up), up.cross(axis));
                v += G4ThreeVector(q[0], q[1], q[2]) * mm;
            }
            return v;
        }
    }
}

// Helper: sample an isotropic unit direction.
static G4ThreeVector IsotropicDirection() {
    G4double cosT = 2.0 * G4UniformRand() - 1.0;
    G4double sinT = std::sqrt(1.0 - cosT * cosT);
    G4double phi  = CLHEP::twopi * G4UniformRand();
    return G4ThreeVector(sinT * std::cos(phi), cosT, sinT * std::sin(phi));
}

// ─────────────────────────────────────────────────────────────────────────────
// Core kinematics shared by both X17 and IPC.
// Fires e- (vertex 0) and e+ (vertex 1) from the given vertex, or, with
// cTau > 0, from the point where the parent decays in flight: the parent
// travels ell = betagamma * cTau * (-ln u) along its direction (ell returned
// through ellOut).  The extra random number is drawn after the kinematics, so
// the same seed gives the same kinematics for every cTau.
// Truth is NOT stored in EventData here — EndOfEventAction reads it back from
// the G4Event's primary vertices, which is MT-safe.
static void GeneratePairFromParent(G4double m_parent, G4double E_parent,
                                   const G4ThreeVector& vertex,
                                   G4ParticleDefinition* electron,
                                   G4ParticleDefinition* positron,
                                   G4ParticleGun* gun,
                                   G4Event* event,
                                   G4double cTau = 0.0,
                                   G4double* ellOut = nullptr)
{
    const G4double me = electron->GetPDGMass();

    // ── Boost vector: parent emitted isotropically from 4He* at rest ─────
    G4double p_parent = std::sqrt(E_parent * E_parent - m_parent * m_parent);
    G4ThreeVector boostVec = (p_parent / E_parent) * IsotropicDirection();

    // ── Decay in parent rest frame: e+e- back-to-back isotropically ──────
    G4double E_e = m_parent / 2.0;
    G4double p_e = (E_e > me) ? std::sqrt(E_e * E_e - me * me) : 0.0;
    G4ThreeVector decDir = IsotropicDirection();

    // ── Decay in flight (--x17-tau): exponential laboratory decay length ─
    G4ThreeVector decayVtx = vertex;
    if (cTau > 0.0 && p_parent > 0.0) {
        G4double u;
        do { u = G4UniformRand(); } while (u <= 0.0);
        const G4double ell = -(p_parent / m_parent) * cTau * std::log(u);
        decayVtx = vertex + ell * boostVec.unit();
        if (ellOut) *ellOut = ell;
    }

    G4LorentzVector p4em(-p_e * decDir, E_e);
    G4LorentzVector p4ep( p_e * decDir, E_e);

    // ── Boost to lab ──────────────────────────────────────────────────────
    p4em.boost(boostVec);
    p4ep.boost(boostVec);

    G4ThreeVector momDir_em = p4em.vect().unit();
    G4ThreeVector momDir_ep = p4ep.vect().unit();
    G4double ke_em = std::max(0.0, p4em.e() - me);
    G4double ke_ep = std::max(0.0, p4ep.e() - me);

    // ── Fire e- (vertex 0) then e+ (vertex 1) ────────────────────────────
    gun->SetParticlePosition(decayVtx);

    gun->SetParticleDefinition(electron);
    gun->SetParticleEnergy(ke_em);
    gun->SetParticleMomentumDirection(momDir_em);
    gun->GeneratePrimaryVertex(event);

    gun->SetParticleDefinition(positron);
    gun->SetParticleEnergy(ke_ep);
    gun->SetParticleMomentumDirection(momDir_ep);
    gun->GeneratePrimaryVertex(event);
}

// ─────────────────────────────────────────────────────────────────────────────
void X17PrimaryGenerator::GeneratePair(G4Event* event, EventTypeInfo* info) {
    G4double m_x17    = fConfig.x17Mass_MeV          * MeV;
    G4double E_parent = fConfig.transition_energy_MeV * MeV;
    G4ThreeVector vertex = SampleHe3Vertex(fConfig);
    const G4double cTau = fConfig.x17Tau_ps * picosecond * c_light;   // proper decay length
    G4double ell = 0.0;
    GeneratePairFromParent(m_x17, E_parent, vertex,
                           fElectron, fPositron, fGun.get(), event, cTau, &ell);
    info->prod_x = vertex.x() / mm;
    info->prod_y = vertex.y() / mm;
    info->prod_z = vertex.z() / mm;
    info->x17_ell_mm = ell / mm;
}

// ─────────────────────────────────────────────────────────────────────────────
// Born multipole IPC (--ipc-multipole M1|E0|E1).  ipc_born.py's master formula
// in (ln M, c = cos θ*):
//   f(lnM, c) = [N_T S_T(c) + N_L S_L(c)] / M⁴ · k · β* · 2M²
//   S_T = 2M²[(1 + c²) + (1 − β*²)(1 − c²)],  S_L = 2M²(1 − β*² c²)
//   M1: N_T = k², N_L = 0;  E1: N_T = 2W², N_L = M²;  E0: N_T = 0, N_L = M²k²
// with k = √(W² − M²), β* = √(1 − 4m²/M²).  The ln M marginal is tabulated
// once (analytic c-integral) and inverted; c is then drawn by accept/reject
// against max(g(0), g(1)), g quadratic in c², so efficiency ≥ 50 %.
namespace {
struct BornTable {
    std::vector<double> lnM, cdf;
    bool ok = false;
};
BornTable      gBorn;
std::once_flag gBornOnce;

void BornNT_NL(const std::string& kind, double k, double M, double W,
               double& nT, double& nL) {
    if (kind == "M1")      { nT = k * k;      nL = 0.0; }
    else if (kind == "E1") { nT = 2.0 * W * W; nL = M * M; }
    else                   { nT = 0.0;        nL = M * M * k * k; }   // E0
}

// angular part g(c) = N_T S_T + N_L S_L (without the common factors)
double BornG(double nT, double nL, double M, double b2, double c) {
    const double c2 = c * c;
    const double sT = 2 * M * M * ((1 + c2) + (1 - b2) * (1 - c2));
    const double sL = 2 * M * M * (1 - b2 * c2);
    return nT * sT + nL * sL;
}

void BuildBornTable(const std::string& kind, double W, double me) {
    const int n = 20000;
    const double lo = std::log(2 * me * (1 + 1e-9)), hi = std::log(W * (1 - 1e-12));
    gBorn.lnM.resize(n);
    gBorn.cdf.assign(n, 0.0);
    double prev = 0.0;
    for (int i = 0; i < n; ++i) {
        const double x = lo + (hi - lo) * i / (n - 1);
        const double M = std::exp(x);
        const double k = std::sqrt(std::max(0.0, W * W - M * M));
        const double b2 = std::max(0.0, 1 - 4 * me * me / (M * M));
        double nT, nL; BornNT_NL(kind, k, M, W, nT, nL);
        // ∫_{-1}^{1} dc of S_T and S_L, analytically
        const double iT = 2 * M * M * (8.0 / 3.0 + (1 - b2) * 4.0 / 3.0);
        const double iL = 2 * M * M * (2 - b2 * 2.0 / 3.0);
        const double f = (nT * iT + nL * iL) / std::pow(M, 4) * k * std::sqrt(b2) * 2 * M * M;
        gBorn.lnM[i] = x;
        if (i > 0) gBorn.cdf[i] = gBorn.cdf[i - 1] + 0.5 * (f + prev) * (hi - lo) / (n - 1);
        prev = f;
    }
    for (auto& c : gBorn.cdf) c /= gBorn.cdf.back();
    gBorn.ok = true;
    G4cout << "X17PrimaryGenerator: Born " << kind << " IPC table built (W = "
           << W / MeV << " MeV)" << G4endl;
}
}   // namespace

// Returns the sampled invariant mass [MeV/c²] (stored in EventTypeInfo).
G4double X17PrimaryGenerator::GenerateIPC(G4Event* event) {
    const G4double me     = fElectron->GetPDGMass();
    G4double E_transition = fConfig.transition_energy_MeV * MeV;

    if (fConfig.ipcMultipole != "ansatz") {
        const std::string& kind = fConfig.ipcMultipole;
        const double W = E_transition;
        std::call_once(gBornOnce, BuildBornTable, kind, W, me);
        const double cosMax = std::cos(fConfig.ipcMinOpenDeg * CLHEP::deg);
        G4LorentzVector p4em, p4ep;
        double M = 0;
        for (;;) {   // rejection on the lab opening angle (--ipc-min-open; one pass when 0)
        // ln M from the marginal (linear interpolation of the CDF)
        const double u = G4UniformRand();
        auto it = std::lower_bound(gBorn.cdf.begin(), gBorn.cdf.end(), u);
        size_t i = std::max<size_t>(1, std::min<size_t>(it - gBorn.cdf.begin(), gBorn.cdf.size() - 1));
        const double c0 = gBorn.cdf[i - 1], c1 = gBorn.cdf[i];
        const double t = (c1 > c0) ? (u - c0) / (c1 - c0) : 0.5;
        M = std::exp(gBorn.lnM[i - 1] + t * (gBorn.lnM[i] - gBorn.lnM[i - 1]));
        // cos θ* about the γ* direction
        const double k  = std::sqrt(std::max(0.0, W * W - M * M));
        const double b2 = std::max(0.0, 1 - 4 * me * me / (M * M));
        double nT, nL; BornNT_NL(kind, k, M, W, nT, nL);
        const double gmax = std::max(BornG(nT, nL, M, b2, 0.0), BornG(nT, nL, M, b2, 1.0));
        double cs;
        do { cs = 2 * G4UniformRand() - 1; } while (G4UniformRand() * gmax > BornG(nT, nL, M, b2, cs));

        // γ* direction isotropic; leptons back-to-back at θ* about it
        const G4ThreeVector kdir = IsotropicDirection();
        const G4ThreeVector e1 = kdir.orthogonal().unit(), e2 = kdir.cross(e1);
        const double phi = CLHEP::twopi * G4UniformRand(), sn = std::sqrt(1 - cs * cs);
        const G4ThreeVector decDir = cs * kdir + sn * (std::cos(phi) * e1 + std::sin(phi) * e2);
        const double E_e = M / 2, p_e = std::sqrt(std::max(0.0, E_e * E_e - me * me));
        p4em = G4LorentzVector(-p_e * decDir, E_e);
        p4ep = G4LorentzVector(p_e * decDir, E_e);
        const G4ThreeVector beta = (k / W) * kdir;
        p4em.boost(beta);
        p4ep.boost(beta);
        if (fConfig.ipcMinOpenDeg <= 0 ||
            p4em.vect().unit().dot(p4ep.vect().unit()) <= cosMax) break;
        }

        const G4ThreeVector vertex = SampleHe3Vertex(fConfig);
        fGun->SetParticlePosition(vertex);
        fGun->SetParticleDefinition(fElectron);
        fGun->SetParticleEnergy(std::max(0.0, p4em.e() - me));
        fGun->SetParticleMomentumDirection(p4em.vect().unit());
        fGun->GeneratePrimaryVertex(event);
        fGun->SetParticleDefinition(fPositron);
        fGun->SetParticleEnergy(std::max(0.0, p4ep.e() - me));
        fGun->SetParticleMomentumDirection(p4ep.vect().unit());
        fGun->GeneratePrimaryVertex(event);
        return M / MeV;
    }

    // Inverse CDF of dN/dMee ∝ 1/Mee on [2me, E_transition]
    G4double Mee = 2.0 * me * std::pow(E_transition / (2.0 * me), G4UniformRand());

    G4ThreeVector vertex = SampleHe3Vertex(fConfig);
    GeneratePairFromParent(Mee, E_transition, vertex,
                           fElectron, fPositron, fGun.get(), event);
    return Mee / MeV;
}

// ─────────────────────────────────────────────────────────────────────────────
// Neutron-beam mode (event_type = 2)
//
// Energy: sampled from `flux_n_pulse_NOisolet_100bpd` (neutrons/pulse per bin)
// of fluxEAR2-Ph3_in_different_units.root, restricted to
// [neutronEmin_eV, neutronEmax_eV]; log-uniform spread inside each bin.
//
// Transverse position and direction: the 2D beam profile at the station from
// nTof_x17/ear2_beam/optical_transport.py (n_TOF's phase-4 FLUKA phase space
// through the EAR2 collimation, by the method of the n_TOF optical transport
// code; validated against the PPACMon beam-interception factors at 19.95 m).
// One TH2D "prof_NNN" (x, z in cm about the beam axis) per log-E band, and a
// "bands" tree with the band edges, the cone slope (ray angle = slope × r,
// mrad/cm) and the local angular spread (mrad).  The gun plane must be the
// table's height (neutronGunY_cm below the capsule origin); the cone slope
// carries the divergence on from there.
//
// NOTE (2026-10-14): this used to sample a radius from Lambda2D in
// lamda2DvsEn_EAR2.root.  That histogram is the n_TOF RESOLUTION FUNCTION
// (lambda = moderation length, cm, transport.cc HIST_LAMBDA), not a radial
// profile; it made the beam ~5x too narrow (r50 2.5 mm vs 12.5 mm).  Such a
// file is now refused.
//
// Energy: neutrons per bin from either the Phase-3 file
// (flux_n_pulse_NOisolet_100bpd, n/pulse per bin) or the Phase-4 evaluation
// (h_flux_ear2, E dN/dE per pulse -> × ln(hi/lo)); log-uniform inside the bin.

#ifdef USE_ROOT
namespace {
struct ProfileBand {
    double eLo = 0, eHi = 0;
    double slope = 0;                 // rad per mm of position
    double spread = 0;                // rad (local, per axis)
    std::vector<double> cdf;          // over nx*nz cells, row-major (ix*nz+iz)
};
struct BeamData {
    std::vector<double> eLo, eHi;  // accepted-bin edges [eV]
    std::vector<double> eCdf;      // cumulative flux, normalised to 1
    std::vector<ProfileBand> bands;
    std::vector<double> xEdges, zEdges;   // mm
    bool ok = false;
};
BeamData      gBeam;
std::once_flag gBeamOnce;

void LoadBeamData(const SimConfig& cfg) {
    // ── flux ──────────────────────────────────────────────────────────────
    TFile ff(cfg.neutronFluxFile.c_str(), "READ");
    if (ff.IsZombie()) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    ("Cannot open flux file: " + cfg.neutronFluxFile).c_str());
        return;
    }
    bool lethargic = false;
    auto* hFlux = dynamic_cast<TH1*>(ff.Get("flux_n_pulse_NOisolet_100bpd"));
    if (!hFlux) { hFlux = dynamic_cast<TH1*>(ff.Get("h_flux_ear2")); lethargic = (hFlux != nullptr); }
    if (!hFlux) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    "Neither flux_n_pulse_NOisolet_100bpd nor h_flux_ear2 found");
        return;
    }
    double cum = 0.0;
    for (int i = 1; i <= hFlux->GetNbinsX(); ++i) {
        double lo = hFlux->GetBinLowEdge(i);
        double hi = lo + hFlux->GetBinWidth(i);
        if (hi < cfg.neutronEmin_eV || lo > cfg.neutronEmax_eV) continue;
        double w = hFlux->GetBinContent(i);
        if (lethargic) w *= std::log(hi / lo);
        // a bin cut by the window keeps its share (log-uniform inside)
        const double clo = std::max(lo, cfg.neutronEmin_eV), chi = std::min(hi, cfg.neutronEmax_eV);
        w *= std::log(chi / clo) / std::log(hi / lo);
        if (w <= 0) continue;
        gBeam.eLo.push_back(clo);
        gBeam.eHi.push_back(chi);
        cum += w;
        gBeam.eCdf.push_back(cum);
    }
    ff.Close();
    if (gBeam.eCdf.empty() || cum <= 0) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    "No flux in the requested neutron energy window");
        return;
    }
    for (auto& c : gBeam.eCdf) c /= cum;

    // ── 2D profile table ─────────────────────────────────────────────────
    TFile fp(cfg.neutronProfileFile.c_str(), "READ");
    if (fp.IsZombie()) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    ("Cannot open profile file: " + cfg.neutronProfileFile).c_str());
        return;
    }
    if (fp.Get("Lambda2D")) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    "lamda2DvsEn_EAR2.root is the n_TOF resolution function (lambda), "
                    "not a beam profile. Use ear2_profile_*.root from nTof_x17/ear2_beam.");
        return;
    }
    auto* tb = dynamic_cast<TTree*>(fp.Get("bands"));
    if (!tb) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    "Profile file has no 'bands' tree");
        return;
    }
    Long64_t band = 0; double eLo = 0, eHi = 0, slope = 0, spread = 0;
    tb->SetBranchAddress("band", &band);
    tb->SetBranchAddress("e_lo", &eLo);
    tb->SetBranchAddress("e_hi", &eHi);
    tb->SetBranchAddress("slope_x_per_cm_mrad", &slope);
    tb->SetBranchAddress("local_spread_mrad", &spread);
    for (Long64_t k = 0; k < tb->GetEntries(); ++k) {
        tb->GetEntry(k);
        auto* h = dynamic_cast<TH2*>(fp.Get(Form("prof_%03lld", band)));
        if (!h) continue;
        const int nx = h->GetNbinsX(), nz = h->GetNbinsY();
        if (gBeam.xEdges.empty()) {
            for (int i = 1; i <= nx + 1; ++i) gBeam.xEdges.push_back(10.0 * h->GetXaxis()->GetBinLowEdge(i));
            for (int j = 1; j <= nz + 1; ++j) gBeam.zEdges.push_back(10.0 * h->GetYaxis()->GetBinLowEdge(j));
        }
        ProfileBand B;
        B.eLo = eLo; B.eHi = eHi;
        B.slope = slope * 1e-3 / 10.0;      // mrad/cm -> rad/mm
        B.spread = spread * 1e-3;
        B.cdf.resize(nx * nz);
        double c = 0;
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < nz; ++j) {
                c += std::max(0.0, h->GetBinContent(i + 1, j + 1));
                B.cdf[i * nz + j] = c;
            }
        if (c <= 0) continue;
        for (auto& v : B.cdf) v /= c;
        gBeam.bands.push_back(std::move(B));
    }
    fp.Close();
    if (gBeam.bands.empty()) {
        G4Exception("X17PrimaryGenerator", "BeamData", FatalException,
                    "Profile file has no populated bands");
        return;
    }
    gBeam.ok = true;
    G4cout << "X17PrimaryGenerator: beam data loaded — "
           << gBeam.eCdf.size() << " flux bins in ["
           << cfg.neutronEmin_eV << ", " << cfg.neutronEmax_eV << "] eV"
           << (lethargic ? " (phase-4 lethargy flux)" : "") << ", "
           << gBeam.bands.size() << " 2D profile bands; beam centre ("
           << cfg.neutronBeamX_mm << ", " << cfg.neutronBeamZ_mm << ") mm, "
           << (cfg.beamTurn_deg >= 0. ? "profile turned into the hall by " + std::to_string(cfg.beamTurn_deg) + " deg" : std::string("profile axes NOT turned (--beam-turn 141.84 for EAR2)")) << G4endl;
}
}   // namespace
#endif  // USE_ROOT

// --halo FILE.npy: phase-space table of role beamsim (48-byte records, w = particles per 7e12 p). Records inside
// [--emin, --emax] eV and of --halo-type (n | g | all) are drawn with probability w; the azimuth is random (position
// and direction turn together); the plane is moved to --gun-start-cm. The log prints the sum of w = particles per pulse.
namespace {
#pragma pack(push, 1)
struct HaloRec { float x, y, h, ux, uy, uz, E, t, w; int32_t pdg, cls, idx; };
#pragma pack(pop)
std::vector<HaloRec> gHalo; std::vector<double> gHaloCdf; std::once_flag gHaloOnce;
void LoadHalo(const SimConfig& c) {
    std::ifstream f(c.halo, std::ios::binary); char mg[10] = {0}; f.read(mg, 10);
    if (!f || std::string(mg + 1, 5) != "NUMPY" || mg[6] != 1) G4Exception("LoadHalo", "Halo001", FatalException, ("not a npy v1 file: " + c.halo).c_str());
    const int hl = (unsigned char)mg[8] + 256 * (unsigned char)mg[9]; std::string hd(hl, ' '); f.read(&hd[0], hl);
    if (hd.find("('x', '<f4'), ('y', '<f4'), ('h', '<f4'), ('ux', '<f4'), ('uy', '<f4'), ('uz', '<f4'), ('E', '<f4'), ('t', '<f4'), ('w', '<f4'), ('pdg', '<i4')") == std::string::npos)
        G4Exception("LoadHalo", "Halo002", FatalException, ("unexpected columns: " + hd).c_str());
    HaloRec r; double sum = 0, all = 0; size_t n = 0;
    while (f.read(reinterpret_cast<char*>(&r), sizeof r)) { ++n; all += r.w;
        if (!(r.w > 0) || !(r.uz > 0)) continue;
        if (c.haloType == "n" && r.pdg != 2112) continue; if (c.haloType == "g" && r.pdg != 22) continue;
        const double E = r.E * 1e6; if (E < c.neutronEmin_eV || E >= c.neutronEmax_eV) continue;
        gHalo.push_back(r); gHaloCdf.push_back(sum += r.w); }
    if (gHalo.empty()) G4Exception("LoadHalo", "Halo003", FatalException, "no record in the energy window");
    G4cout << "HALO " << c.halo << " type " << c.haloType << " records " << n << " used " << gHalo.size() << " particles per pulse " << sum << " of " << all << G4endl;
}
}

G4double X17PrimaryGenerator::GenerateHalo(G4Event* event) {
    std::call_once(gHaloOnce, [&] { LoadHalo(fConfig); });
    const size_t i = std::min<size_t>(std::upper_bound(gHaloCdf.begin(), gHaloCdf.end(), G4UniformRand() * gHaloCdf.back()) - gHaloCdf.begin(), gHalo.size() - 1);
    const HaloRec& r = gHalo[i]; const double a = CLHEP::twopi * G4UniformRand(), c = std::cos(a), q = std::sin(a);
    auto* d = G4ParticleTable::GetParticleTable()->FindParticle(r.pdg);
    if (!d) G4Exception("GenerateHalo", "Halo004", FatalException, "unknown particle");
    fGun->SetParticleDefinition(d);
    fGun->SetParticlePosition(G4ThreeVector((c * r.x - q * r.y) * cm + fConfig.neutronBeamX_mm * mm, fConfig.gunStart_cm * cm, (q * r.x + c * r.y) * cm + fConfig.neutronBeamZ_mm * mm));
    fGun->SetParticleMomentumDirection(G4ThreeVector(c * r.ux - q * r.uy, r.uz, q * r.ux + c * r.uy).unit());
    fGun->SetParticleEnergy(r.E * MeV); fGun->SetParticleTime(std::max(0., r.t - 65.) * ns);   // t from the protons; the flash is 65 ns later
    fGun->GeneratePrimaryVertex(event); return r.E * 1e6;
}

G4double X17PrimaryGenerator::GenerateNeutron(G4Event* event) {
    if (!fConfig.halo.empty()) return GenerateHalo(event);
#ifndef USE_ROOT
    G4Exception("X17PrimaryGenerator", "NeutronMode", FatalException,
                "Neutron mode requires ROOT (USE_ROOT) to read the beam files");
    return 0.0;
#else
    std::call_once(gBeamOnce, LoadBeamData, std::cref(fConfig));

    // ── energy: inverse-CDF over flux bins, log-uniform inside the bin ───
    const double u = G4UniformRand();
    const auto it = std::lower_bound(gBeam.eCdf.begin(), gBeam.eCdf.end(), u);
    auto idx = static_cast<size_t>(it - gBeam.eCdf.begin());
    if (idx >= gBeam.eLo.size()) idx = gBeam.eLo.size() - 1;
    const double lo = gBeam.eLo[idx], hi = gBeam.eHi[idx];
    const double E_eV = lo * std::pow(hi / lo, G4UniformRand());

    // ── band: the one containing E, else the nearest in log E ───────────
    size_t kb = 0;
    double best = 1e99;
    for (size_t k = 0; k < gBeam.bands.size(); ++k) {
        const auto& B = gBeam.bands[k];
        if (E_eV >= B.eLo && E_eV < B.eHi) { kb = k; break; }
        const double d = std::fabs(std::log(E_eV / std::sqrt(B.eLo * B.eHi)));
        if (d < best) { best = d; kb = k; }
    }
    const auto& B = gBeam.bands[kb];

    // ── position: a cell from the 2D CDF, uniform inside it ─────────────
    const size_t nz = gBeam.zEdges.size() - 1;
    const auto cit = std::lower_bound(B.cdf.begin(), B.cdf.end(), G4UniformRand());
    size_t cell = static_cast<size_t>(cit - B.cdf.begin());
    if (cell >= B.cdf.size()) cell = B.cdf.size() - 1;
    const size_t ix = cell / nz, iz = cell % nz;
    double x_mm = gBeam.xEdges[ix] + G4UniformRand() * (gBeam.xEdges[ix + 1] - gBeam.xEdges[ix]);
    double z_mm = gBeam.zEdges[iz] + G4UniformRand() * (gBeam.zEdges[iz + 1] - gBeam.zEdges[iz]);
    if (fConfig.beamTurn_deg >= 0.) {      // --beam-turn
        const double a = fConfig.beamTurn_deg * CLHEP::deg, s = std::sin(a), k = std::cos(a), x0 = x_mm, z0 = z_mm;
        x_mm = -(x0 * s + z0 * k); z_mm = x0 * k - z0 * s;
    }

    // ── direction: the collimated cone plus the local spread ────────────
    const double ax = B.slope * x_mm + B.spread * G4RandGauss::shoot();
    const double az = B.slope * z_mm + B.spread * G4RandGauss::shoot();

    G4ThreeVector pos((x_mm + fConfig.neutronBeamX_mm) * mm,
                            fConfig.neutronGunY_cm * cm,
                            (z_mm + fConfig.neutronBeamZ_mm) * mm);
    if (fConfig.gunStart_cm < 1e8) {      // --gun-start-cm: trace the ray back to the start plane
        const double dy = fConfig.gunStart_cm * cm - pos.y(); pos += G4ThreeVector(ax, 1., az) * dy;
    }
    // --score: the clock starts at the spallation target, 19.5 m below y = 0
    if (fConfig.score) {
        const double T = E_eV * eV, m = fNeutron->GetPDGMass(), b = std::sqrt(T * (T + 2 * m)) / (T + m);
        fGun->SetParticleTime((19.5 * CLHEP::m + pos.y()) / (b * CLHEP::c_light));
    }

    fGun->SetParticleDefinition(fNeutron);
    fGun->SetParticlePosition(pos);
    fGun->SetParticleMomentumDirection(G4ThreeVector(ax, 1.0, az).unit());
    fGun->SetParticleEnergy(E_eV * eV);
    fGun->GeneratePrimaryVertex(event);
    return E_eV;
#endif
}

// ─────────────────────────────────────────────────────────────────────────────
// ILL PF1B beam (--beam ill; event_type = 2).  HANDOFF_SIM.md §5a.
//
// H113 ballistic supermirror guide, Abele et al., nucl-ex/0510072:
//   λ        from the measured particle-flux spectrum (Eq. 11 fit; CSV
//            lambda_A,dPhi_dlambda_per_A,...), trapezoid bins, uniform inside;
//   aperture a round disk of radius illBeamRadius_mm at the gun plane, which
//            sits illGunDist_mm upstream of the target's entrance (cell window,
//            or the capsule tip at y = −35 mm);
//   angles   uniform in |θ_h|, |θ_v| ≤ κ·λ (Eqs. 17–18);
//   exit     each ray is back-projected illExitDist_mm to the 60 × 200 mm guide
//            exit and rejected if it misses; inside, the exit's ±5 % gradient
//            across the width is applied by rejection (events stay unweighted).
// The thrown count per accepted ray goes to EventTree.n_thrown, so the
// aperture acceptance (and the rate, with beam_spot.py's exit density) is
// Σ1 / Σn_thrown.  Horizontal (h) and vertical (v) map onto sim (x, z) by
// illVerticalAxis; the beam is +Y.
namespace {
struct IllSpectrum {
    std::vector<double> lo, hi, cdf;   // trapezoid bins [Å], normalised CDF
};
IllSpectrum    gIll;
std::once_flag gIllOnce;

void LoadIllSpectrum(const SimConfig& cfg) {
    std::ifstream in(cfg.illSpectrumFile);
    if (!in) {
        G4Exception("X17PrimaryGenerator", "IllBeam", FatalException,
                    ("Cannot open ILL spectrum: " + cfg.illSpectrumFile).c_str());
        return;
    }
    std::vector<double> lam, f;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#' || !std::isdigit(static_cast<unsigned char>(line[0])))
            continue;                                   // header / comments
        std::istringstream ss(line);
        std::string a, b;
        if (!std::getline(ss, a, ',') || !std::getline(ss, b, ',')) continue;
        lam.push_back(std::stod(a));
        f.push_back(std::stod(b));
    }
    double cum = 0.0;
    for (size_t i = 0; i + 1 < lam.size(); ++i) {
        const double w = 0.5 * (f[i] + f[i + 1]) * (lam[i + 1] - lam[i]);
        if (w <= 0) continue;
        cum += w;
        gIll.lo.push_back(lam[i]);
        gIll.hi.push_back(lam[i + 1]);
        gIll.cdf.push_back(cum);
    }
    if (gIll.cdf.empty())
        G4Exception("X17PrimaryGenerator", "IllBeam", FatalException,
                    "ILL spectrum has no positive bins");
    for (auto& v : gIll.cdf) v /= cum;
    G4cout << "X17PrimaryGenerator: ILL spectrum — " << gIll.cdf.size()
           << " bins, " << gIll.lo.front() << "–" << gIll.hi.back() << " Å" << G4endl;
}
}   // namespace

G4double X17PrimaryGenerator::GenerateIllNeutron(G4Event* event, long& nThrown) {
    std::call_once(gIllOnce, LoadIllSpectrum, std::cref(fConfig));
    const auto& c = fConfig;
    const double a     = c.illBeamRadius_mm;
    const double D     = c.illExitDist_mm;
    const double halfW = c.illExitW_mm / 2, halfH = c.illExitH_mm / 2;
    // reference plane: cell window, slab front face, or the capsule tip
    double yRef = -35.0;
    if (c.cellTarget) yRef = c.cellYw_mm;
    else if (!c.slab.empty())
        yRef = -0.5 * std::stod(c.slab.substr(c.slab.find(':') + 1));
    const double yGun = yRef - c.illGunDist_mm;

    nThrown = 0;
    double lamA = 0, h = 0, v = 0, th = 0, tv = 0;
    while (true) {
        ++nThrown;
        const double u = G4UniformRand();
        auto it = std::lower_bound(gIll.cdf.begin(), gIll.cdf.end(), u);
        size_t i = std::min(static_cast<size_t>(it - gIll.cdf.begin()), gIll.cdf.size() - 1);
        lamA = gIll.lo[i] + G4UniformRand() * (gIll.hi[i] - gIll.lo[i]);
        if (c.illLambdaFixed_A > 0) lamA = c.illLambdaFixed_A;

        const double r = a * std::sqrt(G4UniformRand());
        const double phi = CLHEP::twopi * G4UniformRand();
        h = r * std::cos(phi);
        v = r * std::sin(phi);
        const double k = c.illKappa_rad_per_A * lamA;
        th = std::tan(k * (2.0 * G4UniformRand() - 1.0));
        tv = std::tan(k * (2.0 * G4UniformRand() - 1.0));

        const double h0 = h - D * th, v0 = v - D * tv;   // where the ray left the guide
        if (std::abs(h0) > halfW || std::abs(v0) > halfH) continue;
        const double w = 1.0 + c.illExitGrad * h0 / halfW;
        if (G4UniformRand() * (1.0 + std::abs(c.illExitGrad)) > w) continue;
        break;
    }

    G4ThreeVector pos, dir;
    if (c.illVerticalAxis == 'x') {          // v → x, h → z
        pos = G4ThreeVector(v * mm, yGun * mm, h * mm);
        dir = G4ThreeVector(tv, 1.0, th).unit();
    } else {                                 // v → z, h → x
        pos = G4ThreeVector(h * mm, yGun * mm, v * mm);
        dir = G4ThreeVector(th, 1.0, tv).unit();
    }
    const double E_eV = 81.804e-3 / (lamA * lamA);       // E[meV] = 81.804 / λ[Å]²

    fGun->SetParticleDefinition(fNeutron);
    fGun->SetParticlePosition(pos);
    fGun->SetParticleMomentumDirection(dir);
    fGun->SetParticleEnergy(E_eV * eV);
    fGun->GeneratePrimaryVertex(event);
    return E_eV;
}

// ─────────────────────────────────────────────────────────────────────────────
// Cosmic muons (--cosmic; event_type = 4).  See SimConfig.hh.
// Reyna, hep-ph/0604145: vertical sea-level intensity
//   I_V(p) = c1 p^-(c2 + c3 L + c4 L² + c5 L³),  L = log10(p / GeV/c),
//   c = 0.00253, 0.2455, 1.288, −0.2555, 0.0209 (fit range 1–2000 GeV/c).
// Sampled in log p from a tabulated CDF of p·I_V(p) on [0.2, 1000] GeV/c,
// with I_V held at its 1 GeV/c value below 1 GeV/c.
namespace {
std::vector<double> gMuLogP, gMuCdf;
std::once_flag gMuOnce;
void BuildMuonTable() {
    const int n = 4000;
    const double lo = std::log10(0.2), hi = std::log10(1000.0);
    auto IV = [](double p) {
        const double L = std::log10(std::max(p, 1.0));
        return 0.00253 * std::pow(std::max(p, 1.0),
            -(0.2455 + 1.288 * L - 0.2555 * L * L + 0.0209 * L * L * L));
    };
    gMuLogP.resize(n);
    gMuCdf.assign(n, 0.0);
    double prev = 0;
    for (int i = 0; i < n; ++i) {
        const double x = lo + (hi - lo) * i / (n - 1), p = std::pow(10.0, x);
        const double f = p * IV(p);                   // dN/dlog p ∝ p I(p)
        gMuLogP[i] = x;
        if (i) gMuCdf[i] = gMuCdf[i - 1] + 0.5 * (f + prev) * (hi - lo) / (n - 1);
        prev = f;
    }
    for (auto& c : gMuCdf) c /= gMuCdf.back();
}
}   // namespace

G4double X17PrimaryGenerator::GenerateCosmic(G4Event* event) {
    std::call_once(gMuOnce, BuildMuonTable);
    const auto& c = fConfig;
    // momentum
    const double u = G4UniformRand();
    auto it = std::lower_bound(gMuCdf.begin(), gMuCdf.end(), u);
    size_t i = std::max<size_t>(1, std::min<size_t>(it - gMuCdf.begin(), gMuCdf.size() - 1));
    const double t = (gMuCdf[i] > gMuCdf[i - 1]) ? (u - gMuCdf[i - 1]) / (gMuCdf[i] - gMuCdf[i - 1]) : 0.5;
    const double p_GeV = std::pow(10.0, gMuLogP[i - 1] + t * (gMuLogP[i] - gMuLogP[i - 1]));
    // zenith: dN/dθ ∝ cos³θ sinθ → cosθ = u^(1/4), θ < 85°
    double ct;
    do { ct = std::pow(G4UniformRand(), 0.25); } while (ct < std::cos(85.0 * deg));
    const double st = std::sqrt(1 - ct * ct), ph = CLHEP::twopi * G4UniformRand();
    // local frame: a, b span the horizontal plane, w is up
    const double a = (G4UniformRand() - 0.5) * c.cosmicPlane_mm;
    const double b = (G4UniformRand() - 0.5) * c.cosmicPlane_mm;
    const double da = st * std::cos(ph), db = st * std::sin(ph), dw = -ct;
    G4ThreeVector pos, dir;
    if (c.illVerticalAxis == 'x') {          // up = +x; horizontal plane (y, z)
        pos = G4ThreeVector(c.cosmicHeight_mm, a, b) * mm;
        dir = G4ThreeVector(dw, da, db);
    } else {                                 // up = +z; horizontal plane (x, y)
        pos = G4ThreeVector(a, b, c.cosmicHeight_mm) * mm;
        dir = G4ThreeVector(da, db, dw);
    }
    const bool plus = G4UniformRand() < 1.27 / 2.27;
    G4ParticleDefinition* mu = plus ? fMuPlus : fMuMinus;
    const double m = mu->GetPDGMass();
    const double pp = p_GeV * GeV;
    fGun->SetParticleDefinition(mu);
    fGun->SetParticlePosition(pos);
    fGun->SetParticleMomentumDirection(dir);
    fGun->SetParticleEnergy(std::sqrt(pp * pp + m * m) - m);
    fGun->GeneratePrimaryVertex(event);
    return p_GeV;
}

// ─────────────────────────────────────────────────────────────────────────────
// Gamma-source mode (event_type = 3): biased wall-background generator.
// Re-emits one capture-cascade γ per event from a capture-vertex library
// (CSV: volume,x_mm,y_mm,z_mm — from scripts/make_capture_library.py).
// Line energies/intensities: IAEA-PGAA thermal-capture evaluations.
// Each event carries weight = (captures in volume per neutron) × (Σ I_γ)
//                              / N_generated — applied in analysis.

namespace {
struct CascadeLine { double e_MeV, intensity; };

// ²⁸Al prompt lines > 2 MeV (per capture); soft lines can't reach the trigger
const std::vector<CascadeLine> kAlLines = {
    {7.724, 0.275}, {7.693, 0.044}, {6.316, 0.019}, {6.102, 0.020},
    {5.134, 0.020}, {4.903, 0.019}, {4.734, 0.055}, {4.691, 0.026},
    {4.660, 0.029}, {4.259, 0.070}, {4.133, 0.068}, {3.876, 0.035},
    {3.591, 0.046}, {3.539, 0.072}, {3.465, 0.085}, {3.034, 0.082},
    {2.960, 0.036}, {2.821, 0.045}, {2.590, 0.035}, {2.283, 0.047},
};
// CFRP: ¹²C lines + ¹H 2.22 MeV weighted by capture share within CFRP
// (n_C·σ_C : n_H·σ_H ≈ 0.16 : 0.84 for 85/4 wt% C/H)
const std::vector<CascadeLine> kCfrpLines = {
    {4.945, 0.675 * 0.16}, {3.684, 0.323 * 0.16}, {2.223, 1.0 * 0.84},
};

struct CaptureLib {
    std::vector<std::array<double, 3>> posAl, posCfrp;   // [mm]
    bool ok = false;
};
CaptureLib    gCapLib;
std::once_flag gCapOnce;

void LoadCaptureLib(const SimConfig& cfg) {
    std::ifstream in(cfg.captureLibFile);
    if (!in) {
        G4Exception("X17PrimaryGenerator", "GammaSource", FatalException,
                    ("Cannot open capture library: " + cfg.captureLibFile).c_str());
        return;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#' || line.rfind("volume", 0) == 0)
            continue;
        std::istringstream ss(line);
        std::string vol, sx, sy, sz;
        if (!std::getline(ss, vol, ',') || !std::getline(ss, sx, ',') ||
            !std::getline(ss, sy, ',')  || !std::getline(ss, sz, ','))
            continue;
        std::array<double, 3> p{std::stod(sx), std::stod(sy), std::stod(sz)};
        if (vol.find("Al") != std::string::npos)        gCapLib.posAl.push_back(p);
        else if (vol.find("CFRP") != std::string::npos) gCapLib.posCfrp.push_back(p);
    }
    gCapLib.ok = !(gCapLib.posAl.empty() && gCapLib.posCfrp.empty());
    if (!gCapLib.ok)
        G4Exception("X17PrimaryGenerator", "GammaSource", FatalException,
                    "Capture library contains no Al/CFRP vertices");
    G4cout << "X17PrimaryGenerator: capture library — "
           << gCapLib.posAl.size() << " Al + "
           << gCapLib.posCfrp.size() << " CFRP vertices" << G4endl;
}

const CascadeLine& SampleLine(const std::vector<CascadeLine>& lines) {
    double tot = 0.0;
    for (const auto& l : lines) tot += l.intensity;
    double u = tot * G4UniformRand();
    for (const auto& l : lines) {
        u -= l.intensity;
        if (u <= 0) return l;
    }
    return lines.back();
}
}   // namespace

G4double X17PrimaryGenerator::GenerateGammaSource(G4Event* event) {
    std::call_once(gCapOnce, LoadCaptureLib, std::cref(fConfig));

    // pick a vertex proportional to library population (Al vs CFRP)
    const size_t nAl = gCapLib.posAl.size(), nCf = gCapLib.posCfrp.size();
    const bool useAl = G4UniformRand() * (nAl + nCf) < double(nAl);
    const auto& vec  = useAl ? gCapLib.posAl : gCapLib.posCfrp;
    const auto& p    = vec[static_cast<size_t>(G4UniformRand() * vec.size())
                           % vec.size()];
    const auto& line = SampleLine(useAl ? kAlLines : kCfrpLines);

    fGun->SetParticleDefinition(fGamma);
    fGun->SetParticlePosition(G4ThreeVector(p[0] * mm, p[1] * mm, p[2] * mm));
    fGun->SetParticleMomentumDirection(IsotropicDirection());
    fGun->SetParticleEnergy(line.e_MeV * MeV);
    fGun->GeneratePrimaryVertex(event);
    return line.e_MeV;
}

// ─────────────────────────────────────────────────────────────────────────────
// γ-line source (--gamma-lines E:w,E:w,...; event_type 3).  One isotropic γ per
// event from the pair-vertex distribution, line drawn ∝ w; returns E_γ [MeV].
// An entry may be a cascade, E1+E2+...:w (e.g. ¹⁰B(n,γ) 7.007+4.444:54.2):
// every γ of the drawn cascade is emitted isotropically and independently from
// the same vertex, and the first (primary) energy is returned.
namespace {
std::vector<CascadeLine> gGammaLines;
std::vector<std::vector<double>> gGammaCascades;   // energies of entry i [MeV]
std::once_flag gGammaLinesOnce;

void ParseGammaLines(const SimConfig& cfg) {
    std::stringstream ss(cfg.gammaLines);
    std::string item;
    while (std::getline(ss, item, ',')) {
        const auto c = item.find(':');
        const double w = (c == std::string::npos) ? 1.0 : std::stod(item.substr(c + 1));
        std::vector<double> es;
        std::stringstream es_ss(item.substr(0, c));
        std::string tok;
        while (std::getline(es_ss, tok, '+')) es.push_back(std::stod(tok));
        if (es.empty() || w < 0 || *std::min_element(es.begin(), es.end()) <= 0)
            G4Exception("X17PrimaryGenerator", "GammaLines", FatalException,
                        ("Bad --gamma-lines entry: " + item).c_str());
        gGammaLines.push_back({es.front(), w});
        gGammaCascades.push_back(es);
    }
    if (gGammaLines.empty())
        G4Exception("X17PrimaryGenerator", "GammaLines", FatalException, "Empty --gamma-lines");
    G4cout << "X17PrimaryGenerator: gamma lines —";
    for (size_t i = 0; i < gGammaLines.size(); ++i) {
        G4cout << " ";
        for (size_t k = 0; k < gGammaCascades[i].size(); ++k)
            G4cout << (k ? "+" : "") << gGammaCascades[i][k];
        G4cout << " MeV (w " << gGammaLines[i].intensity << ")";
    }
    G4cout << G4endl;
}
}   // namespace

void X17PrimaryGenerator::GenerateIon(G4Event* event) {
    auto* ion = G4IonTable::GetIonTable()->GetIon(fConfig.ionZ, fConfig.ionA, 0.);
    fGun->SetParticleDefinition(ion);
    fGun->SetParticleCharge(0.);
    fGun->SetParticlePosition(SampleHe3Vertex(fConfig));
    fGun->SetParticleMomentumDirection(IsotropicDirection());
    fGun->SetParticleEnergy(0.);
    fGun->GeneratePrimaryVertex(event);
}

// --crossing: isotropic electrons of the 12B ground-state branch (allowed shape, Q = 13.369 MeV, T > Emin).  A share crossAimed is drawn towards a
// rectangle parallel to the chamber plane of the birth's arm, the rest isotropically; w = f_iso / f_mixture, so every direction is covered,
// the mean of w is 1 and w <= 1/(1 - crossAimed).  Never aim all of them: electrons that scatter into the chambers are then missing.
G4double X17PrimaryGenerator::GenerateCrossing(G4Event* event, double& weight) {
    const auto& c = fConfig; const G4ThreeVector v = SampleHe3Vertex(c) / mm;
    const int n = std::abs(v.z()) > std::abs(v.x()) ? 2 : 0, h = 2 - n;      // normal of the plane, horizontal axis in it
    G4ThreeVector d;
    if (G4UniformRand() < c.crossAimed) {
        G4ThreeVector t(c.crossC[0], c.crossC[1], c.crossC[2]);
        t[h] += c.crossH[0] * (2*G4UniformRand() - 1); t[1] += c.crossH[1] * (2*G4UniformRand() - 1); d = (t - v).unit();
    } else d = IsotropicDirection();
    double p = 0.;                                                            // density per sr of the aimed part
    const double k = (c.crossC[n] - v[n]) / d[n];
    if (k > 0. && std::abs(v[h] + k*d[h] - c.crossC[h]) <= c.crossH[0] && std::abs(v[1] + k*d[1] - c.crossC[1]) <= c.crossH[1])
        p = k*k / std::abs(d[n]) / (4*c.crossH[0]*c.crossH[1]);
    weight = 1. / (c.crossAimed * p * 4*CLHEP::pi + 1. - c.crossAimed);
    const double Q = 13.369, me = 0.51099895, E0 = c.crossEmin_MeV; double T;
    do T = E0 + (Q - E0)*G4UniformRand(); while (G4UniformRand()*2320. > std::sqrt(T*T + 2*T*me)*(T + me)*(Q - T)*(Q - T));
    fGun->SetParticleDefinition(fElectron); fGun->SetParticlePosition(v*mm); fGun->SetParticleMomentumDirection(d); fGun->SetParticleEnergy(T*MeV);
    fGun->GeneratePrimaryVertex(event);
    return T;
}

G4double X17PrimaryGenerator::GenerateGammaLines(G4Event* event) {
    std::call_once(gGammaLinesOnce, ParseGammaLines, std::cref(fConfig));
    const auto& line = SampleLine(gGammaLines);
    const auto& cascade = gGammaCascades[static_cast<size_t>(&line - gGammaLines.data())];
    const G4ThreeVector vertex = SampleHe3Vertex(fConfig);
    fGun->SetParticleDefinition(fGamma);
    fGun->SetParticlePosition(vertex);
    for (const double e : cascade) {
        fGun->SetParticleMomentumDirection(IsotropicDirection());
        fGun->SetParticleEnergy(e * MeV);
        fGun->GeneratePrimaryVertex(event);
    }
    return line.e_MeV;
}

// ─────────────────────────────────────────────────────────────────────────────
void X17PrimaryGenerator::GenerateSingle(G4Event* event) {
    G4ParticleTable* pt = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition* pd = pt->FindParticle(fConfig.singleParticleName);
    if (!pd) pd = fElectron;

    G4double theta = fConfig.singleParticleTheta_deg * deg;
    G4double phi   = fConfig.singleParticlePhi_deg   * deg;
    G4ThreeVector momDir(std::sin(theta) * std::cos(phi),
                          std::cos(theta),
                          std::sin(theta) * std::sin(phi));

    fGun->SetParticlePosition(G4ThreeVector(0, 0, 0));
    fGun->SetParticleDefinition(pd);
    fGun->SetParticleEnergy(fConfig.singleParticleEnergy_MeV * MeV);
    fGun->SetParticleMomentumDirection(momDir);
    fGun->GeneratePrimaryVertex(event);
}
