// SteppingAction.cc
// Fires for every step. Records one HitData entry per step in a scored volume.
// The armID is the physical volume's copy number (set at placement time).
// Local u,v,w are computed from the arm's axis vectors stored in DetectorConstruction.

#include "SteppingAction.hh"
#include "EventAction.hh"
#include "EventData.hh"
#include "DetectorConstruction.hh"

#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4ParticleDefinition.hh"
#include "G4VProcess.hh"
#include "G4LossTableManager.hh"
#include "G4EmSaturation.hh"
#include "G4Threading.hh"

#include <cstring>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <vector>

// TAU3 (--conv-bias): a biased process is wrapped by G4BiasingProcessInterface, named "biasWrapper(<name>)";
// the bookkeeping below uses the physics process's own name.
static std::string Unwrap(const std::string& n) {
    static const std::string w = "biasWrapper(";
    if (n.compare(0, w.size(), w) == 0 && n.back() == ')') return n.substr(w.size(), n.size() - w.size() - 1);
    return n;
}

// Volumes scored — any step with edep > 0 in these gets a HitData entry
const std::map<std::string, bool> SteppingAction::kScoredVolumes = {
    {"DriftGas",    true},
    {"AmpGas",      true},
    {"PlasticScint",true},   // SiPM wall scint bars (3 mm)
    {"LiqScint_1",  true},   // single 2cm LAB layer
    {"BackScintL",  true},   // 2.5cm plastic scint, left bar
    {"BackScintR",  true},   // 2.5cm plastic scint, right bar
};

// Particles drawn by the trajectory dump: the neutron itself plus the charged
// products of (n,p)t and of any pair/cascade, so an event display shows the
// neutron path AND what it made at the end.  In neutron mode every track
// descends from the one primary neutron, so a particle-type filter suffices.
const std::set<std::string> SteppingAction::kTrajParticles = {
    "neutron", "proton", "triton", "alpha", "deuteron", "He3",
    "e-", "e+", "gamma", "mu-", "mu+",   // mu: cosmic event displays (lnl_x17 2026-11-20)
};

SteppingAction::SteppingAction(const SimConfig& cfg, EventAction* eventAction,
                                const std::array<ArmAxes, 5>& armAxes)
    : G4UserSteppingAction(), fConfig(cfg),
      fEventAction(eventAction), fArmAxes(armAxes) {}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    // ── Trajectory dump for event displays (--trajdump) ──────────────────
    if (fConfig.trajDump) DumpTrajectoryStep(step);

    // ── γ→e⁺e⁻ pair-production truth (neutron mode, --gamma-lines) ─────────
    // The Al(n,γ) 7.72 MeV capture γ pair-produces in the Al capsule, faking
    // the IPC/X17 e⁺e⁻ final state.  Record every conversion's birth kinematics
    // (opening angle is the only surviving discriminant — no vertex, no calo).
    // At LNL the same record gives the external pair conversion (EPC) of the
    // ⁸Be γ lines in the target, backing and chamber.
    if (fConfig.neutronMode || !fConfig.gammaLines.empty()) RecordConvPair(step);

    // ── γ lines: the primary γ's first interaction (first_vol/proc/xyz) and, with --gamma-kill-escape,
    // the kill of a γ that leaves the target region without interacting (lnl_x17 EPC run, 2026-11-25).
    if (!fConfig.gammaLines.empty() && step->GetTrack()->GetTrackID() == 1) {
        EventData& ed = fEventAction->GetEventData();
        if (ed.first_proc.empty()) {
            const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
            const bool transport = !p || Unwrap(p->GetProcessName()).find("Transportation") != std::string::npos ||
                                   p->GetProcessName() == "StepLimiter" || p->GetProcessName() == "biasWrapper(0)";
            const G4ThreeVector fp = step->GetPostStepPoint()->GetPosition();
            if (!transport) {
                ed.first_proc = Unwrap(p->GetProcessName());
                const G4VPhysicalVolume* fpv = step->GetPreStepPoint()->GetPhysicalVolume();
                ed.first_vol = fpv ? fpv->GetLogicalVolume()->GetName() : "OutOfWorld";
                ed.first_x = fp.x() / mm; ed.first_y = fp.y() / mm; ed.first_z = fp.z() / mm;
            } else if (fConfig.gammaKillR_mm > 0) {
                const double r = fp.mag() / mm;
                const double rt = std::hypot(fp.x(), fp.z()) / mm;
                const double y = fp.y() / mm;
                const bool inside = r < fConfig.gammaKillR_mm ||
                                    (rt < fConfig.gammaKillTubeR_mm && y < 0 && y > fConfig.gammaKillYmin_mm);
                if (!inside) {
                    step->GetTrack()->SetTrackStatus(fStopAndKill);
                    ed.first_proc = "killed";
                    ed.first_vol = "escaped";
                    ed.first_x = fp.x() / mm; ed.first_y = fp.y() / mm; ed.first_z = fp.z() / mm;
                    return;
                }
            }
        }
    }

    // ── Neutron terminal-interaction recording (neutron mode) ────────────
    // Record where the PRIMARY neutron track ENDS via a hadronic interaction:
    // volume, position, and process name.  NOTE: ³He(n,p)t is filed under
    // "neutronInelastic" by the HP package — "nCapture" is radiative capture
    // only — so we must catch any process that kills the track.
    // Used for the capture budget and to build the gamma-source library
    // (library wants nCapture in Al/CFRP; budget wants everything).
    if (fConfig.neutronMode) {
        const G4Track* trk = step->GetTrack();
        // First physics interaction of the primary (anything but transport):
        // uncollided transmission for the V1 slab check, and where the beam
        // first scatters in a target.
        if (trk->GetTrackID() == 1) {
            EventData& ed = fEventAction->GetEventData();
            const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
            if (ed.first_proc.empty() && p &&
                p->GetProcessName().find("Transportation") == std::string::npos &&
                p->GetProcessName() != "StepLimiter") {
                ed.first_proc = p->GetProcessName();
                const G4VPhysicalVolume* fpv = step->GetPreStepPoint()->GetPhysicalVolume();
                ed.first_vol = fpv ? fpv->GetLogicalVolume()->GetName() : "OutOfWorld";
                const G4ThreeVector fp = step->GetPostStepPoint()->GetPosition();
                ed.first_x = fp.x() / mm; ed.first_y = fp.y() / mm; ed.first_z = fp.z() / mm;
            }
        }
        if (trk->GetTrackID() == 1 &&
            trk->GetTrackStatus() == fStopAndKill &&
            trk->GetDefinition()->GetParticleName() == "neutron") {
            const G4StepPoint* post = step->GetPostStepPoint();
            const G4VProcess*  proc = post->GetProcessDefinedStep();
            const G4String procName = proc ? proc->GetProcessName() : "unknown";
            if (procName != "Transportation") {     // ignore world-boundary exit
                EventData& ed = fEventAction->GetEventData();
                const G4VPhysicalVolume* cpv = post->GetPhysicalVolume()
                    ? post->GetPhysicalVolume()
                    : step->GetPreStepPoint()->GetPhysicalVolume();
                if (cpv) ed.capture_vol = cpv->GetLogicalVolume()->GetName();
                ed.capture_proc = procName;
                G4ThreeVector cp = post->GetPosition();
                ed.cap_x = cp.x() / mm;
                ed.cap_y = cp.y() / mm;
                ed.cap_z = cp.z() / mm;
                // Track weight at the terminal interaction: 1/bias-factor for a
                // cross-section-biased ³He(n,γ), 1.0 in analog runs.  Summed in
                // analysis to recover the unbiased (effective) capture rate.
                ed.weight = trk->GetWeight();
            }
        }
    }

    // TAU3: root bookkeeping (only with --layers; analog runs untouched)
    const bool layersOn = fConfig.LayerTruth();   // TAU3 mode
    if (layersOn && step->GetTrack()->GetCurrentStepNumber() == 1) RegisterRoot(step);

    G4double edep = step->GetTotalEnergyDeposit();
    if (edep <= 0.0) return;

    const G4VPhysicalVolume* pv = step->GetPreStepPoint()->GetPhysicalVolume();
    if (!pv) return;

    // Volume name is the logical volume name (shared across arms)
    const std::string volName = pv->GetLogicalVolume()->GetName();
    if (layersOn && volName == "Layer_Scint") {
        EventData& ed = fEventAction->GetEventData();
        const int k = pv->GetCopyNo();
        if (k >= 0 && k < (int)ed.layE.size()) {
            ed.layE[k] += edep / keV;
            auto it = ed.rootOf.find(step->GetTrack()->GetTrackID());
            if (it != ed.rootOf.end() && it->second > 0) {
                auto r = ed.roots.find(it->second);
                if (r != ed.roots.end()) r->second.lay[k] += edep / keV;
            }
        }
        return;
    }
    if (kScoredVolumes.find(volName) == kScoredVolumes.end()) return;

    const G4Track* track = step->GetTrack();
    const G4StepPoint* pre = step->GetPreStepPoint();

    // For most volumes the arm copy number is on the physical volume itself.
    // Nested volumes carry copy number 0 (wrong for arms 1-3), so we walk up
    // the touchable to the ancestor that has the arm copy number:
    //   BackScintL/R: BackScint → BackScintAl → BackScintTape[arm copy]
    //                 (→ BackScintShield[arm copy] with --plastic-shield)
    //   LiqScint_1:   LiqScint_1 → LS_VesselCFRP[arm copy]
    int armID;
    if (volName == "BackScintL" || volName == "BackScintR") {
        const int d = fConfig.plasticShield.empty() ? 2 : 3;
        armID = pre->GetTouchable()->GetVolume(d)->GetCopyNo();
    } else if (volName == "LiqScint_1") {
        armID = pre->GetTouchable()->GetVolume(1)->GetCopyNo();
    } else {
        armID = pv->GetCopyNo();
    }
    if (armID < 0 || armID > (fConfig.telescopes.empty() ? 3 : 4)) return;
    if (layersOn && armID < 4) {   // TAU3: the root's family energy in this arm's scintillators (the gas is not counted)
        if (volName == "PlasticScint" || volName == "BackScintL" || volName == "BackScintR" || volName == "LiqScint_1") {
            EventData& ed = fEventAction->GetEventData();
            auto it = ed.rootOf.find(step->GetTrack()->GetTrackID());
            if (it != ed.rootOf.end() && it->second > 0) {
                auto r = ed.roots.find(it->second);
                if (r != ed.roots.end()) r->second.arm[armID] += edep / MeV;
            }
        }
    }

    // Global hit position (midpoint of step)
    G4ThreeVector gpos = 0.5 * (pre->GetPosition() +
                                  step->GetPostStepPoint()->GetPosition());

    // Local u,v,w from arm axis vectors
    const ArmAxes& ax = fArmAxes[armID];
    G4ThreeVector delta = gpos - ax.frontFace;
    G4double u = delta.dot(ax.uHat) / mm;
    G4double v = delta.dot(ax.vHat) / mm;
    G4double w = delta.dot(ax.wHat) / mm;

    G4ThreeVector momDir = pre->GetMomentumDirection();

    HitData h;
    h.eventID  = fEventAction->GetEventData().eventID;
    h.trackID  = track->GetTrackID();
    h.parentID = track->GetParentID();
    h.armID    = armID;
    std::strncpy(h.detType,  volName.c_str(),                                      31); h.detType[31]  = '\0';
    std::strncpy(h.particle, track->GetDefinition()->GetParticleName().c_str(), 31); h.particle[31] = '\0';
    h.u    = u;
    h.v    = v;
    h.w    = w;
    h.edep = edep / eV;
    if (volName != "DriftGas" && volName != "AmpGas")
        h.evis = G4LossTableManager::Instance()->EmSaturation()->VisibleEnergyDepositionAtAStep(step) / eV;
    h.ke   = pre->GetKineticEnergy() / MeV;
    h.time = pre->GetGlobalTime()    / ns;
    h.gx   = gpos.x() / mm;
    h.gy   = gpos.y() / mm;
    h.gz   = gpos.z() / mm;
    h.px   = momDir.x();
    h.py   = momDir.y();
    h.pz   = momDir.z();

    // Birth truth of the depositing track (leg-mechanism characterization)
    const G4LogicalVolume* vlv = track->GetLogicalVolumeAtVertex();
    std::strncpy(h.origin_vol, vlv ? vlv->GetName().c_str() : "", 31);
    h.origin_vol[31] = '\0';
    const G4VProcess* cproc = track->GetCreatorProcess();
    std::strncpy(h.origin_proc,
                 cproc ? cproc->GetProcessName().c_str() : "primary", 31);
    h.origin_proc[31] = '\0';
    h.origin_ke = track->GetVertexKineticEnergy() / MeV;
    const G4ThreeVector vpos = track->GetVertexPosition();
    h.ox = vpos.x() / mm;
    h.oy = vpos.y() / mm;
    h.oz = vpos.z() / mm;

    fEventAction->GetEventData().hits.push_back(h);
}

// ─────────────────────────────────────────────────────────────────────────────
// One CSV row per step of a followed particle, for the first
// trajDumpMaxEvents events.  Segment endpoints (pre→post) are written
// explicitly so the consumer can draw each step as a line without stitching;
// KE at both ends shows the slowing-down along the path.
void SteppingAction::DumpTrajectoryStep(const G4Step* step) {
    const int eid = fEventAction->GetEventData().eventID;
    if (eid < 0 || eid >= fConfig.trajDumpMaxEvents) return;

    const G4Track* trk = step->GetTrack();
    const std::string pname = trk->GetDefinition()->GetParticleName();
    if (kTrajParticles.find(pname) == kTrajParticles.end()) return;

    if (!fTrajOpenTried) {
        fTrajOpenTried = true;
        std::ostringstream fn;
        fn << fConfig.outFile << "_traj";
        const int tid = G4Threading::G4GetThreadId();
        if (tid >= 0) fn << "_t" << tid;
        fn << ".csv";
        fTrajFile.open(fn.str());
        if (fTrajFile.is_open())
            fTrajFile << "eventID,trackID,parentID,particle,istep,"
                         "pre_x,pre_y,pre_z,post_x,post_y,post_z,"
                         "ke_pre_MeV,ke_post_MeV,volume,process,edep_MeV\n";
    }
    if (!fTrajFile.is_open()) return;

    const G4StepPoint* pre  = step->GetPreStepPoint();
    const G4StepPoint* post = step->GetPostStepPoint();
    const G4VProcess*  proc = post->GetProcessDefinedStep();
    const std::string  procName = proc ? proc->GetProcessName() : "none";
    const G4VPhysicalVolume* pv = pre->GetPhysicalVolume();
    const std::string  vol = pv ? pv->GetLogicalVolume()->GetName() : "OutOfWorld";
    const G4ThreeVector p0 = pre->GetPosition();
    const G4ThreeVector p1 = post->GetPosition();

    fTrajFile << eid << ',' << trk->GetTrackID() << ',' << trk->GetParentID() << ','
              << pname << ',' << trk->GetCurrentStepNumber() << ','
              << p0.x()/mm << ',' << p0.y()/mm << ',' << p0.z()/mm << ','
              << p1.x()/mm << ',' << p1.y()/mm << ',' << p1.z()/mm << ','
              << pre->GetKineticEnergy()/MeV << ',' << post->GetKineticEnergy()/MeV << ','
              << vol << ',' << procName << ','
              << step->GetTotalEnergyDeposit()/MeV << '\n';
}

// ─────────────────────────────────────────────────────────────────────────────
// If this step is a photon `conv` (pair production), record the birth truth of
// the e⁺e⁻ daughters.  This is the Al(n,γ) 7.72 MeV background to X17/IPC — the
// same e⁺e⁻ final state — and the opening angle is the only surviving handle.
void SteppingAction::RecordConvPair(const G4Step* step) {
    const G4Track* trk = step->GetTrack();
    if (trk->GetDefinition()->GetPDGEncoding() != 22) return;   // gammas only
    const G4StepPoint* post = step->GetPostStepPoint();
    const G4VProcess*  proc = post->GetProcessDefinedStep();
    if (!proc || Unwrap(proc->GetProcessName()) != "conv") return;

    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (!secs) return;

    const G4Track *em = nullptr, *ep = nullptr;
    for (const G4Track* s : *secs) {
        const int pdg = s->GetDefinition()->GetPDGEncoding();
        if      (pdg ==  11 && !em) em = s;   // e-
        else if (pdg == -11 && !ep) ep = s;   // e+
    }
    if (!em || !ep) return;                    // need a full pair

    ConvPair cp;
    cp.gamma_E = step->GetPreStepPoint()->GetKineticEnergy() / MeV;
    const G4ThreeVector v = post->GetPosition();
    cp.vx = v.x() / mm; cp.vy = v.y() / mm; cp.vz = v.z() / mm;
    const G4VPhysicalVolume* pv = step->GetPreStepPoint()->GetPhysicalVolume();
    const std::string vol = pv ? pv->GetLogicalVolume()->GetName() : "OutOfWorld";
    std::strncpy(cp.conv_vol, vol.c_str(), 31); cp.conv_vol[31] = '\0';

    const G4ThreeVector dm = em->GetMomentumDirection();
    const G4ThreeVector dp = ep->GetMomentumDirection();
    cp.em_ke = em->GetKineticEnergy() / MeV;
    cp.em_px = dm.x(); cp.em_py = dm.y(); cp.em_pz = dm.z();
    cp.ep_ke = ep->GetKineticEnergy() / MeV;
    cp.ep_px = dp.x(); cp.ep_py = dp.y(); cp.ep_pz = dp.z();
    cp.gamma_trackID = trk->GetTrackID();
    cp.w = em->GetWeight();
    const double coso = std::max(-1.0, std::min(1.0, dm.dot(dp)));
    cp.openingAngle_deg = std::acos(coso) / deg;

    fEventAction->GetEventData().convPairs.push_back(cp);
}

// ─────────────────────────────────────────────────────────────────────────────
// TAU3 (lnl_x17 lifetime/layers, 2026-12-16).  Root of a track: the root of its parent if that is a lepton
// family; otherwise the track itself if it is charged (a primary lepton or muon, or a charged particle made
// by a photon of a primary γ's family), else 0.  A track's parent always took its first step before the
// track was created, so the parent is already in rootOf.
int SteppingAction::VolCode(const std::string& n) {
    static const std::map<std::string, int> k = {
        {"LiTarget_Film", 1}, {"LiTarget_Backing", 2}, {"Layer_Scint", 3}, {"Layer_Wrap", 4},
        {"Layer_EndCap", 5}, {"LiChamber_Wall", 6}, {"LiTarget_Holder", 7}, {"Layer_Frame", 8},
        {"LiChamber_Vac", 9}, {"Layer_EndAir", 10}, {"LiChamber_Flange", 11}, {"BeamDump", 12}, {"World", 13},
        {"LiTarget_Dome", 14}, {"LiTarget_Rim", 15}, {"BeamLine_Tube", 16}};
    auto it = k.find(n);
    return it == k.end() ? 0 : it->second;
}

int SteppingAction::ProcCode(const std::string& p) {
    static const std::map<std::string, int> k = {
        {"primary", 0}, {"conv", 1}, {"compt", 2}, {"phot", 3}, {"eIoni", 4}, {"eBrem", 5}, {"annihil", 6}};
    auto it = k.find(p);
    return it == k.end() ? 9 : it->second;
}

void SteppingAction::RegisterRoot(const G4Step* step) {
    const G4Track* trk = step->GetTrack();
    EventData& ed = fEventAction->GetEventData();
    const int tid = trk->GetTrackID(), pid = trk->GetParentID();
    int r = 0;
    if (pid > 0) {
        auto it = ed.rootOf.find(pid);
        if (it != ed.rootOf.end()) r = it->second;
    }
    if (r == 0 && trk->GetDefinition()->GetPDGCharge() != 0) r = tid;
    ed.rootOf[tid] = r;
    if (r != tid) return;
    LayerRoot lr;
    lr.pdg = trk->GetDefinition()->GetPDGEncoding();
    const G4StepPoint* pre = step->GetPreStepPoint();
    const G4VPhysicalVolume* pv = pre->GetPhysicalVolume();
    if (pv) {
        lr.vol = VolCode(pv->GetLogicalVolume()->GetName());
        lr.layer = (lr.vol == 3 || lr.vol == 4 || lr.vol == 2) ? pv->GetCopyNo() : -1;
    }
    const G4VProcess* cp = trk->GetCreatorProcess();
    lr.proc = cp ? ProcCode(Unwrap(cp->GetProcessName())) : 0;
    const G4ThreeVector v = trk->GetVertexPosition(), d = trk->GetVertexMomentumDirection();
    lr.x = v.x() / mm; lr.y = v.y() / mm; lr.z = v.z() / mm;
    lr.dx = d.x(); lr.dy = d.y(); lr.dz = d.z();
    lr.ke = trk->GetVertexKineticEnergy() / MeV;
    lr.w = pre->GetWeight();
    lr.lay.assign(fConfig.layerN, 0.0);
    ed.roots[tid] = lr;
}
