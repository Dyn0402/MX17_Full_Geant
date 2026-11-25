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
#include "G4Threading.hh"

#include <cstring>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <vector>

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
                                const std::array<ArmAxes, 4>& armAxes)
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
            const bool transport = !p || p->GetProcessName().find("Transportation") != std::string::npos ||
                                   p->GetProcessName() == "StepLimiter";
            const G4ThreeVector fp = step->GetPostStepPoint()->GetPosition();
            if (!transport) {
                ed.first_proc = p->GetProcessName();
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

    G4double edep = step->GetTotalEnergyDeposit();
    if (edep <= 0.0) return;

    const G4VPhysicalVolume* pv = step->GetPreStepPoint()->GetPhysicalVolume();
    if (!pv) return;

    // Volume name is the logical volume name (shared across arms)
    const std::string volName = pv->GetLogicalVolume()->GetName();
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
    if (armID < 0 || armID > 3) return;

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
    if (!proc || proc->GetProcessName() != "conv") return;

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
    const double coso = std::max(-1.0, std::min(1.0, dm.dot(dp)));
    cp.openingAngle_deg = std::acos(coso) / deg;

    fEventAction->GetEventData().convPairs.push_back(cp);
}
