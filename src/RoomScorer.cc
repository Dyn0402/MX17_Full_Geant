// RoomScorer.cc -- see RoomScorer.hh
#include "RoomScorer.hh"
#include "RoomBuilder.hh"
#include "X17PrimaryGenerator.hh"
#include "G4UserRunAction.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4UserStackingAction.hh"
#include "G4HadronicProcess.hh"
#include "G4ProcessType.hh"
#include "G4HadronicProcessType.hh"
#include "G4Event.hh"
#include "G4Ions.hh"
#include "G4Neutron.hh"
#include "G4Run.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4TrackingManager.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4VProcess.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>
#include "TFile.h"
#include "TTree.h"

namespace {
enum Kind { kPrompt = 0, kCap = 1, kNinel = 2, kDecay = 3 };
struct Src { int kind, Z, A, vol; double t; float x, y, z, En; int fromE; };
struct Dep { double t; float e; signed char arm, det; int src; };      // det 0-3 wall group, 4 5 plastic, 6 liquid, 7 wall bar without readout
struct Trk { int arm, src; double t; G4ThreeVector p, d; double lo, hi; float ke; };
int DetOf(const std::string& n) { return n == "PlasticScint" ? 1 : n == "BackScintL" ? 2 : n == "BackScintR" ? 3 : n == "LiqScint_1" ? 4 : n == "DriftGas" ? 5 : 0; }

struct State {
    const SimConfig& cfg; const std::array<ArmAxes, 4>& ax; State(const SimConfig& c, const std::array<ArmAxes, 4>& a) : cfg(c), ax(a) {}
    std::unordered_map<int, int> srcOf;            // track -> source
    std::unordered_map<int, int> endOf;            // neutron or ion track -> source made at its end
    std::vector<Src> src; std::vector<Dep> dep; std::map<std::pair<int, int>, Trk> trk; double E0 = 0, T0 = 0; int ev = 0;
    long nstep = 0, stepSum = 0; std::vector<int> det;                          // by LV instance id
    std::map<std::tuple<int, int, int, int, int>, std::array<double, 2>> tally;          // kind, vol, Z, A, time bin -> n, sum of E at capture
    double flu[2][40][60] = {};                    // track length [cm] of neutrons in wall bars / plastic bars: energy bin (4 per decade from 1e-4 eV), time bin
    double fluV[2][60] = {};                       // the same weighted with sqrt(.0253/E)
    TFile* f = nullptr; TTree* T = nullptr; long nT = 0;
    int b_ev, b_arm, b_kind, b_Z, b_A, b_vol, b_n, b_nsrc; double b_t, b_st; float b_E0, b_g[4], b_p[2], b_l, b_x, b_y, b_z, b_En, b_dca, b_ytr, b_tu, b_tv, b_ke, b_ts, b_u, b_v, b_wfrac;
    static int TB(double ns) { return ns <= 1e3 ? 0 : std::min(59, 1 + (int)(8 * std::log10(ns / 1e3))); }     // 8 per decade from 1 us
    void Tally(int k, int v, int Z, int A, double t, double E) { auto& q = tally[{k, v, Z, A, TB(t)}]; q[0] += 1; q[1] += E; }
};

class Run : public G4UserRunAction {
public:
    State& s; explicit Run(State& q) : s(q) {}
    void BeginOfRunAction(const G4Run*) override {
        s.det.assign(G4LogicalVolumeStore::GetInstance()->size() + 10, 0);
        for (auto* l : *G4LogicalVolumeStore::GetInstance()) { if ((int)s.det.size() <= l->GetInstanceID()) s.det.resize(l->GetInstanceID() + 1, 0); s.det[l->GetInstanceID()] = DetOf(l->GetName()); }
        s.f = new TFile((s.cfg.outFile + "_clu.root").c_str(), "RECREATE", "", 505); s.T = new TTree("clu", "clusters"); auto* T = s.T;
        T->Branch("ev", &s.b_ev); T->Branch("E0", &s.b_E0); T->Branch("arm", &s.b_arm); T->Branch("t", &s.b_t); T->Branch("g", s.b_g, "g[4]/F"); T->Branch("p", s.b_p, "p[2]/F"); T->Branch("l", &s.b_l); T->Branch("ts", &s.b_ts);
        T->Branch("kind", &s.b_kind); T->Branch("Z", &s.b_Z); T->Branch("A", &s.b_A); T->Branch("vol", &s.b_vol); T->Branch("st", &s.b_st); T->Branch("x", &s.b_x); T->Branch("y", &s.b_y); T->Branch("z", &s.b_z); T->Branch("En", &s.b_En);
        T->Branch("ntr", &s.b_n); T->Branch("dca", &s.b_dca); T->Branch("ytr", &s.b_ytr); T->Branch("tu", &s.b_tu); T->Branch("tv", &s.b_tv); T->Branch("ke", &s.b_ke); T->Branch("u", &s.b_u); T->Branch("v", &s.b_v);
    }
    void EndOfRunAction(const G4Run* r) override {
        s.f->cd(); s.T->Write(); s.f->Close();
        auto* L = G4LogicalVolumeStore::GetInstance(); std::map<int, G4LogicalVolume*> by; for (auto* l : *L) by[l->GetInstanceID()] = l;
        std::ofstream o(s.cfg.outFile + "_tally.csv"); o << "kind,vol,name,tag,mat,Z,A,tb,n,sumE_eV\n";
        for (auto& q : s.tally) { auto [k, v, Z, A, b] = q.first; const std::string n = by.count(v) ? by[v]->GetName() : "none"; auto it = room::Tags().find(n);
            o << k << ',' << v << ',' << n << ',' << (it == room::Tags().end() ? "setup" : it->second) << ',' << (by.count(v) ? by[v]->GetMaterial()->GetName() : "") << ',' << Z << ',' << A << ',' << b << ',' << q.second[0] << ',' << q.second[1] << '\n'; }
        std::ofstream u(s.cfg.outFile + "_flu.csv"); u << "det,eb,tb,cm\n"; for (int d = 0; d < 2; ++d) { for (int e = 0; e < 40; ++e) for (int b = 0; b < 60; ++b) if (s.flu[d][e][b] > 0) u << d << ',' << e << ',' << b << ',' << s.flu[d][e][b] << '\n';
            for (int b = 0; b < 60; ++b) if (s.fluV[d][b] > 0) u << d << ",-1," << b << ',' << s.fluV[d][b] << '\n'; }
        std::ofstream m(s.cfg.outFile + "_vols.csv"); m << "vol,name,tag,mat,kg\n"; for (auto& q : by) { auto it = room::Tags().find(q.second->GetName()); m << q.first << ',' << q.second->GetName() << ',' << (it == room::Tags().end() ? "setup" : it->second) << ',' << q.second->GetMaterial()->GetName() << ",0\n"; }
        G4cout << "Run Summary (score): events " << r->GetNumberOfEvent() << " clusters " << s.nT << " steps " << s.stepSum + s.nstep << G4endl;
    }
};

class Evt : public G4UserEventAction {
public:
    State& s; explicit Evt(State& q) : s(q) {}
    void BeginOfEventAction(const G4Event* e) override {
        s.srcOf.clear(); s.endOf.clear(); s.src.clear(); s.dep.clear(); s.trk.clear(); s.stepSum += s.nstep; s.nstep = 0; s.ev = e->GetEventID();
        s.E0 = e->GetPrimaryVertex()->GetPrimary()->GetKineticEnergy() / eV; s.T0 = e->GetPrimaryVertex()->GetT0();
        s.src.push_back({kPrompt, 0, 0, 0, 0., 0, 0, 0, 0, 0});
    }
    void EndOfEventAction(const G4Event*) override {
        auto& d = s.dep; if (d.empty()) return;
        std::sort(d.begin(), d.end(), [](const Dep& a, const Dep& b) { return a.arm != b.arm ? a.arm < b.arm : a.t < b.t; });
        const double* q = s.cfg.capsulePose; const G4ThreeVector c0(q[0], q[1], q[2]), ca = G4ThreeVector(q[3], 1., q[4]).unit();
        for (size_t i = 0; i < d.size();) {
            size_t j = i; double g[8] = {}, tsum = 0, esum = 0; std::map<int, double> by; double last = d[i].t;
            while (j < d.size() && d[j].arm == d[i].arm && d[j].t - last < 200.) { last = d[j].t; g[(int)d[j].det] += d[j].e; const double w = d[j].det >= 4 && d[j].det <= 5 ? d[j].e : 1e-3 * d[j].e; by[d[j].src] += w; tsum += w * d[j].t; esum += w; ++j; }
            const double t = tsum / esum; const double gm = *std::max_element(g, g + 4), pm = std::max(g[4], g[5]);
            if (last > 2e4 && (gm > 0.1 || pm > 0.3)) {
                int b = 0; double m = -1; for (auto& x : by) if (x.second > m) { m = x.second; b = x.first; } const Src& r = s.src[b];
                s.b_ev = s.ev; s.b_E0 = s.E0; s.b_arm = d[i].arm; s.b_t = t; for (int k = 0; k < 4; ++k) s.b_g[k] = g[k]; s.b_p[0] = g[4]; s.b_p[1] = g[5]; s.b_l = g[6]; s.b_ts = d[i].t;
                s.b_kind = r.kind; s.b_Z = r.Z; s.b_A = r.A; s.b_vol = r.vol; s.b_st = r.t; s.b_x = r.x; s.b_y = r.y; s.b_z = r.z; s.b_En = r.En;
                s.b_n = 0; s.b_dca = s.b_ytr = s.b_tu = s.b_tv = s.b_ke = s.b_u = s.b_v = -999;
                for (auto& x : s.trk) { const Trk& k = x.second; if (k.arm != d[i].arm || k.t < d[i].t - 200 || k.t > last + 200 || k.hi - k.lo < 20.) continue; const auto& a = s.ax[k.arm]; const double w = k.d.dot(a.wHat); if (std::abs(w) < 1e-6) continue;
                    const double tu = k.d.dot(a.uHat) / w, tv = k.d.y() / w; if (std::abs(tu) > .5 || std::abs(tv) > .5) continue; if (s.b_n++) continue;
                    const G4ThreeVector n = k.d.cross(ca), r0 = k.p - c0; s.b_dca = std::abs(r0.dot(n.unit())); // height where the track passes the axis
                    const double cd = k.d.dot(ca), l = (r0.dot(ca) * cd - r0.dot(k.d)) / (1 - cd * cd); s.b_ytr = (k.p + l * k.d).y(); s.b_tu = tu; s.b_tv = tv; s.b_ke = k.ke; const G4ThreeVector dl = k.p - a.frontFace; s.b_u = dl.dot(a.uHat); s.b_v = dl.y(); }
                s.T->Fill(); ++s.nT;
            }
            i = j;
        }
    }
};

class Trkg : public G4UserTrackingAction {
public:
    State& s; explicit Trkg(State& q) : s(q) {}
    void PreUserTrackingAction(const G4Track* t) override {
        int src = 0; const int id = t->GetTrackID(), pa = t->GetParentID();
        if (pa) { auto e = s.endOf.find(pa); auto p = s.srcOf.find(pa); src = e != s.endOf.end() ? e->second : p != s.srcOf.end() ? p->second : 0; }
        s.srcOf[id] = src;
        const auto* d = t->GetDefinition(); if (d->GetAtomicMass() < 5 || d->GetPDGStable()) return;
        const auto* ion = dynamic_cast<const G4Ions*>(d); if (!ion || ion->GetExcitationEnergy() > 1 * eV) return;
        const auto* l = t->GetLogicalVolumeAtVertex(); if (d->GetPDGLifeTime() > 1 * us) s.Tally(4, l ? l->GetInstanceID() : 0, d->GetAtomicNumber(), d->GetAtomicMass(), t->GetGlobalTime() / ns, 0);
    }
};

class Stp : public G4UserSteppingAction {
public:
    State& s; explicit Stp(State& q) : s(q) {}
    void UserSteppingAction(const G4Step* st) override {
        G4Track* t = st->GetTrack(); if (++s.nstep > 5000000 && s.nstep < 5000021) G4cout << "LONG EVENT " << s.ev << " " << t->GetDefinition()->GetParticleName() << " step " << t->GetCurrentStepNumber() << " E " << t->GetKineticEnergy() / eV << " eV t " << t->GetGlobalTime() / ns << " ns L " << st->GetStepLength() / mm << " mm in " << t->GetVolume()->GetName() << " at " << t->GetPosition() / mm << " by " << (st->GetPostStepPoint()->GetProcessDefinedStep() ? st->GetPostStepPoint()->GetProcessDefinedStep()->GetProcessName() : "") << G4endl;
        if (static const bool dbg = std::getenv("ROOM_DBGCAP"); dbg && st->GetPostStepPoint()->GetProcessDefinedStep() && st->GetPostStepPoint()->GetProcessDefinedStep()->GetProcessName() == "nCapture") {
            std::ostringstream o; int A = 0; for (const auto* q : *st->GetSecondaryInCurrentStep()) { if (q->GetDefinition()->GetPDGEncoding() == 22) o << " " << q->GetKineticEnergy() / keV; else A = std::max(A, q->GetDefinition()->GetAtomicMass()); }
            G4cout << "CAP " << A << o.str() << G4endl; }
        const auto* pre = st->GetPreStepPoint(); const auto* post = st->GetPostStepPoint(); const auto* lv = pre->GetPhysicalVolume()->GetLogicalVolume(); const int li = lv->GetInstanceID(); const auto* d = t->GetDefinition();
        const int det = s.det[li];
        if (d == G4Neutron::Definition()) {
            if (det == 1 || det == 2 || det == 3) { const double E = std::max(pre->GetKineticEnergy() / eV, 1e-4); const int k = det == 1 ? 0 : 1, b = State::TB(pre->GetGlobalTime() / ns); const double L = st->GetStepLength() / cm;
                s.flu[k][std::min(39, std::max(0, (int)(4 * (std::log10(E) + 4))))][b] += L; s.fluV[k][b] += L * std::sqrt(.0253 / E); }
            if (t->GetTrackStatus() == fStopAndKill) {
                const auto* p = post->GetProcessDefinedStep(); if (!p || p->GetProcessType() != fHadronic) return; const int sub = p->GetProcessSubType();
                const int kind = sub == fCapture ? kCap : kNinel; int Z = 0, A = 0; const auto* hp = dynamic_cast<const G4HadronicProcess*>(p); if (hp) { Z = hp->GetTargetNucleus()->GetZ_asInt(); A = hp->GetTargetNucleus()->GetA_asInt(); }
                const double tn = post->GetGlobalTime() / ns, E = pre->GetKineticEnergy() / eV; s.Tally(kind, li, Z, A, tn, E);
                const auto x = post->GetPosition(); s.endOf[t->GetTrackID()] = (int)s.src.size(); s.src.push_back({kind, Z, A, li, tn, (float)x.x(), (float)x.y(), (float)x.z(), (float)E, 0});
            } else if (post->GetGlobalTime() > s.cfg.tkill_ms * ms) { s.Tally(5, li, 0, 0, post->GetGlobalTime() / ns, pre->GetKineticEnergy() / eV); t->SetTrackStatus(fStopAndKill); }
            return;
        }
        if (d->GetAtomicMass() >= 3 && t->GetTrackStatus() != fAlive) {
            const auto* p = post->GetProcessDefinedStep(); if (p && p->GetProcessType() == fDecay && !st->GetSecondaryInCurrentStep()->empty()) {
                const auto x = post->GetPosition(); s.endOf[t->GetTrackID()] = (int)s.src.size(); s.src.push_back({kDecay, d->GetAtomicNumber(), d->GetAtomicMass(), li, post->GetGlobalTime() / ns, (float)x.x(), (float)x.y(), (float)x.z(), 0, 0}); }
        }
        if (!det) return; const double e = st->GetTotalEnergyDeposit() / MeV; const double q = d->GetPDGCharge();
        int arm; const auto* touch = pre->GetTouchable();
        if (det == 1 || det == 5) arm = touch->GetVolume(0)->GetCopyNo(); else if (det == 4) arm = touch->GetVolume(1)->GetCopyNo(); else arm = touch->GetVolume(2)->GetCopyNo();
        const int src = s.srcOf[t->GetTrackID()];
        if (det == 5) {
            if (std::abs(q) < .5 || d->GetLeptonNumber() == 0) return; const auto& a = s.ax[arm]; const double w0 = (pre->GetPosition() - a.frontFace).dot(a.wHat) / mm, w1 = (post->GetPosition() - a.frontFace).dot(a.wHat) / mm;
            auto it = s.trk.find({t->GetTrackID(), arm}); if (it == s.trk.end()) s.trk[{t->GetTrackID(), arm}] = {arm, src, pre->GetGlobalTime() / ns, pre->GetPosition(), pre->GetMomentumDirection(), std::min(w0, w1), std::max(w0, w1), (float)(pre->GetKineticEnergy() / MeV)};
            else { it->second.lo = std::min({it->second.lo, w0, w1}); it->second.hi = std::max({it->second.hi, w0, w1}); }
            return;
        }
        if (e <= 0) return; int dd = det + 2;                 // 2,3 -> plastic 4,5 ; 4 -> 6
        if (det == 1) { const auto& a = s.ax[arm]; const double us = (touch->GetTranslation(0) - a.frontFace).dot(a.uHat) / mm - 10. * s.cfg.mm_pinwheel_shift_cm[arm];   // from the middle of the structure
            const int k = (int)std::floor((us + 250.) / 25.); if (k >= 1 && k <= 16) dd = (k - 1) / 4; else dd = 7; }
        // light of heavy particles: one tenth of the energy
        s.dep.push_back({0.5 * (pre->GetGlobalTime() + post->GetGlobalTime()) / ns, (float)(std::abs(d->GetPDGMass()) > 500. ? 0.1 * e : e), (signed char)arm, (signed char)dd, src});
    }
};

class Stk : public G4UserStackingAction {
public:
    State& s; explicit Stk(State& q) : s(q) {}
    G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* t) override { if (t->GetGlobalTime() > 1e13) return fKill; const auto* d = t->GetDefinition(); if (d->GetPDGEncoding() == 12 || std::abs(d->GetPDGEncoding()) == 14 || d->GetPDGEncoding() == -12) return fKill; return fUrgent; }
};
}   // namespace

void RoomScorerInit::Build() const {
    auto* s = new State(fCfg, fDet->GetArmAxes());
    SetUserAction(new X17PrimaryGenerator(fCfg)); SetUserAction(new Run(*s)); SetUserAction(new Evt(*s)); SetUserAction(new Trkg(*s)); SetUserAction(new Stp(*s)); SetUserAction(new Stk(*s));
}
