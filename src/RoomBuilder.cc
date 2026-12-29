// RoomBuilder.cc -- see RoomBuilder.hh
#include "RoomBuilder.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4Cons.hh"
#include "G4ExtrudedSolid.hh"
#include "G4SubtractionSolid.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Region.hh"
#include "G4SystemOfUnits.hh"
#include "G4QuickRand.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <set>
#include <sstream>
#include <vector>

namespace room {
static std::map<std::string, std::string> gTags;
const std::map<std::string, std::string>& Tags() { return gTags; }
namespace {
struct Part { std::string id, tag, mat; double rho, kg; bool keep; G4VSolid* s; G4Transform3D T, Ti; G4ThreeVector lo, hi; double vol = 0, left = 1; int parent = -1; std::vector<std::pair<G4VSolid*, G4Transform3D>> cuts; bool drop = false; bool vac = false; G4LogicalVolume* lv = nullptr; std::string why; };
struct Placed { G4VSolid* s; G4Transform3D T, Ti; G4ThreeVector lo, hi; std::string id; };

void Bounds(const G4VSolid* s, const G4Transform3D& T, G4ThreeVector& lo, G4ThreeVector& hi) {
    G4ThreeVector a, b; s->BoundingLimits(a, b); lo = G4ThreeVector(1e9, 1e9, 1e9); hi = -lo;
    for (int k = 0; k < 8; ++k) { const G4Point3D p = T * G4Point3D(k & 1 ? a.x() : b.x(), k & 2 ? a.y() : b.y(), k & 4 ? a.z() : b.z());
        for (int i = 0; i < 3; ++i) { lo[i] = std::min(lo[i], p[i]); hi[i] = std::max(hi[i], p[i]); } }
}
struct Rnd { unsigned long x = 88172645463325252UL; double operator()() { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return (x >> 11) * 1.1102230246251565e-16; } };
constexpr double kTol = 0.02;       // mm: shared regions thinner than this are ignored
inline bool In(const G4VSolid* s, const G4Transform3D& Ti, const G4ThreeVector& p, double tol = kTol) {
    const G4ThreeVector q = Ti * G4Point3D(p); return s->Inside(q) == kInside && (tol <= 0 || s->DistanceToOut(q) > tol); }
// volume shared by a and b [mm3] (0 = none seen) from points in the common box and on both surfaces
template <class A, class B> double Shared(const A& a, const B& b, Rnd& r, int n) {
    G4ThreeVector lo, hi; double V = 1;
    for (int i = 0; i < 3; ++i) { lo[i] = std::max(a.lo[i], b.lo[i]); hi[i] = std::min(a.hi[i], b.hi[i]); if (hi[i] - lo[i] <= kTol) return 0; V *= hi[i] - lo[i]; }
    int c = 0;
    for (int k = 0; k < n; ++k) { const G4ThreeVector p(lo.x() + r() * (hi.x() - lo.x()), lo.y() + r() * (hi.y() - lo.y()), lo.z() + r() * (hi.z() - lo.z())); if (In(a.s, a.Ti, p) && In(b.s, b.Ti, p)) ++c; }
    if (c) return V * c / n;
    for (int k = 0; k < 300; ++k) {
        const G4ThreeVector p = a.T * G4Point3D(a.s->GetPointOnSurface()), q = b.T * G4Point3D(b.s->GetPointOnSurface());
        if (In(b.s, b.Ti, p, 0.05) || In(a.s, a.Ti, q, 0.05)) return V / n;
    }
    return 0;
}
// is a completely inside b (surfaces may touch)?
template <class A, class B> bool Contained(const A& a, const B& b) {
    for (int i = 0; i < 3; ++i) if (a.lo[i] < b.lo[i] - 1e-3 || a.hi[i] > b.hi[i] + 1e-3) return false;
    for (int k = 0; k < 1500; ++k) if (b.s->Inside(b.Ti * (a.T * G4Point3D(a.s->GetPointOnSurface()))) == kOutside) return false;
    return true;
}
double Volume(const Part& p, Rnd& r) {      // analytic for the plain shapes, sampled for the rest
    if (auto* b = dynamic_cast<G4Box*>(p.s)) return b->GetCubicVolume();
    if (auto* b = dynamic_cast<G4Tubs*>(p.s)) return b->GetCubicVolume();
    if (auto* b = dynamic_cast<G4Cons*>(p.s)) return b->GetCubicVolume();
    G4ThreeVector a, b; p.s->BoundingLimits(a, b); int c = 0, n = 40000;
    for (int k = 0; k < n; ++k) if (p.s->Inside(G4ThreeVector(a.x() + r() * (b.x() - a.x()), a.y() + r() * (b.y() - a.y()), a.z() + r() * (b.z() - a.z()))) == kInside) ++c;
    return (b.x() - a.x()) * (b.y() - a.y()) * (b.z() - a.z()) * c / n;
}

// ---------------------------------------------------------------- materials
G4Material* Mat(const std::string& key, double rho, const SimConfig& cfg) {
    static std::map<std::string, G4Material*> made; std::ostringstream n; n << "R_" << key << "_" << std::round(rho * 1000) / 1000; if (rho < 0.01) n << "_" << rho;
    if (made.count(n.str())) return made[n.str()];
    auto* nist = G4NistManager::Instance(); auto el = [&](const char* s) { return nist->FindOrBuildElement(s); };
    if (key == "vacuum") return made[n.str()] = nist->FindOrBuildMaterial("G4_Galactic");
    auto ts = [&](const char* name) { auto* e = G4Element::GetElement(name, false); if (!cfg.tsHydrogen) return el("H"); return e ? e : new G4Element(name, "H", 1., 1.00794 * g / mole); };
    G4Element *hP = ts("TS_H_of_Polyethylene"), *hW = ts("TS_H_of_Water");
    std::vector<std::pair<G4Element*, double>> f; G4Material* base = nullptr;
    const auto PEf = [&](double w) { f.push_back({hP, .1437 * w}); f.push_back({el("C"), .8563 * w}); };
    if (key == "Pb") base = nist->FindOrBuildMaterial("G4_Pb");
    else if (key == "Fe" || key == "steel") f = {{el("Fe"), .985}, {el("Mn"), .008}, {el("C"), .002}, {el("Si"), .005}};
    else if (key == "SS") f = {{el("Fe"), .69}, {el("Cr"), .19}, {el("Ni"), .10}, {el("Mn"), .02}};
    else if (key == "Al") f = {{el("Al"), .975}, {el("Mg"), .008}, {el("Si"), .008}, {el("Mn"), .005}, {el("Fe"), .004}};        // 6000 series
    else if (key == "Cu") base = nist->FindOrBuildMaterial("G4_Cu");
    else if (key == "PE") PEf(1.);
    else if (key == "PE_B5") f = {{hP, .1351}, {el("C"), .8049}, {el("B"), .06}};           // n_TOF FLUKA (hall_g4)
    else if (key == "PE_Li") f = {{hP, .132142}, {el("Li"), .075}, {el("C"), .792857}};
    else if (key == "concrete") f = {{el("O"), .529}, {el("Si"), .337}, {hW, cfg.roomHyd}, {el("Na"), .016}, {el("Mg"), .002}, {el("Al"), .034}, {el("C"), .001}, {el("K"), .013}, {el("Ca"), .044}, {el("Fe"), .014}};
    else if (key == "kapton") f = {{hP, .02636}, {el("C"), .69113}, {el("N"), .07327}, {el("O"), .20924}};   // windows of the beam pipe (not "plastic", which has three times the hydrogen)
    else if (key == "plastic") f = {{hP, .085}, {el("C"), .85}, {el("N"), .045}, {el("O"), .02}};     // ABS-like, guessed
    else if (key == "PLA") f = {{hP, .056}, {el("C"), .50}, {el("O"), .444}};
    else if (key == "mylar") base = nist->FindOrBuildMaterial("G4_MYLAR");
    else if (key == "glass") f = {{el("Si"), .377}, {el("O"), .54}, {el("B"), .040}, {el("Na"), .028}, {el("Al"), .012}, {el("K"), .003}};   // borosilicate
    else if (key == "liquid_scint") f = {{hP, .122}, {el("C"), .878}};
    else if (key == "carbon_fibre") f = {{el("C"), .8968}, {hP, .0207}, {el("O"), .0826}};
    else if (key == "FR4") f = {{el("Si"), .16}, {el("O"), .39}, {el("C"), .23}, {hP, .02}, {el("Ca"), .07}, {el("Al"), .045}, {el("B"), .015}, {el("Br"), .05}, {el("Cu"), .02}};   // E-glass with 8 % B2O3, brominated epoxy
    else if (key == "elec") f = {{el("Al"), .40}, {el("Fe"), .27}, {el("Cu"), .10}, {el("Si"), .035}, {el("O"), .075}, {el("C"), .085}, {hP, .0115}, {el("Ca"), .012}, {el("B"), .0025}, {el("Br"), .009}};
    else if (key == "cable") {                                                             // copper .44, dielectric PE .28, jacket .28
        f.push_back({el("Cu"), .44}); PEf(.28);
        if (cfg.roomCable == "pvc") { f.push_back({hP, .28 * .055}); f.push_back({el("C"), .28 * .43}); f.push_back({el("Cl"), .28 * .43}); f.push_back({el("Ca"), .28 * .035}); f.push_back({el("O"), .28 * .05}); }   // plasticised PVC with chalk
        else { f.push_back({hP, .28 * .072}); f.push_back({el("C"), .28 * .30}); f.push_back({el("O"), .28 * .42}); f.push_back({el("Al"), .28 * .208}); }   // halogen free: EVA + 60 % Al(OH)3 (CERN IS23)
    } else G4Exception("RoomBuilder", "mat", FatalException, ("unknown material " + key).c_str());
    G4Material* m;
    if (base) { m = new G4Material(n.str(), rho * g / cm3, 1); m->AddMaterial(base, 1.); }
    else { std::map<G4Element*, double> q; double s = 0; for (auto& x : f) { q[x.first] += x.second; s += x.second; }
        m = new G4Material(n.str(), rho * g / cm3, (int)q.size()); for (auto& x : q) m->AddElement(x.first, x.second / s); }
    return made[n.str()] = m;
}
std::set<std::string> Split(const std::string& s) { std::set<std::string> o; std::stringstream ss(s); std::string i; while (std::getline(ss, i, ',')) if (!i.empty()) o.insert(i); return o; }
}   // namespace

void Build(G4LogicalVolume* world, const SimConfig& cfg) {
    std::ifstream f(cfg.roomFile); if (!f) G4Exception("RoomBuilder", "file", FatalException, ("cannot read " + cfg.roomFile).c_str());
    const auto dropTags = Split(cfg.roomDrop); std::map<std::string, double> scale;
    for (auto& s : Split(cfg.roomScale)) { const auto c = s.find(':'); scale[s.substr(0, c)] = std::stod(s.substr(c + 1)); }
    std::vector<Part> P; std::string line; Rnd rnd;
    while (std::getline(f, line)) {
        std::vector<std::string> c; std::stringstream ss(line); std::string x; while (std::getline(ss, x, '|')) c.push_back(x);
        if (c.size() != 10) G4Exception("RoomBuilder", "line", FatalException, line.c_str());
        Part p; p.id = c[0]; p.tag = c[1]; p.mat = c[2]; p.rho = std::stod(c[3]); p.kg = std::stod(c[4]); p.keep = c[5] == "1"; p.vac = p.mat == "vacuum";
        if (dropTags.count(p.tag)) continue;
        if (scale.count(p.tag)) p.rho *= scale[p.tag];
        auto num = [](const std::string& s) { std::vector<double> v; std::stringstream q(s); double d; while (q >> d) v.push_back(d); return v; };
        const auto a = num(c[7]), R = num(c[8]), t = num(c[9]);
        if (c[6] == "box") p.s = new G4Box(p.id, a[0], a[1], a[2]);
        else if (c[6] == "tube") p.s = new G4Tubs(p.id, a[0], a[1], a[2], 0, CLHEP::twopi);
        else if (c[6] == "cone") p.s = new G4Cons(p.id, a[0], a[1], a[2], a[3], a[4], 0, CLHEP::twopi);
        else {
            size_t i = 0; const double hz = a[i++]; const int nh = (int)a[i++]; G4VSolid* s = nullptr;
            for (int h = 0; h <= nh; ++h) { const int n = (int)a[i++]; std::vector<G4TwoVector> q; for (int k = 0; k < n; ++k) { q.push_back({a[i], a[i+1]}); i += 2; }
                auto* e = new G4ExtrudedSolid(p.id, q, h ? hz + 1. : hz, G4TwoVector(0, 0), 1., G4TwoVector(0, 0), 1.);
                s = h ? (G4VSolid*)new G4SubtractionSolid(p.id, s, e) : (G4VSolid*)e; }
            p.s = s;
        }
        CLHEP::Hep3Vector cx(R[0], R[3], R[6]), cy(R[1], R[4], R[7]), cz(R[2], R[5], R[8]);
        cx = cx.unit(); cy = (cy - cy.dot(cx) * cx).unit(); cz = cx.cross(cy);
        p.T = G4Transform3D(G4RotationMatrix(cx, cy, cz), G4ThreeVector(t[0], t[1], t[2])); p.Ti = p.T.inverse();
        Bounds(p.s, p.T, p.lo, p.hi); p.vol = Volume(p, rnd); P.push_back(std::move(p));
    }
    std::stable_sort(P.begin(), P.end(), [](const Part& a, const Part& b) { return a.vac != b.vac ? a.vac : a.vol > b.vol; });
    // the set-up as it stands
    std::vector<Placed> S;
    for (size_t i = 0; i < world->GetNoDaughters(); ++i) { auto* v = world->GetDaughter(i); Placed q; q.s = v->GetLogicalVolume()->GetSolid(); q.id = v->GetName();
        q.T = G4Transform3D(v->GetObjectRotationValue(), v->GetObjectTranslation()); q.Ti = q.T.inverse(); Bounds(q.s, q.T, q.lo, q.hi); S.push_back(q); }
    std::map<std::string, std::array<double, 5>> tab; std::ostringstream log; int nd = 0, nc = 0, nin = 0;
    // 1) against the set-up: drop duplicates, cut the rest
    for (auto& p : P) {
        if (p.vac) continue; double sh = 0; std::vector<int> who; std::string names;
        for (size_t j = 0; j < S.size(); ++j) { const double v = Shared(p, S[j], rnd, 1500); if (v > 0) { sh += v; who.push_back((int)j); if (who.size() < 4) names += " " + S[j].id; } }
        if (who.empty()) continue;
        const double fr = sh / p.vol;
        if (fr > 0.5) { p.drop = true; p.why = names; log << "SETUP-DUP " << p.id << " " << p.tag << " kg " << p.kg << " shared " << fr << names << "\n"; ++nd; continue; }
        for (int j : who) p.cuts.push_back({S[j].s, S[j].T}); p.left -= fr; nc += (int)who.size();
        log << "SETUP-CUT " << p.id << " " << p.tag << " kg " << p.kg << " shared " << fr << " by " << who.size() << names << "\n";
    }
    P.erase(std::remove_if(P.begin(), P.end(), [&](const Part& p) { if (p.drop) { auto& t = tab[p.tag + " " + p.mat]; t[0] += p.kg; t[1] += p.kg; } return p.drop; }), P.end());
    // 2) among the parts, largest first
    for (size_t i = 0; i < P.size(); ++i) {
        Part& p = P[i]; std::vector<std::pair<size_t, double>> ov;
        for (size_t j = 0; j < i; ++j) { if (P[j].drop) continue; const double v = Shared(p, P[j], rnd, p.keep && P[j].keep ? 500 : 2000); if (v > 0) ov.push_back({j, v}); }
        int par = -1; for (auto& o : ov) if (Contained(p, P[o.first]) && P[o.first].cuts.empty()) par = (int)o.first;      // smallest one that holds it
        const std::string root = p.id.substr(0, p.id.find('#'));
        if (p.keep && par >= 0 && P[par].keep) { p.drop = true; log << "CABLE-IN-CABLE " << p.id << " in " << P[par].id << " kg " << p.kg << "\n"; P[par].rho *= 1 + p.kg / std::max(P[par].kg, 1e-9); P[par].kg += p.kg; continue; }
        p.parent = par; if (par >= 0) ++nin;
        std::set<int> anc; for (int q = par; q >= 0; q = P[q].parent) anc.insert(q);
        for (auto& o : ov) { const int j = (int)o.first; if (anc.count(j)) { if (j == par) P[j].left -= o.second / P[j].vol; continue; }
            P[j].cuts.push_back({p.s, p.T}); P[j].left -= o.second / P[j].vol; ++nc;
            if (o.second > 0.02 * p.vol && o.second > 500.) log << "CUT " << P[j].id << " (" << P[j].kg << " kg) by " << p.id << " (" << p.kg << " kg) shared cm3 " << o.second / 1000 << "\n"; }
    }
    // 3) place
    auto* rg = new G4Region("RoomRegion"); int n = 0, bad = 0;
    for (auto& p : P) {
        auto& t = tab[p.tag + " " + p.mat]; t[0] += p.kg; if (p.drop) continue;
        G4VSolid* s = p.s; for (auto& c : p.cuts) s = new G4SubtractionSolid(p.id, s, c.first, p.Ti * c.second);
        double rho = p.rho; const double left = std::max(p.left, 0.); if (p.keep && left < 1. && left > 0.02) rho /= std::max(left, 0.25);
        if (left <= 0.02 && !p.vac && p.cuts.size()) { log << "GONE " << p.id << " kg " << p.kg << "\n"; p.drop = true; t[2] += p.kg; continue; }
        const std::string root = p.id.substr(0, p.id.find('#')); gTags[root] = p.tag;
        p.lv = new G4LogicalVolume(s, Mat(p.mat, rho, cfg), root); G4LogicalVolume* mo = world; G4Transform3D T = p.T;
        if (p.parent >= 0 && P[p.parent].lv) { mo = P[p.parent].lv; T = P[p.parent].Ti * p.T; } else if (p.parent >= 0) log << "NOPARENT " << p.id << "\n";
        auto* pv = new G4PVPlacement(T, p.lv, root, mo, false, 0, false); ++n;
        if (mo == world) rg->AddRootLogicalVolume(p.lv);
        t[3] += p.vac ? 0 : p.vol * left * rho / 1e6; t[4] += 1;
        if (cfg.roomCheck > 0 && pv->CheckOverlaps(cfg.roomCheck, 0.05 * mm, true, 1)) { ++bad; log << "OVERLAP " << p.id << " tag " << p.tag << "\n"; }
    }
    G4cout << "RoomBuilder: " << cfg.roomFile << ": " << n << " volumes, " << nd << " duplicates of the set-up left out, " << nc << " cuts, " << nin << " daughters, " << bad << " overlaps left (check " << cfg.roomCheck << ")" << G4endl;
    G4cout << "ROOMTAB tag mat | kg in table | kg dropped as duplicate | kg lost to cuts (gone) | kg placed | volumes" << G4endl;
    for (auto& t : tab) { G4cout << "ROOMTAB " << t.first << " |"; for (double v : t.second) G4cout << " " << v; G4cout << G4endl; }
    if (!cfg.roomLog.empty()) std::ofstream(cfg.roomLog) << log.str();
}
}   // namespace room
