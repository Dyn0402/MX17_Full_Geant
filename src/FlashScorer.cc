// FlashScorer.cc — see FlashScorer.hh.

#include "FlashScorer.hh"

#include <cmath>
#include <cstring>
#include <map>
#include <tuple>

#ifdef USE_ROOT
#include "TTree.h"
#include "TH1D.h"
#include "TString.h"
#endif

namespace {
constexpr double kC_mm_per_ns = 299.792458;
// t_rel window upper edges [ns]; the last one is the time cut
constexpr double kTWinHi[FlashScorer::kNTWin - 1] = {10.0, 100.0, 1e3, 1e4, 1e6};

int DetIndex(const char* det) {
    if (!std::strcmp(det, "DriftGas"))     return 0;
    if (!std::strcmp(det, "AmpGas"))       return 1;
    if (!std::strcmp(det, "PlasticScint")) return 2;
    if (!std::strcmp(det, "BackScintL") || !std::strcmp(det, "BackScintR")) return 3;
    if (!std::strcmp(det, "LiqScint_1"))   return 4;
    return -1;
}
}   // namespace

FlashScorer::FlashScorer(const SimConfig& cfg) : fConfig(cfg) {
    if (cfg.flashGeom == "iso") {
        fTRef_ns  = cfg.flashIsoR_mm / kC_mm_per_ns;
        fArea_cm2 = M_PI * std::pow(cfg.flashIsoR_mm / 10.0, 2);        // Φ = N / (π R²)
    } else {
        fTRef_ns = std::fabs(cfg.flashY0_mm) / kC_mm_per_ns;
        if (cfg.flashGeom == "halo")
            fArea_cm2 = std::pow(2 * cfg.flashHaloHalf_mm / 10.0, 2)
                      - M_PI * std::pow(cfg.flashHaloHole_mm / 10.0, 2);
    }
    for (int a = 0; a < 4; ++a) {
        fQv[a].assign(kNBand, 0.0);
        fQu[a].assign(kNBand, 0.0);
    }
}

void FlashScorer::Book() {
#ifdef USE_ROOT
    fEvt = new TTree("FlashEvt", "per-event deposits [eV] (events with any deposit)");
    fEvt->Branch("eventID", &b_eventID);
    fEvt->Branch("drift", b_drift, "drift[4]/D");
    fEvt->Branch("amp",   b_amp,   "amp[4]/D");
    fEvt->Branch("sipm",  b_sipm,  "sipm[4]/D");
    fEvt->Branch("back",  b_back,  "back[4]/D");
    fEvt->Branch("liq",   b_liq,   "liq[4]/D");
    fEvt->Branch("driftT", b_driftT, Form("driftT[4][%d]/D", kNTWin));

    fGrp = new TTree("FlashGroup", "per (event, arm, volume, particle, origin) deposits [eV]");
    fGrp->Branch("eventID", &g_eventID);
    fGrp->Branch("arm", &g_arm);
    fGrp->Branch("det", &g_det);            // 0 drift 1 amp 2 sipm 3 plastics 4 liquid
    fGrp->Branch("particle", g_particle, "particle[32]/C");
    fGrp->Branch("origin_vol", g_ovol, "origin_vol[32]/C");
    fGrp->Branch("origin_proc", g_oproc, "origin_proc[32]/C");
    fGrp->Branch("edep", &g_edep);
    fGrp->Branch("edep_prompt", &g_edepPrompt);   // t_rel < 10 ns
    fGrp->Branch("tmin", &g_tmin);                 // earliest t_rel [ns]
    fGrp->Branch("nsteps", &g_n);

    fRun = new TTree("FlashRun", "source definition and normalisation");

    const double bandLo = -0.5 * kNBand * kBandW;
    for (int a = 0; a < 4; ++a) {
        hU[a]    = new TH1D(Form("hU_%d", a), "drift edep vs u;u [mm];eV", 44, -220, 220);
        hV[a]    = new TH1D(Form("hV_%d", a), "drift edep vs v;v [mm];eV", 44, -220, 220);
        hW[a]    = new TH1D(Form("hW_%d", a), "drift edep vs w;w [mm];eV", 50, 0, 50);
        hTlin[a] = new TH1D(Form("hTlin_%d", a), "drift edep vs t_rel;t_rel [ns];eV", 200, -5, 45);
        hTlog[a] = new TH1D(Form("hTlog_%d", a), "drift edep vs log10 t_rel;log10(t_rel/ns);eV", 105, -2, 8.5);
        hBandVq[a]  = new TH1D(Form("hBandVq_%d", a),  "v bands: sum q [e];v [mm]", kNBand, bandLo, -bandLo);
        hBandVq2[a] = new TH1D(Form("hBandVq2_%d", a), "v bands: sum q^2 [e^2];v [mm]", kNBand, bandLo, -bandLo);
        hBandVn[a]  = new TH1D(Form("hBandVn_%d", a),  "v bands: events q>0;v [mm]", kNBand, bandLo, -bandLo);
        hBandUq[a]  = new TH1D(Form("hBandUq_%d", a),  "u bands: sum q [e];u [mm]", kNBand, bandLo, -bandLo);
        hBandUq2[a] = new TH1D(Form("hBandUq2_%d", a), "u bands: sum q^2 [e^2];u [mm]", kNBand, bandLo, -bandLo);
        hBandUn[a]  = new TH1D(Form("hBandUn_%d", a),  "u bands: events q>0;u [mm]", kNBand, bandLo, -bandLo);
    }
#endif
}

void FlashScorer::Fill(const EventData& data) {
#ifdef USE_ROOT
    if (!fEvt) return;
    double e[5][4] = {};
    std::memset(b_driftT, 0, sizeof(b_driftT));
    struct G { double edep = 0, prompt = 0, tmin = 1e300; int n = 0; };
    std::map<std::tuple<int, int, std::string, std::string, std::string>, G> groups;
    std::array<std::vector<int>, 4> touchV, touchU;
    const double bandLo = -0.5 * kNBand * kBandW;
    bool any = false;

    for (const auto& h : data.hits) {
        if (h.time >= fConfig.flashTimeCut_ns) continue;
        const int d = DetIndex(h.detType);
        const int a = h.armID;
        if (d < 0 || a < 0 || a > 3 || h.edep <= 0) continue;
        any = true;
        const double tr = h.time - fTRef_ns;
        e[d][a] += h.edep;
        auto& g = groups[{a, d, h.particle, h.origin_vol, h.origin_proc}];
        g.edep += h.edep;
        if (tr < 10.0) g.prompt += h.edep;
        g.tmin = std::min(g.tmin, tr);
        ++g.n;
        if (d != 0) continue;
        // drift gas: time windows, profiles, bands
        int k = 0;
        while (k < kNTWin - 1 && tr >= kTWinHi[k]) ++k;
        b_driftT[a][k] += h.edep;
        hU[a]->Fill(h.u, h.edep);
        hV[a]->Fill(h.v, h.edep);
        hW[a]->Fill(h.w, h.edep);
        hTlin[a]->Fill(tr, h.edep);
        hTlog[a]->Fill(std::log10(std::max(tr, 1.001e-2)), h.edep);
        const int iv = static_cast<int>(std::floor((h.v - bandLo) / kBandW));
        const int iu = static_cast<int>(std::floor((h.u - bandLo) / kBandW));
        const double q = h.edep / kW_eV;
        if (iv >= 0 && iv < kNBand) { if (fQv[a][iv] == 0) touchV[a].push_back(iv); fQv[a][iv] += q; }
        if (iu >= 0 && iu < kNBand) { if (fQu[a][iu] == 0) touchU[a].push_back(iu); fQu[a][iu] += q; }
    }
    if (!any) return;

    for (int a = 0; a < 4; ++a) {
        for (int i : touchV[a]) {
            const double q = fQv[a][i];
            hBandVq[a]->AddBinContent(i + 1, q);
            hBandVq2[a]->AddBinContent(i + 1, q * q);
            hBandVn[a]->AddBinContent(i + 1, 1.0);
            fQv[a][i] = 0.0;
        }
        for (int i : touchU[a]) {
            const double q = fQu[a][i];
            hBandUq[a]->AddBinContent(i + 1, q);
            hBandUq2[a]->AddBinContent(i + 1, q * q);
            hBandUn[a]->AddBinContent(i + 1, 1.0);
            fQu[a][i] = 0.0;
        }
        b_drift[a] = e[0][a]; b_amp[a] = e[1][a]; b_sipm[a] = e[2][a];
        b_back[a]  = e[3][a]; b_liq[a] = e[4][a];
    }
    b_eventID = data.eventID;
    fEvt->Fill();

    for (const auto& [key, g] : groups) {
        g_eventID = data.eventID;
        g_arm = std::get<0>(key);
        g_det = std::get<1>(key);
        std::strncpy(g_particle, std::get<2>(key).c_str(), 31); g_particle[31] = '\0';
        std::strncpy(g_ovol,     std::get<3>(key).c_str(), 31); g_ovol[31] = '\0';
        std::strncpy(g_oproc,    std::get<4>(key).c_str(), 31); g_oproc[31] = '\0';
        g_edep = g.edep; g_edepPrompt = g.prompt; g_tmin = g.tmin; g_n = g.n;
        fGrp->Fill();
    }
#else
    (void)data;
#endif
}

void FlashScorer::Finish(long nEvents) {
#ifdef USE_ROOT
    if (!fRun) return;
    Long64_t n = nEvents;
    char particle[32] = {}, geom[16] = {}, target[16] = {}, gas[32] = {};
    std::strncpy(particle, fConfig.flashParticle.c_str(), 31);
    std::strncpy(geom, fConfig.flashGeom.c_str(), 15);
    std::strncpy(target, fConfig.noTarget ? "none" : (fConfig.disableAlCapsule ? "noAl" : "capsule"), 15);
    std::strncpy(gas, fConfig.gas.c_str(), 31);
    double E = fConfig.flashE_MeV, y0 = fConfig.flashY0_mm, hh = fConfig.flashHaloHalf_mm,
           hole = fConfig.flashHaloHole_mm, R = fConfig.flashIsoR_mm, tref = fTRef_ns,
           area = fArea_cm2, tcut = fConfig.flashTimeCut_ns, W = kW_eV;
    Long64_t seed = fConfig.seed;
    int prof = fConfig.flashProfileFile.empty() ? 0 : 1;
    fRun->Branch("nEvents", &n);
    fRun->Branch("particle", particle, "particle[32]/C");
    fRun->Branch("E_MeV", &E);
    fRun->Branch("geom", geom, "geom[16]/C");
    fRun->Branch("target", target, "target[16]/C");
    fRun->Branch("gas", gas, "gas[32]/C");
    fRun->Branch("y0_mm", &y0);
    fRun->Branch("halo_half_mm", &hh);
    fRun->Branch("halo_hole_mm", &hole);
    fRun->Branch("iso_R_mm", &R);
    fRun->Branch("area_cm2", &area);       // halo/iso: fluence per source particle = 1/area
    fRun->Branch("tref_ns", &tref);
    fRun->Branch("tcut_ns", &tcut);
    fRun->Branch("W_eV", &W);
    fRun->Branch("seed", &seed);
    fRun->Branch("profile_table", &prof);
    fRun->Fill();
#else
    (void)nEvents;
#endif
}
