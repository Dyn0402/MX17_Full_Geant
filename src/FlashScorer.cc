// FlashScorer.cc — see FlashScorer.hh.

#include "FlashScorer.hh"

#include <algorithm>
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
    if (cfg.flashGeom == "ps") {
        fPS = true;
        fTRef_ns = 0.0;
        const double e[kNTWin - 1] = {50.0, 200.0, 1e3, 1e4, 1e5};
        std::copy(e, e + kNTWin - 1, fTWinHi);
    } else if (cfg.flashGeom == "iso") {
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
    fEvt->Branch("driftD", b_driftD, Form("driftD[4][2][%d]/D", kNDz));
    if (fPS) {
        fEvt->Branch("ps_rec", &b_psRec);
        fEvt->Branch("ps_w", &b_psW);
        fEvt->Branch("ps_pdg", &b_psPdg);
        fEvt->Branch("ps_E", &b_psE);
        fEvt->Branch("ps_r", &b_psR);
        fEvt->Branch("ps_t", &b_psT);
        fEvt->Branch("ps_cc", &b_psCC);
        fEvt->Branch("ps_fc", &b_psFC);
        fEvt->Branch("ps_proc", &b_psProc);
        fEvt->Branch("ps_src", &b_psSrc);
        fEvt->Branch("ps_face", &b_psFace);
        fEvt->Branch("ps_ib", &b_psIB);
    }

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
    fGrp->Branch("dz", &g_dz);                     // −1 amp/other; drift: class of distance from mesh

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
        hBandVnw[a] = new TH1D(Form("hBandVnw_%d", a), "v bands: weighted events q>0;v [mm]", kNBand, bandLo, -bandLo);
        hBandUnw[a] = new TH1D(Form("hBandUnw_%d", a), "u bands: weighted events q>0;u [mm]", kNBand, bandLo, -bandLo);
        hTfine[a] = new TH1D(Form("hTfine_%d", a), "drift edep vs t_rel, 10 ns;t_rel [ns];eV", 102, -20, 1000);
        hUf[a] = new TH1D(Form("hUf_%d", a), "drift edep vs u, not in-beam;u [mm];eV", 44, -220, 220);
        hVf[a] = new TH1D(Form("hVf_%d", a), "drift edep vs v, not in-beam;v [mm];eV", 44, -220, 220);
    }
#endif
}

void FlashScorer::Fill(const EventData& data) {
#ifdef USE_ROOT
    if (!fEvt) return;
    double e[5][4] = {};
    std::memset(b_driftT, 0, sizeof(b_driftT));
    std::memset(b_driftD, 0, sizeof(b_driftD));
    struct G { double edep = 0, prompt = 0, tmin = 1e300; int n = 0; };
    std::map<std::tuple<int, int, std::string, std::string, std::string, int>, G> groups;
    std::array<std::vector<int>, 4> touchV, touchU;
    const double bandLo = -0.5 * kNBand * kBandW;
    bool any = false;
    const double w = fPS ? data.ps.w : 1.0;
    const bool field = !(fPS && data.ps.ib);

    for (const auto& h : data.hits) {
        if (h.time >= fConfig.flashTimeCut_ns) continue;
        const int d = DetIndex(h.detType);
        const int a = h.armID;
        if (d < 0 || a < 0 || a > 3 || h.edep <= 0) continue;
        any = true;
        const double tr = h.time - fTRef_ns;
        e[d][a] += h.edep;
        int dzc = -1, dzb = -1;
        if (d == 0 && fConfig.meshW_mm > 0) {
            const double dm = fConfig.meshW_mm - h.w;
            dzb = 0; while (dzb < kNDz - 1 && dm >= kDzEdge[dzb]) ++dzb;
            dzc = 0; while (dzc < kNDzC - 1 && dm >= kDzCEdge[dzc]) ++dzc;
        }
        auto& g = groups[{a, d, h.particle, h.origin_vol, h.origin_proc, dzc}];
        g.edep += h.edep;
        if (tr < 10.0) g.prompt += h.edep;
        g.tmin = std::min(g.tmin, tr);
        ++g.n;
        if (d != 0) continue;
        // drift gas: time windows, profiles, bands
        int k = 0;
        while (k < kNTWin - 1 && tr >= fTWinHi[k]) ++k;
        b_driftT[a][k] += h.edep;
        if (dzb >= 0) b_driftD[a][tr < 1000.0 ? 0 : 1][dzb] += h.edep;
        const double we = w * h.edep;
        hU[a]->Fill(h.u, we);
        hV[a]->Fill(h.v, we);
        if (field) { hUf[a]->Fill(h.u, we); hVf[a]->Fill(h.v, we); }
        hW[a]->Fill(h.w, we);
        hTlin[a]->Fill(tr, we);
        hTfine[a]->Fill(tr, we);
        hTlog[a]->Fill(std::log10(std::max(tr, 1.001e-2)), we);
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
            hBandVq[a]->AddBinContent(i + 1, w * q);
            hBandVq2[a]->AddBinContent(i + 1, w * q * q);
            hBandVn[a]->AddBinContent(i + 1, 1.0);
            hBandVnw[a]->AddBinContent(i + 1, w);
            fQv[a][i] = 0.0;
        }
        for (int i : touchU[a]) {
            const double q = fQu[a][i];
            hBandUq[a]->AddBinContent(i + 1, w * q);
            hBandUq2[a]->AddBinContent(i + 1, w * q * q);
            hBandUn[a]->AddBinContent(i + 1, 1.0);
            hBandUnw[a]->AddBinContent(i + 1, w);
            fQu[a][i] = 0.0;
        }
        b_drift[a] = e[0][a]; b_amp[a] = e[1][a]; b_sipm[a] = e[2][a];
        b_back[a]  = e[3][a]; b_liq[a] = e[4][a];
    }
    b_eventID = data.eventID;
    if (fPS) {
        b_psRec = data.ps.rec; b_psW = data.ps.w; b_psPdg = data.ps.pdg; b_psE = data.ps.E_MeV;
        b_psR = data.ps.r_cm; b_psT = data.ps.t_ns; b_psCC = data.ps.cc; b_psFC = data.ps.fc;
        b_psProc = data.ps.cproc; b_psSrc = data.ps.src; b_psFace = data.ps.face; b_psIB = data.ps.ib;
    }
    fEvt->Fill();

    for (const auto& [key, g] : groups) {
        g_eventID = data.eventID;
        g_arm = std::get<0>(key);
        g_det = std::get<1>(key);
        std::strncpy(g_particle, std::get<2>(key).c_str(), 31); g_particle[31] = '\0';
        std::strncpy(g_ovol,     std::get<3>(key).c_str(), 31); g_ovol[31] = '\0';
        std::strncpy(g_oproc,    std::get<4>(key).c_str(), 31); g_oproc[31] = '\0';
        g_dz = std::get<5>(key);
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
    char psfile[256] = {};
    std::strncpy(psfile, fConfig.flashPSFile.c_str(), 255);
    Long64_t psFirst = fConfig.flashPSFirst, psLast = fConfig.flashPSLast;
    double psH0 = fConfig.flashPSH0_cm;
    double twin[kNTWin - 1];
    std::copy(fTWinHi, fTWinHi + kNTWin - 1, twin);
    fRun->Branch("ps_file", psfile, "ps_file[256]/C");
    fRun->Branch("ps_first", &psFirst);
    fRun->Branch("ps_last", &psLast);
    fRun->Branch("ps_h0_cm", &psH0);
    fRun->Branch("twin_hi_ns", twin, Form("twin_hi_ns[%d]/D", kNTWin - 1));
    fRun->Fill();
#else
    (void)nEvents;
#endif
}
