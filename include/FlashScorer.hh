#pragma once
// FlashScorer.hh — in-run reduction for the gamma-flash response sources
// (--flash-source).  The step-level HitTree of a flash run would be enormous
// (a halo muon runs 36 cm along the drift gas: ~3600 steps), so each event is
// reduced in memory and written as:
//   FlashEvt    one row per event with any deposit: energy [eV] per arm in
//               drift gas, amp gas, SiPM wall, plastics (L+R), liquid; drift gas
//               split into six time windows of t_rel.
//   FlashGroup  one row per (event, arm, volume, particle, origin_vol,
//               origin_proc): summed edep, edep with t_rel < 10 ns, steps.
//   FlashRun    one row per worker: source, normalisation, events thrown.
//   histograms  per arm, drift gas, edep-weighted [eV]: u, v (1 cm), w (1 mm),
//               t_rel (linear and log); strip bands 1.56 mm in v (full u) and
//               in u (full v): Σq, Σq² over events, q in electrons (edep / W).
// t_rel = global time − tRef, tRef = time an unscattered photon from the
// source plane reaches the capsule height (y = 0) / the sphere centre.
// Deposits with global time ≥ flashTimeCut_ns are dropped.
// Hall phase space (flashGeom "ps"): tRef = 0 (the generator already starts
// each record at t_hall − h0/c), the time windows are 0-50, 50-200, 200-1000 ns,
// 1-10, 10-100 µs (window 0 also holds t < 0, window 5 is ≥ 100 µs), every
// histogram is filled with the record weight (particles per pulse) and FlashEvt
// carries the record labels (ps_*).  Band histograms then hold Σ w q, Σ w q²,
// the raw count of events with q > 0 (…n) and its weighted sum (…nw).  hUf/hVf
// are the u/v profiles of records that are not uncollided in-beam particles.

#include "SimConfig.hh"
#include "EventData.hh"
#include <array>
#include <vector>
#include <string>

#ifdef USE_ROOT
#include "Rtypes.h"
class TTree;
class TH1D;
#endif

class FlashScorer {
public:
    explicit FlashScorer(const SimConfig& cfg);
    void Book();                       // call with the output TFile as gDirectory
    void Fill(const EventData& data);
    void Finish(long nEvents);         // fills FlashRun (histograms/trees are written by the file)

    static constexpr int    kNBand   = 272;      // 1.56 mm bands over ±212.16 mm
    static constexpr double kBandW   = 1.56;     // mm
    static constexpr double kW_eV    = 26.0;     // W value for q in electrons
    static constexpr int    kNTWin   = 6;        // t_rel windows (ns): <10, <100, <1e3, <1e4, <1e6, <cut
    // Drift charge by distance d from the mesh (d = meshW − w) and by time
    // (t_rel < 1 µs, ≥ 1 µs): FlashEvt branch driftD[4][2][kNDz].  The
    // FlashGroup rows carry the coarse class dz (−1 amp gas; drift: 0 d < 0.5,
    // 1 0.5–6, 2 6–11, 3 11–16, 4 ≥ 16 mm) so the species split per gap exists.
    static constexpr int    kNDz     = 10;
    static constexpr double kDzEdge[kNDz] = {0.5, 1.0, 2.0, 3.6, 6.0, 11.0, 16.0, 20.0, 25.0, 1e9};
    static constexpr int    kNDzC    = 5;
    static constexpr double kDzCEdge[kNDzC] = {0.5, 6.0, 11.0, 16.0, 1e9};

private:
    const SimConfig& fConfig;
    double fTRef_ns = 0.0;
    double fArea_cm2 = 0.0;
    bool   fPS = false;
    double fTWinHi[kNTWin - 1] = {10.0, 100.0, 1e3, 1e4, 1e6};
#ifdef USE_ROOT
    TTree* fEvt = nullptr;
    TTree* fGrp = nullptr;
    TTree* fRun = nullptr;
    std::array<TH1D*, 4> hU{}, hV{}, hW{}, hTlin{}, hTlog{};
    std::array<TH1D*, 4> hBandVq{}, hBandVq2{}, hBandUq{}, hBandUq2{};
    std::array<TH1D*, 4> hBandVn{}, hBandUn{};   // events with q > 0 in the band
    std::array<TH1D*, 4> hBandVnw{}, hBandUnw{}; // same, weighted
    std::array<TH1D*, 4> hTfine{}, hUf{}, hVf{};

    // FlashEvt branches
    int    b_eventID = 0;
    double b_drift[4]{}, b_amp[4]{}, b_sipm[4]{}, b_back[4]{}, b_liq[4]{};
    double b_driftT[4][kNTWin]{};
    double b_driftD[4][2][kNDz]{};
    Long64_t b_psRec = -1;
    double b_psW = 1, b_psE = 0, b_psR = 0, b_psT = 0;
    int    b_psPdg = 0, b_psCC = -1, b_psFC = -1, b_psProc = -1, b_psSrc = -1, b_psFace = -1, b_psIB = 0;
    // FlashGroup branches
    int    g_eventID = 0, g_arm = 0, g_det = 0, g_n = 0, g_dz = -1;
    char   g_particle[32]{}, g_ovol[32]{}, g_oproc[32]{};
    double g_edep = 0, g_edepPrompt = 0, g_tmin = 0;
#endif
    // per-event band scratch
    std::array<std::vector<double>, 4> fQv, fQu;
};
