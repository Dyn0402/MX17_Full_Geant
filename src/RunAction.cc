// RunAction.cc
// Per-worker-thread ROOT output:
//   HitTree  — one entry per hit in a sensitive volume
//   EventTree — one entry per event (generated pair kinematics)
// Merge files with: hadd merged.root x17_output_t*.root

#include "RunAction.hh"
#include "G4Run.hh"
#include "G4Threading.hh"
#include "G4SystemOfUnits.hh"

#include <iostream>
#include <iomanip>
#include <sstream>
#include <cstdio>
#include <vector>

#ifdef USE_ROOT
#include "TFile.h"
#include "TTree.h"
#endif

struct RunAction::Impl {
#ifdef USE_ROOT
    TFile* rootFile  = nullptr;
    TTree* hitTree   = nullptr;
    TTree* evtTree   = nullptr;
    TTree* convTree  = nullptr;

    // HitTree branches
    Int_t    h_eventID, h_trackID, h_parentID, h_armID;
    Char_t   h_detType[32], h_particle[32];
    Double_t h_u, h_v, h_w;
    Double_t h_edep, h_evis, h_ke, h_time;
    Double_t h_gx, h_gy, h_gz;
    Double_t h_px, h_py, h_pz;
    Char_t   h_origin_vol[32];              // birth volume of the track
    Char_t   h_origin_proc[32];             // creator process
    Double_t h_origin_ke;                   // KE at creation [MeV]
    Double_t h_ox, h_oy, h_oz;              // creation point [mm]

    // EventTree branches
    Int_t    e_eventID;
    Int_t    e_event_type;                  // 0=X17, 1=IPC, -1=single, 2=neutron, 3=gamma
    Double_t e_vtx_x, e_vtx_y, e_vtx_z;   // production vertex [mm]
    Double_t e_inv_mass;                    // pair invariant mass [MeV]: m_X17 or Mee; Eγ (mode 3)
    Double_t e_em_ke, e_ep_ke;
    Double_t e_em_px, e_em_py, e_em_pz;
    Double_t e_ep_px, e_ep_py, e_ep_pz;
    Double_t e_openingAngle;
    // Neutron mode (event_type = 2)
    Double_t e_neutron_E_eV;                // primary neutron energy [eV]
    Char_t   e_capture_vol[32];             // volume of terminal interaction ("" = escaped)
    Char_t   e_capture_proc[32];            // "nCapture" | "neutronInelastic" | ...
    Double_t e_cap_x, e_cap_y, e_cap_z;     // interaction position [mm]
    Double_t e_weight;                       // track weight at interaction (bias)
    Long64_t e_n_thrown;                     // generator attempts (ILL beam acceptance)
    Char_t   e_first_vol[32];                // primary's first interaction: volume
    Char_t   e_first_proc[32];               // ... and process
    Double_t e_first_x, e_first_y, e_first_z; // ... and position [mm]
    Double_t e_prod_x, e_prod_y, e_prod_z;    // X17 production vertex [mm] (--x17-tau; 0 for other events)
    Double_t e_x17_ell;                       // X17 laboratory decay length [mm]

    // ConvPairTree branches — one entry per γ→e⁺e⁻ conversion (neutron mode).
    // The Al(n,γ) 7.72 MeV capture-γ pair-production background to X17/IPC.
    Int_t    c_eventID;
    Double_t c_weight;                       // event weight (bias); copied from EventData
    Double_t c_neutron_E_eV;                 // primary neutron energy [eV]
    Char_t   c_capture_vol[32];              // primary neutron's terminal volume
    Double_t c_gamma_E;                      // converting γ energy [MeV]
    Char_t   c_conv_vol[32];                 // volume of the conversion
    Double_t c_vx, c_vy, c_vz;               // conversion vertex [mm]
    Double_t c_em_ke, c_em_px, c_em_py, c_em_pz;
    Double_t c_ep_ke, c_ep_px, c_ep_py, c_ep_pz;
    Double_t c_openingAngle;                 // truth e+e- opening angle [deg]
    Int_t    c_gamma_trackID;                // converting γ trackID (HitTree join)

    // LayerTree (TAU3, --layers): one entry per event
    TTree* layTree = nullptr;
    Int_t  l_eventID;
    std::vector<double> l_layE;                       // energy per layer [keV]
    std::vector<int>    r_tid, r_pdg, r_vol, r_layer, r_proc;
    std::vector<double> r_x, r_y, r_z, r_ke, r_dx, r_dy, r_dz, r_w;
    std::vector<double> r_arm;                        // 4 per root [MeV]
    std::vector<double> r_lay;                        // layerN per root [keV]
#else
    std::ofstream hitFile;
    std::ofstream evtFile;
#endif
};

RunAction::RunAction(const SimConfig& cfg, bool isMaster)
    : G4UserRunAction(), fConfig(cfg), fIsMaster(isMaster),
      fImpl(std::make_unique<Impl>()) {}

RunAction::~RunAction() = default;

// ─────────────────────────────────────────────────────────────────────────────
void RunAction::BeginOfRunAction(const G4Run*) {
    fTotalEvents = fTotalHits = 0;
    if (fIsMaster) return;

    std::ostringstream ss;
    ss << fConfig.outFile;
    int tid = G4Threading::G4GetThreadId();
    if (tid >= 0) ss << "_t" << tid;

#ifdef USE_ROOT
    std::string fname = ss.str() + ".root";
    // Delete any existing file first — ROOT's RECREATE may not truncate properly
    // over EOS FUSE or other networked filesystems, causing stale cycles to persist.
    std::remove(fname.c_str());
    fImpl->rootFile = TFile::Open(fname.c_str(), "RECREATE");
    if (!fImpl->rootFile || fImpl->rootFile->IsZombie()) {
        G4cerr << "ERROR: Cannot open ROOT file " << fname << G4endl;
        return;
    }

    // ── HitTree ───────────────────────────────────────────
    fImpl->hitTree = new TTree("HitTree", "Per-hit data");
    fImpl->hitTree->Branch("eventID",  &fImpl->h_eventID);
    fImpl->hitTree->Branch("trackID",  &fImpl->h_trackID);
    fImpl->hitTree->Branch("parentID", &fImpl->h_parentID);
    fImpl->hitTree->Branch("armID",    &fImpl->h_armID);
    fImpl->hitTree->Branch("detType",  fImpl->h_detType,  "detType[32]/C");
    fImpl->hitTree->Branch("particle", fImpl->h_particle, "particle[32]/C");
    fImpl->hitTree->Branch("u",        &fImpl->h_u);
    fImpl->hitTree->Branch("v",        &fImpl->h_v);
    fImpl->hitTree->Branch("w",        &fImpl->h_w);
    fImpl->hitTree->Branch("edep",     &fImpl->h_edep);
    fImpl->hitTree->Branch("evis",     &fImpl->h_evis);     // eV, Birks (0 in the gas)
    fImpl->hitTree->Branch("ke",       &fImpl->h_ke);
    fImpl->hitTree->Branch("time",     &fImpl->h_time);
    fImpl->hitTree->Branch("gx",       &fImpl->h_gx);
    fImpl->hitTree->Branch("gy",       &fImpl->h_gy);
    fImpl->hitTree->Branch("gz",       &fImpl->h_gz);
    fImpl->hitTree->Branch("origin_vol",  fImpl->h_origin_vol,  "origin_vol[32]/C");
    fImpl->hitTree->Branch("origin_proc", fImpl->h_origin_proc, "origin_proc[32]/C");
    fImpl->hitTree->Branch("origin_ke",   &fImpl->h_origin_ke);
    fImpl->hitTree->Branch("ox",       &fImpl->h_ox);
    fImpl->hitTree->Branch("oy",       &fImpl->h_oy);
    fImpl->hitTree->Branch("oz",       &fImpl->h_oz);
    fImpl->hitTree->Branch("px",       &fImpl->h_px);
    fImpl->hitTree->Branch("py",       &fImpl->h_py);
    fImpl->hitTree->Branch("pz",       &fImpl->h_pz);

    // ── EventTree ─────────────────────────────────────────
    fImpl->evtTree = new TTree("EventTree", "Per-event generated kinematics");
    fImpl->evtTree->Branch("eventID",      &fImpl->e_eventID);
    fImpl->evtTree->Branch("event_type",   &fImpl->e_event_type); // 0=X17, 1=IPC, -1=single
    fImpl->evtTree->Branch("vtx_x",        &fImpl->e_vtx_x);      // mm
    fImpl->evtTree->Branch("vtx_y",        &fImpl->e_vtx_y);
    fImpl->evtTree->Branch("vtx_z",        &fImpl->e_vtx_z);
    fImpl->evtTree->Branch("inv_mass",     &fImpl->e_inv_mass);    // MeV
    fImpl->evtTree->Branch("em_ke",        &fImpl->e_em_ke);
    fImpl->evtTree->Branch("ep_ke",        &fImpl->e_ep_ke);
    fImpl->evtTree->Branch("em_px",        &fImpl->e_em_px);
    fImpl->evtTree->Branch("em_py",        &fImpl->e_em_py);
    fImpl->evtTree->Branch("em_pz",        &fImpl->e_em_pz);
    fImpl->evtTree->Branch("ep_px",        &fImpl->e_ep_px);
    fImpl->evtTree->Branch("ep_py",        &fImpl->e_ep_py);
    fImpl->evtTree->Branch("ep_pz",        &fImpl->e_ep_pz);
    fImpl->evtTree->Branch("openingAngle", &fImpl->e_openingAngle);
    fImpl->evtTree->Branch("neutron_E_eV", &fImpl->e_neutron_E_eV);
    fImpl->evtTree->Branch("capture_vol",  fImpl->e_capture_vol,  "capture_vol[32]/C");
    fImpl->evtTree->Branch("capture_proc", fImpl->e_capture_proc, "capture_proc[32]/C");
    fImpl->evtTree->Branch("cap_x",        &fImpl->e_cap_x);     // mm
    fImpl->evtTree->Branch("cap_y",        &fImpl->e_cap_y);
    fImpl->evtTree->Branch("cap_z",        &fImpl->e_cap_z);
    fImpl->evtTree->Branch("weight",       &fImpl->e_weight);    // bias weight
    fImpl->evtTree->Branch("n_thrown",     &fImpl->e_n_thrown);  // ILL: rays thrown per event
    fImpl->evtTree->Branch("first_vol",    fImpl->e_first_vol,  "first_vol[32]/C");
    fImpl->evtTree->Branch("first_proc",   fImpl->e_first_proc, "first_proc[32]/C");
    fImpl->evtTree->Branch("first_x",      &fImpl->e_first_x);
    fImpl->evtTree->Branch("first_y",      &fImpl->e_first_y);
    fImpl->evtTree->Branch("first_z",      &fImpl->e_first_z);
    fImpl->evtTree->Branch("prod_x",       &fImpl->e_prod_x);    // X17 production vertex [mm]
    fImpl->evtTree->Branch("prod_y",       &fImpl->e_prod_y);
    fImpl->evtTree->Branch("prod_z",       &fImpl->e_prod_z);
    fImpl->evtTree->Branch("x17_ell_mm",   &fImpl->e_x17_ell);   // X17 decay length [mm]

    // ── ConvPairTree ──────────────────────────────────────
    fImpl->convTree = new TTree("ConvPairTree", "Per-conversion e+e- truth");
    fImpl->convTree->Branch("eventID",      &fImpl->c_eventID);
    fImpl->convTree->Branch("weight",       &fImpl->c_weight);
    fImpl->convTree->Branch("neutron_E_eV", &fImpl->c_neutron_E_eV);
    fImpl->convTree->Branch("capture_vol",  fImpl->c_capture_vol,  "capture_vol[32]/C");
    fImpl->convTree->Branch("gamma_E",      &fImpl->c_gamma_E);    // MeV
    fImpl->convTree->Branch("conv_vol",     fImpl->c_conv_vol,     "conv_vol[32]/C");
    fImpl->convTree->Branch("vx",           &fImpl->c_vx);         // mm
    fImpl->convTree->Branch("vy",           &fImpl->c_vy);
    fImpl->convTree->Branch("vz",           &fImpl->c_vz);
    fImpl->convTree->Branch("em_ke",        &fImpl->c_em_ke);
    fImpl->convTree->Branch("em_px",        &fImpl->c_em_px);
    fImpl->convTree->Branch("em_py",        &fImpl->c_em_py);
    fImpl->convTree->Branch("em_pz",        &fImpl->c_em_pz);
    fImpl->convTree->Branch("ep_ke",        &fImpl->c_ep_ke);
    fImpl->convTree->Branch("ep_px",        &fImpl->c_ep_px);
    fImpl->convTree->Branch("ep_py",        &fImpl->c_ep_py);
    fImpl->convTree->Branch("ep_pz",        &fImpl->c_ep_pz);
    fImpl->convTree->Branch("openingAngle", &fImpl->c_openingAngle);
    fImpl->convTree->Branch("gamma_trackID", &fImpl->c_gamma_trackID);

    if (fConfig.LayerTruth()) {   // TAU3 (layers or the end cap), R20 (--conv-bias, --layer-truth)
        auto* L = fImpl.get();
        L->layTree = new TTree("LayerTree", "TAU3: per-event layer energies and root leptons");
        L->layTree->Branch("eventID", &L->l_eventID);
        L->layTree->Branch("lay_e",   &L->l_layE);
        L->layTree->Branch("r_tid",   &L->r_tid);
        L->layTree->Branch("r_pdg",   &L->r_pdg);
        L->layTree->Branch("r_vol",   &L->r_vol);
        L->layTree->Branch("r_layer", &L->r_layer);
        L->layTree->Branch("r_proc",  &L->r_proc);
        L->layTree->Branch("r_x",     &L->r_x);
        L->layTree->Branch("r_y",     &L->r_y);
        L->layTree->Branch("r_z",     &L->r_z);
        L->layTree->Branch("r_ke",    &L->r_ke);
        L->layTree->Branch("r_dx",    &L->r_dx);
        L->layTree->Branch("r_dy",    &L->r_dy);
        L->layTree->Branch("r_dz",    &L->r_dz);
        L->layTree->Branch("r_w",     &L->r_w);
        L->layTree->Branch("r_arm",   &L->r_arm);
        L->layTree->Branch("r_lay",   &L->r_lay);
    }

    G4cout << "RunAction: Opened " << fname << G4endl;

#else
    fImpl->hitFile.open(ss.str() + "_hits.csv");
    fImpl->hitFile << "eventID,trackID,parentID,armID,detType,particle,"
                      "u_mm,v_mm,w_mm,edep_eV,ke_MeV,time_ns,"
                      "gx_mm,gy_mm,gz_mm,px,py,pz\n";

    fImpl->evtFile.open(ss.str() + "_events.csv");
    fImpl->evtFile << "eventID,event_type,vtx_x_mm,vtx_y_mm,vtx_z_mm,inv_mass_MeV,"
                      "em_ke_MeV,ep_ke_MeV,"
                      "em_px,em_py,em_pz,ep_px,ep_py,ep_pz,openingAngle_deg\n";

    G4cout << "RunAction: Writing " << ss.str() << "_hits.csv + _events.csv" << G4endl;
#endif
}

// ─────────────────────────────────────────────────────────────────────────────
void RunAction::EndOfRunAction(const G4Run* run) {
    if (!fIsMaster) {
#ifdef USE_ROOT
        if (fImpl->rootFile) {
            fImpl->rootFile->Write();
            fImpl->rootFile->Close();
            delete fImpl->rootFile;
            fImpl->rootFile = nullptr;
        }
#else
        fImpl->hitFile.close();
        fImpl->evtFile.close();
#endif
    }

    // Worker threads print their own per-thread summary.
    // Master prints the G4Run total (which aggregates across all workers in MT).
    if (!fIsMaster) {
#ifdef USE_ROOT
        if (fTotalEvents > 0)
            G4cout << "G4WT" << G4Threading::G4GetThreadId()
                   << " > Wrote " << fTotalEvents << " events, "
                   << fTotalHits  << " hits"
                   << "  (<hits/event>=" << G4double(fTotalHits)/G4double(fTotalEvents) << ")\n";
#endif
    }

    if (fIsMaster || !G4Threading::IsMultithreadedApplication()) {
        G4int nev = run->GetNumberOfEvent();
        G4cout << "\n========= Run Summary =========\n";
        G4cout << "  Events : " << nev << "\n";
        G4cout << "================================\n";
    }
}

// ─────────────────────────────────────────────────────────────────────────────
void RunAction::RecordEvent(const EventData& data) {
    ++fTotalEvents;
    fTotalHits += static_cast<long>(data.hits.size());

#ifdef USE_ROOT
    if (!fImpl->evtTree) return;

    // EventTree
    fImpl->e_eventID      = data.eventID;
    fImpl->e_event_type   = data.event_type;
    fImpl->e_vtx_x        = data.kin.vx;
    fImpl->e_vtx_y        = data.kin.vy;
    fImpl->e_vtx_z        = data.kin.vz;
    fImpl->e_inv_mass     = data.kin.inv_mass_MeV;
    fImpl->e_em_ke        = data.kin.em_ke;
    fImpl->e_ep_ke        = data.kin.ep_ke;
    fImpl->e_em_px        = data.kin.em_px; fImpl->e_em_py = data.kin.em_py; fImpl->e_em_pz = data.kin.em_pz;
    fImpl->e_ep_px        = data.kin.ep_px; fImpl->e_ep_py = data.kin.ep_py; fImpl->e_ep_pz = data.kin.ep_pz;
    fImpl->e_openingAngle = data.kin.openingAngle_deg;
    fImpl->e_neutron_E_eV = data.neutron_E_eV;
    std::strncpy(fImpl->e_capture_vol, data.capture_vol.c_str(), 31);
    fImpl->e_capture_vol[31] = '\0';
    std::strncpy(fImpl->e_capture_proc, data.capture_proc.c_str(), 31);
    fImpl->e_capture_proc[31] = '\0';
    fImpl->e_cap_x = data.cap_x;
    fImpl->e_cap_y = data.cap_y;
    fImpl->e_cap_z = data.cap_z;
    fImpl->e_weight = data.weight;
    fImpl->e_n_thrown = data.n_thrown;
    std::strncpy(fImpl->e_first_vol, data.first_vol.c_str(), 31);
    fImpl->e_first_vol[31] = '\0';
    std::strncpy(fImpl->e_first_proc, data.first_proc.c_str(), 31);
    fImpl->e_first_proc[31] = '\0';
    fImpl->e_first_x = data.first_x; fImpl->e_first_y = data.first_y; fImpl->e_first_z = data.first_z;
    fImpl->e_prod_x = data.prod_x; fImpl->e_prod_y = data.prod_y; fImpl->e_prod_z = data.prod_z;
    fImpl->e_x17_ell = data.x17_ell_mm;
    fImpl->evtTree->Fill();

    // HitTree
    for (const auto& h : data.hits) {
        fImpl->h_eventID  = h.eventID;
        fImpl->h_trackID  = h.trackID;
        fImpl->h_parentID = h.parentID;
        fImpl->h_armID    = h.armID;
        std::strncpy(fImpl->h_detType,  h.detType,  31); fImpl->h_detType[31]  = '\0';
        std::strncpy(fImpl->h_particle, h.particle, 31); fImpl->h_particle[31] = '\0';
        fImpl->h_u    = h.u;   fImpl->h_v = h.v;   fImpl->h_w = h.w;
        fImpl->h_edep = h.edep;
        fImpl->h_evis = h.evis;
        fImpl->h_ke   = h.ke;
        fImpl->h_time = h.time;
        fImpl->h_gx   = h.gx; fImpl->h_gy = h.gy; fImpl->h_gz = h.gz;
        fImpl->h_px   = h.px; fImpl->h_py = h.py; fImpl->h_pz = h.pz;
        std::strncpy(fImpl->h_origin_vol,  h.origin_vol,  31); fImpl->h_origin_vol[31]  = '\0';
        std::strncpy(fImpl->h_origin_proc, h.origin_proc, 31); fImpl->h_origin_proc[31] = '\0';
        fImpl->h_origin_ke = h.origin_ke;
        fImpl->h_ox = h.ox; fImpl->h_oy = h.oy; fImpl->h_oz = h.oz;
        fImpl->hitTree->Fill();
    }

    // ConvPairTree — one entry per γ→e+e- conversion this event
    if (fImpl->convTree) {
        for (const auto& c : data.convPairs) {
            fImpl->c_eventID      = data.eventID;
            fImpl->c_weight       = fConfig.convBias.empty() ? data.weight : c.w;
            fImpl->c_neutron_E_eV = data.neutron_E_eV;
            std::strncpy(fImpl->c_capture_vol, data.capture_vol.c_str(), 31);
            fImpl->c_capture_vol[31] = '\0';
            fImpl->c_gamma_E      = c.gamma_E;
            std::strncpy(fImpl->c_conv_vol, c.conv_vol, 31);
            fImpl->c_conv_vol[31] = '\0';
            fImpl->c_vx = c.vx; fImpl->c_vy = c.vy; fImpl->c_vz = c.vz;
            fImpl->c_em_ke = c.em_ke;
            fImpl->c_em_px = c.em_px; fImpl->c_em_py = c.em_py; fImpl->c_em_pz = c.em_pz;
            fImpl->c_ep_ke = c.ep_ke;
            fImpl->c_ep_px = c.ep_px; fImpl->c_ep_py = c.ep_py; fImpl->c_ep_pz = c.ep_pz;
            fImpl->c_openingAngle = c.openingAngle_deg;
            fImpl->c_gamma_trackID = c.gamma_trackID;
            fImpl->convTree->Fill();
        }
    }

    if (fImpl->layTree) {   // TAU3: roots with any energy in a layer or an arm's scintillators
        auto* L = fImpl.get();
        L->l_eventID = data.eventID;
        L->l_layE = data.layE;
        for (auto* v : {&L->r_tid, &L->r_pdg, &L->r_vol, &L->r_layer, &L->r_proc}) v->clear();
        for (auto* v : {&L->r_x, &L->r_y, &L->r_z, &L->r_ke, &L->r_dx, &L->r_dy, &L->r_dz, &L->r_w, &L->r_arm, &L->r_lay})
            v->clear();
        for (const auto& [tid, r] : data.roots) {
            double tot = r.arm[0] + r.arm[1] + r.arm[2] + r.arm[3];
            for (double e : r.lay) tot += e;
            if (tot <= 0) continue;
            L->r_tid.push_back(tid); L->r_pdg.push_back(r.pdg); L->r_vol.push_back(r.vol);
            L->r_layer.push_back(r.layer); L->r_proc.push_back(r.proc);
            L->r_x.push_back(r.x); L->r_y.push_back(r.y); L->r_z.push_back(r.z); L->r_ke.push_back(r.ke);
            L->r_dx.push_back(r.dx); L->r_dy.push_back(r.dy); L->r_dz.push_back(r.dz); L->r_w.push_back(r.w);
            for (double e : r.arm) L->r_arm.push_back(e);
            for (double e : r.lay) L->r_lay.push_back(e);
        }
        L->layTree->Fill();
    }

#else
    fImpl->evtFile << data.eventID << "," << data.event_type << ","
                   << data.kin.vx << "," << data.kin.vy << "," << data.kin.vz << ","
                   << data.kin.inv_mass_MeV << ","
                   << data.kin.em_ke << "," << data.kin.ep_ke << ","
                   << data.kin.em_px << "," << data.kin.em_py << "," << data.kin.em_pz << ","
                   << data.kin.ep_px << "," << data.kin.ep_py << "," << data.kin.ep_pz << ","
                   << data.kin.openingAngle_deg << "\n";

    for (const auto& h : data.hits) {
        fImpl->hitFile << h.eventID  << "," << h.trackID  << "," << h.parentID << ","
                       << h.armID    << "," << h.detType  << "," << h.particle  << ","
                       << h.u        << "," << h.v        << "," << h.w         << ","
                       << h.edep     << "," << h.ke       << "," << h.time      << ","
                       << h.gx       << "," << h.gy       << "," << h.gz        << ","
                       << h.px       << "," << h.py       << "," << h.pz        << "\n";
    }
#endif
}
