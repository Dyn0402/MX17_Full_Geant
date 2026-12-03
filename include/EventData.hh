#pragma once
// EventData.hh — per-event data container shared between generator, stepping, and output

#include "HitData.hh"
#include "G4VUserEventInformation.hh"
#include <string>
#include <vector>

// Hall phase-space record behind a --flash-ps event (labels from the hall model).
struct PsInfo {
    long   rec   = -1;     // record index in the file
    double w     = 1.0;    // particles per 8.5e12-proton pulse (FLUKA-dump norm)
    int    pdg   = 0;
    double E_MeV = 0.0;
    double r_cm  = 0.0;    // entry radius about the beam axis
    double t_ns  = 0.0;    // start time (0 = prompt photon at y = 0)
    int    cc = -1, fc = -1, cproc = -1, src = -1;   // creation / first-interaction class, process, source type
    int    face  = -1;     // 0 bottom, 1 top, 2 side
    int    ib    = 0;      // 1 = uncollided in-beam source particle
};

// Carried on the G4Event so generator → EventAction communication is MT-safe.
// (Raw pointers between user actions are fragile in Geant4 MT.)
struct EventTypeInfo : public G4VUserEventInformation {
    int    event_type    = 0;    // 0=X17, 1=IPC, -1=single, 2=neutron, 3=gamma-source
    double inv_mass_MeV  = 0.0;  // m_X17 or sampled Mee (modes 0/1); Eγ [MeV] (mode 3)
    double neutron_E_eV  = 0.0;  // primary neutron energy (mode 2)
    long   n_thrown      = 1;    // generator attempts for this event (ILL beam:
                                 // rays thrown at the aperture per accepted ray)
    PsInfo ps;                   // --flash-ps record (event_type 5, geom ps)
    void Print() const override {}
};

struct PairKinematics {
    // Vertex (production point in He-3 gas) [mm]
    double vx = 0.0, vy = 0.0, vz = 0.0;
    // e- truth
    double em_ke  = 0.0;  // kinetic energy [MeV]
    double em_px  = 0.0, em_py = 0.0, em_pz = 0.0;  // momentum unit vector
    // e+ truth
    double ep_ke  = 0.0;
    double ep_px  = 0.0, ep_py = 0.0, ep_pz = 0.0;
    double openingAngle_deg = 0.0;
    double inv_mass_MeV = 0.0;  // pair invariant mass: m_X17 for signal, Mee for IPC [MeV]
};

// External γ→e⁺e⁻ conversion (pair production) truth, recorded at each `conv`
// vertex during transport.  The dominant background to the X17/IPC signal is
// the ²⁷Al(n,γ) 7.72 MeV capture γ converting in the Al capsule; this captures
// its (and every other conversion's) birth kinematics for the opening-angle
// analysis.  One entry per conversion; multiple per event are possible.
struct ConvPair {
    double gamma_E = 0.0;                 // γ energy at conversion [MeV]
    double vx = 0.0, vy = 0.0, vz = 0.0;  // conversion vertex [mm]
    char   conv_vol[32] = {0};            // logical volume of the conversion
    double em_ke = 0.0, em_px = 0.0, em_py = 0.0, em_pz = 0.0;  // e- birth truth
    double ep_ke = 0.0, ep_px = 0.0, ep_py = 0.0, ep_pz = 0.0;  // e+ birth truth
    double openingAngle_deg = 0.0;        // truth e+e- opening angle
    int    gamma_trackID = 0;             // converting γ trackID; HitTree hits of
                                          // the daughters have parentID==this
                                          // (split e-/e+ by the `particle` field)
};

struct EventData {
    int              eventID    = -1;
    int              event_type = 0;  // 0=X17, 1=IPC, -1=single, 2=neutron, 3=gamma-source
    PairKinematics   kin;
    std::vector<HitData> hits;
    std::vector<ConvPair> convPairs;   // γ→e+e- conversions this event (neutron mode)

    // Neutron mode (event_type = 2): primary energy + terminal interaction.
    // capture_proc: "nCapture" = radiative; "neutronInelastic" = (n,p) etc.
    double      neutron_E_eV = 0.0;
    long        n_thrown = 1;                      // see EventTypeInfo
    std::string first_vol;                         // primary neutron's first non-
    std::string first_proc;                        // transport interaction (V1, budget)
    double      first_x = 0.0, first_y = 0.0, first_z = 0.0;   // its position [mm]
    std::string capture_vol;                       // empty = escaped world
    std::string capture_proc;
    double      cap_x = 0.0, cap_y = 0.0, cap_z = 0.0;   // position [mm]
    PsInfo      ps;                                 // --flash-ps record
    double      weight = 1.0;                       // track weight at terminal
                                                    // interaction (1/factor if
                                                    // biased; 1.0 analog)

    void Reset() {
        eventID    = -1;
        event_type = 0;
        kin        = {};
        hits.clear();
        convPairs.clear();
        neutron_E_eV = 0.0;
        n_thrown = 1;
        first_vol.clear();
        first_proc.clear();
        first_x = first_y = first_z = 0.0;
        capture_vol.clear();
        capture_proc.clear();
        cap_x = cap_y = cap_z = 0.0;
        weight = 1.0;
        ps = PsInfo{};
    }
};
