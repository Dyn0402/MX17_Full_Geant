#pragma once
// RoomScorer: lean scoring for the room study (--score).  One row per arm and time cluster (gap > 200 ns) with a deposit in the counters, with
// the capture (element, volume, place, time) or decay that made it; and a tally of every neutron end, unstable nuclide and slow-neutron fluence.
#include "SimConfig.hh"
#include "DetectorConstruction.hh"
#include "G4VUserActionInitialization.hh"
class RoomScorerInit : public G4VUserActionInitialization {
public:
    RoomScorerInit(const SimConfig& c, const DetectorConstruction* d) : fCfg(c), fDet(d) {}
    void Build() const override;
private:
    const SimConfig& fCfg; const DetectorConstruction* fDet;
};
