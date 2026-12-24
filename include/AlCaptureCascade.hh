#pragma once
// AlCaptureCascade.hh -- energy-conserving gamma cascade of 27Al(n,gamma)28Al (--al-cascade).
//
// Why: G4NeutronHP samples the tabulated lines as independent Poisson numbers and replaces every event with 0 or 1
// gamma by ONE gamma of the full Q value (G4NeutronHPCaptureFS, "One photon case: energy set to Q-value").  For Al
// (mean multiplicity 2.0) the 7.72 MeV gamma then comes out in 66 % of the captures instead of the measured 26.8 %,
// and it is accompanied by other gammas that do not exist (nTof_x17 rerun/ntof/pass2/pair_deficit/report.html).
//
// What: the primary gamma is drawn from the measured primaries (ENSDF/CapGam 27AL(N,G) E=THERMAL, read 2026-12-24), then the
// level it feeds decays through G4PhotonEvaporation.  Every other nuclide goes to the original HP model.
#include "G4HadronicInteraction.hh"

class AlCaptureCascade : public G4HadronicInteraction {
public:
    explicit AlCaptureCascade(G4HadronicInteraction* hp);
    G4HadFinalState* ApplyYourself(const G4HadProjectile& track, G4Nucleus& target) override;
    G4bool IsApplicable(const G4HadProjectile& t, G4Nucleus& n) override { return fHP->IsApplicable(t, n); }
    const std::pair<G4double, G4double> GetFatalEnergyCheckLevels() const override { return fHP->GetFatalEnergyCheckLevels(); }
    void BuildPhysicsTable(const G4ParticleDefinition& p) override { fHP->BuildPhysicsTable(p); }

    // Replace the HP model in the neutron nCapture process of this thread; returns the number replaced.
    static int Install();
    // Energy of the last primary gamma of this thread [MeV]; 0 if none since the last call (read once per capture).
    static double TakeLastPrimary();

private:
    G4HadronicInteraction* fHP;
};
