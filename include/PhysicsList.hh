#pragma once
// PhysicsList.hh
// Physics list for Micromegas simulation.
// Uses FTFP_BERT as hadronic base + G4EmStandardPhysics_option4 for EM
// (option4 = best EM, required for accurate low-energy electron/photon ionization)
// + G4RadioactiveDecay + G4StepLimiterPhysics

#include "G4VModularPhysicsList.hh"

class PhysicsList : public G4VModularPhysicsList {
public:
    // biasNCaptureFactor > 1 wraps the neutron nCapture process for occurrence
    // biasing (the region-scoped operator is attached to the gas in
    // DetectorConstruction::ConstructSDandField).
    // gammaCut_um overrides the gamma production-cut set in SetCuts (default 100 um).
    // thermalScattering registers G4ThermalNeutrons (S(α,β) for solids).
    // biasGammaConv wraps the gamma "conv" process for occurrence biasing (--conv-bias, TAU3); the
    // operators are attached per volume in DetectorConstruction::ConstructSDandField.
    explicit PhysicsList(double biasNCaptureFactor = 1.0, double gammaCut_um = 100.0,
                         bool thermalScattering = false, bool biasGammaConv = false);
    ~PhysicsList() override = default;
    void ConstructProcess() override;   // + PAI in the gas region
    void SetCuts() override;

private:
    double fGammaCut_um;
};
