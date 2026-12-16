// PhysicsList.cc
// Builds the physics for the Micromegas simulation.
// Key considerations:
//   - Gammas  : photoelectric, Compton, pair production (all via EM option4)
//   - Neutrons: elastic + inelastic via FTFP_BERT (QGSP or FTFP + Bertini cascade)
//              + thermal neutrons via NeutronHP
//   - Electrons: accurate low-energy EM (Livermore model in option4 goes down to eV)
//   - Ionization: G4ionIonisation tracks energy loss in gas steps

#include "PhysicsList.hh"

// Modular physics components
#include "FTFP_BERT.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4EmExtraPhysics.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4HadronElasticPhysicsHP.hh"
#include "G4HadronPhysicsFTFP_BERT_HP.hh"
#include "G4DecayPhysics.hh"
#include "G4GenericBiasingPhysics.hh"
#include "G4ThermalNeutrons.hh"
#include "G4SystemOfUnits.hh"
#include "G4EmParameters.hh"

PhysicsList::PhysicsList(double biasNCaptureFactor, double gammaCut_um,
                         bool thermalScattering, bool biasGammaConv)
    : G4VModularPhysicsList(), fGammaCut_um(gammaCut_um) {
    SetVerboseLevel(0);

    // EM physics: option4 uses Livermore models below 100 keV for e-/gamma
    // This gives accurate photoelectric + Auger + ionization in low-Z gas
    RegisterPhysics(new G4EmStandardPhysics_option4(0));

    // EM extras: synchrotron, GDR etc (harmless to include)
    RegisterPhysics(new G4EmExtraPhysics(0));

    // Hadronic elastic with HP (high-precision neutron data, <20 MeV)
    RegisterPhysics(new G4HadronElasticPhysicsHP(0));

    // Thermal scattering S(α,β) below 4 eV for the materials G4NDL has tables
    // for (G4_Al → al_metal, G4_Be → be_metal, G4_GRAPHITE, G4_Fe, ...).  Must
    // follow the HP elastic constructor, whose neutron hadElastic it extends.
    // At a reactor beam it matters: Be is transparent above its 3.96 Å Bragg
    // edge, and free-gas Be over-scatters.  Off by default for n_TOF runs.
    if (thermalScattering) RegisterPhysics(new G4ThermalNeutrons(0));

    // Hadronic inelastic with HP neutrons
    RegisterPhysics(new G4HadronPhysicsFTFP_BERT_HP(0));

    // Decay
    RegisterPhysics(new G4DecayPhysics(0));

    // Radioactive decay (useful for activation studies)
    RegisterPhysics(new G4RadioactiveDecayPhysics(0));

    // Step limiter (respects G4UserLimits set in detector volumes)
    RegisterPhysics(new G4StepLimiterPhysics());

    // Cross-section biasing for the rare ³He(n,γ) channel: wrap the neutron
    // nCapture process with a G4BiasingProcessInterface.  The actual biasing
    // (and its restriction to the He3Gas volume) is defined by the operator
    // attached in DetectorConstruction::ConstructSDandField().  Registered only
    // when biasing is requested so analog runs are byte-for-byte unchanged.
    if (biasNCaptureFactor > 1.0 || biasGammaConv) {
        auto* biasing = new G4GenericBiasingPhysics();
        if (biasNCaptureFactor > 1.0) biasing->PhysicsBias("neutron", {"nCapture"});
        // TAU3 (--conv-bias): the gamma conversion.  The gamma general process would hide "conv" from the
        // process manager, so it is switched off in biased runs (the same models and cross sections).
        if (biasGammaConv) {
            G4EmParameters::Instance()->SetGeneralProcessActive(false);
            biasing->PhysicsBias("gamma", {"conv"});
        }
        RegisterPhysics(biasing);
    }

    // NOTE: no G4NeutronTrackingCut. Its default 10 µs time limit kills slow
    // neutrons mid-flight (a 0.4 eV neutron needs ~20 µs to cross 20 cm),
    // silently removing nearly all sub-eV beam transport — fatal for the
    // thermal-capture physics this experiment depends on.  HP physics is
    // designed to track neutrons to thermalisation; let it.
}

void PhysicsList::SetCuts() {
    // Default range cuts -- 1 mm is G4 default
    // For gas detectors at low pressure we want to be more careful:
    // - Electrons: short range cut to capture delta rays in gas
    // - Photons  : default is fine
    SetCutValue(1.0 * mm,  "proton");
    SetCutValue(10.0 * um, "e-");       // short cut for electrons -- capture delta rays
    SetCutValue(10.0 * um, "e+");
    SetCutValue(fGammaCut_um * um, "gamma");  // default 100 um photon production threshold
}
