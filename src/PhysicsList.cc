// PhysicsList.cc
// Builds the physics for the Micromegas simulation.
// Key considerations:
//   - Gammas  : photoelectric, Compton, pair production (all via EM option4)
//   - Neutrons: elastic + inelastic via FTFP_BERT (QGSP or FTFP + Bertini cascade)
//              + thermal neutrons via NeutronHP
//   - Electrons: accurate low-energy EM (Livermore model in option4 goes down to eV)
//   - Ionization: G4ionIonisation tracks energy loss in gas steps

#include "PhysicsList.hh"
#include "AlCaptureCascade.hh"
#include "KXrayProcess.hh"

// Modular physics components
#include "FTFP_BERT.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4EmExtraPhysics.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4HadronElasticPhysicsHP.hh"
#include "G4HadronPhysicsFTFP_BERT_HP.hh"
#include "G4DecayPhysics.hh"
#include "G4HadronPhysicsQGSP_BIC_HP.hh"
#include "G4HadronPhysicsINCLXX.hh"
#include "G4StoppingPhysics.hh"
#include "G4IonPhysics.hh"
#include "G4GenericBiasingPhysics.hh"
#include "G4ThermalNeutrons.hh"
#include "G4SystemOfUnits.hh"
#include "G4EmParameters.hh"
#include "G4LossTableManager.hh"
#include "G4EmConfigurator.hh"
#include "G4PAIModel.hh"
#include "G4ParticleTable.hh"
#include "G4ProcessManager.hh"
#include "G4RegionStore.hh"
#include "G4ProductionCuts.hh"

#include "DetectorConstruction.hh"   // kGasRegionName

PhysicsList::PhysicsList(double biasNCaptureFactor, double gammaCut_um,
                         bool thermalScattering, bool alCascade, const std::string& pixe, bool score, const std::string& hadron)
    : G4VModularPhysicsList(), fScore(score), fGammaCut_um(gammaCut_um), fPixe(pixe), fAlCascade(alCascade) {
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
    if (hadron == "FTFP_BERT") RegisterPhysics(new G4HadronPhysicsFTFP_BERT_HP(0));
    else if (hadron == "QGSP_BIC") RegisterPhysics(new G4HadronPhysicsQGSP_BIC_HP(0));
    else if (hadron == "FTFP_INCLXX") RegisterPhysics(new G4HadronPhysicsINCLXX("hInelastic FTFP_INCLXX_HP", true, true, true));
    else G4Exception("PhysicsList", "hadron", FatalException, "unknown --hadron");
    if (score) { RegisterPhysics(new G4StoppingPhysics(0)); RegisterPhysics(new G4IonPhysics(0)); }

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
    if (biasNCaptureFactor > 1.0) {
        auto* biasing = new G4GenericBiasingPhysics();
        biasing->PhysicsBias("neutron", {"nCapture"});
        RegisterPhysics(biasing);
    }

    // NOTE: no G4NeutronTrackingCut. Its default 10 µs time limit kills slow
    // neutrons mid-flight (a 0.4 eV neutron needs ~20 µs to cross 20 cm),
    // silently removing nearly all sub-eV beam transport — fatal for the
    // thermal-capture physics this experiment depends on.  HP physics is
    // designed to track neutrons to thermalisation; let it.

    // Atomic de-excitation (ported from MX17_Geant e17c72c).  Set AFTER the
    // EM constructor, whose ctor writes the same G4EmParameters singleton.
    // IgnoreCut matters most: the 0.1 mm gamma range cut is ~5-10 keV in
    // copper, so without it the Cu-K line (8.05 keV) can sit under threshold.
    auto* emp = G4EmParameters::Instance();
    emp->SetFluo(!fScore);
    emp->SetAuger(!fScore);
    emp->SetDeexcitationIgnoreCut(!fScore);
    emp->SetPixe(fPixe == "full");      // k: KXrayProcess, see ConstructProcess
}

void PhysicsList::ConstructProcess() {
    G4VModularPhysicsList::ConstructProcess();

    if (fPixe != "off") G4cout << "PhysicsList: --pixe " << fPixe << G4endl;
    if (fPixe == "k")
        for (auto* p : {G4ParticleTable::GetParticleTable()->FindParticle("e-"), G4ParticleTable::GetParticleTable()->FindParticle("e+")})
            p->GetProcessManager()->AddDiscreteProcess(new KXrayProcess());

    if (fAlCascade) {
        const int n = AlCaptureCascade::Install();
        G4cout << "PhysicsList: --al-cascade: measured 27Al(n,gamma) cascade in " << n << " capture model(s)" << G4endl;
        if (n != 1) G4Exception("PhysicsList", "AlCascade", FatalException, "expected exactly one neutron capture model below 20 MeV");
    }

    // PAI ionisation in the counting gas (DetectorConstruction's GasRegion),
    // ported from MX17_Geant e17c72c.  option4's default energy-loss
    // fluctuations (Urban) are built for thick absorbers; in a few-mm gas
    // layer they put the primary-electron peak ~10 % high.  PAI, built from
    // the gas photoabsorption cross section like Heed, matches Heed to <1 %.
    //
    // Added through G4EmConfigurator on purpose: in Geant4 11.3
    // G4EmParameters::AddPAIModel is a silent no-op with this list (the
    // activator tests IsIonisationProcess() before PreparePhysicsTable has
    // set it).  Lower limits follow G4EmModelActivator::ActivatePAI.
    if (fScore) return;
    if (!G4RegionStore::GetInstance()->GetRegion(kGasRegionName, false)) return;
    auto* conf = G4LossTableManager::Instance()->EmConfigurator();
    auto* table = G4ParticleTable::GetParticleTable();
    const struct { const char* particle; const char* process; G4double emin; } pai[] = {
        {"e-", "eIoni", 0.11*keV},  {"e+", "eIoni", 0.11*keV},
        {"mu-", "muIoni", 5*keV},   {"mu+", "muIoni", 5*keV},
        {"proton", "hIoni", 50*keV}, {"pi+", "hIoni", 50*keV}, {"pi-", "hIoni", 50*keV},
    };
    for (const auto& p : pai) {
        auto* model = new G4PAIModel(table->FindParticle(p.particle), "PAI");
        conf->SetExtraEmModel(p.particle, p.process, model, kGasRegionName,
                              p.emin, 100*TeV, model);
    }
}

void PhysicsList::SetCuts() {
    if (fScore) {      // 0.1 mm in the set-up (0.05 mm for e- would add nothing above 0.1 MeV), 2 mm in the hall
        SetCutValue(1.0 * mm, "proton"); const double ec = std::getenv("ROOM_ECUT") ? std::atof(std::getenv("ROOM_ECUT")) : 0.1; for (const char* p : {"e-", "e+", "gamma"}) SetCutValue(ec * mm, p);
        if (auto* r = G4RegionStore::GetInstance()->GetRegion("RoomRegion", false)) { auto* c = new G4ProductionCuts(); c->SetProductionCut(2.0 * mm); r->SetProductionCuts(c); }
        if (auto* r = G4RegionStore::GetInstance()->GetRegion(kGasRegionName, false)) { auto* c = new G4ProductionCuts(); c->SetProductionCut(1.0 * mm); r->SetProductionCuts(c); }
        return;
    }
    // Default range cuts -- 1 mm is G4 default
    // For gas detectors at low pressure we want to be more careful:
    // - Electrons: short range cut to capture delta rays in gas
    // - Photons  : default is fine
    SetCutValue(1.0 * mm,  "proton");
    SetCutValue(10.0 * um, "e-");       // short cut for electrons -- capture delta rays
    SetCutValue(10.0 * um, "e+");
    SetCutValue(fGammaCut_um * um, "gamma");  // default 100 um photon production threshold

    // The gas region (PAI, see ConstructProcess) needs its OWN cuts object,
    // even with the same values.  G4EmModelManager assigns a material-cuts
    // couple to a region by comparing G4ProductionCuts POINTERS, so a region
    // left on the default cuts hands its PAI-only model set to every couple in
    // the world; sub-keV electrons in solids then stall (~10x slower runs).
    if (auto* reg = G4RegionStore::GetInstance()->GetRegion(kGasRegionName, false)) {
        auto* cuts = new G4ProductionCuts();
        cuts->SetProductionCut(10.0 * um, "e-");
        cuts->SetProductionCut(10.0 * um, "e+");
        cuts->SetProductionCut(fGammaCut_um * um, "gamma");
        cuts->SetProductionCut(1.0  * mm, "proton");
        reg->SetProductionCuts(cuts);
    }
}
