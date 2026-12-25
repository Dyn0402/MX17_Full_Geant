// AlCaptureCascade.cc -- see the header.
#include "AlCaptureCascade.hh"
#include "G4BiasingProcessInterface.hh"
#include "G4DynamicParticle.hh"
#include "G4Fragment.hh"
#include "G4Gamma.hh"
#include "G4HadProjectile.hh"
#include "G4HadronicProcess.hh"
#include "G4IonTable.hh"
#include "G4LevelManager.hh"
#include "G4Neutron.hh"
#include "G4NuclearLevelData.hh"
#include "G4NucleiProperties.hh"
#include "G4Nucleus.hh"
#include "G4PhotonEvaporation.hh"
#include "G4ProcessManager.hh"
#include "G4RandomDirection.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <vector>

namespace {
// {energy of the 28Al level fed [keV], primaries per 100 captures}.  7724.0 and 7693.4 keV are the measured 26.8 and 3.45.
// The measured primaries sum to 92.35; the missing 7.65 are weak unobserved ones, put on the other levels (x1.1232).
struct Primary { double level_keV, per100; };
const std::vector<Primary> kPrimaries = {
    {0, 26.8000}, {30.64, 3.4500}, {972.4, 0.0651}, {1014, 1.0109}, {1373, 0.1224},
    {1623, 2.9764}, {2139, 1.2355}, {2201, 0.0719}, {2272, 0.1887}, {2486, 0.2920},
    {2582, 0.0168}, {2656, 0.1943}, {2988, 0.5054}, {3296, 0.9098}, {3347, 0.4830},
    {3465, 7.7500}, {3591, 7.8062}, {3671, 0.1606}, {3709, 0.8199}, {3876, 3.4819},
    {3901, 0.6290}, {3936, 0.9772}, {4244, 0.1348}, {4462, 0.1123}, {4597, 0.2696},
    {4691, 9.7717}, {4904, 4.3804}, {5016, 0.7750}, {5135, 4.5489}, {5177, 0.1685},
    {5378, 0.1797}, {5442, 5.2790}, {5741, 1.2355}, {5798, 1.3478}, {5861, 0.5167},
    {6020, 0.4380}, {6199, 2.0217}, {6317, 3.4819}, {6420, 0.2134}, {6441, 1.2355},
    {6623, 0.7862}, {6651, 0.6402}, {6757, 0.4717}, {6894, 1.4601}, {7176, 0.2583},
    {7269, 0.3257}
};
G4ThreadLocal double gLastPrimary = 0.;
}  // namespace

AlCaptureCascade::AlCaptureCascade(G4HadronicInteraction* hp)
    : G4HadronicInteraction("AlCaptureCascade"), fHP(hp) {
    SetMinEnergy(hp->GetMinEnergy());
    SetMaxEnergy(hp->GetMaxEnergy());
}

double AlCaptureCascade::TakeLastPrimary() { const double e = gLastPrimary; gLastPrimary = 0.; return e; }

int AlCaptureCascade::Install() {
    int n = 0;
    auto* pl = G4Neutron::Neutron()->GetProcessManager()->GetProcessList();
    for (std::size_t i = 0; i < pl->size(); ++i) {
        auto* q = (*pl)[i];
        if (auto* b = dynamic_cast<G4BiasingProcessInterface*>(q)) q = b->GetWrappedProcess();   // --bias-*: capture is wrapped
        auto* p = dynamic_cast<G4HadronicProcess*>(q);
        if (!p || p->GetProcessSubType() != 131) continue;                // 131 = fCapture
        for (auto*& model : p->GetHadronicInteractionList())
            if (model->GetMinEnergy() < 1. * eV && !dynamic_cast<AlCaptureCascade*>(model)) { model = new AlCaptureCascade(model); ++n; }
    }
    return n;
}

G4HadFinalState* AlCaptureCascade::ApplyYourself(const G4HadProjectile& track, G4Nucleus& target) {
    // HP picks the isotope itself; aluminium has only one.  The thermal cascade is used below 10 keV.
    if (target.GetZ_asInt() != 13 || track.GetKineticEnergy() > 10. * keV) return fHP->ApplyYourself(track, target);

    static const double total = [] { double s = 0; for (const auto& p : kPrimaries) s += p.per100; return s; }();
    double u = G4UniformRand() * total;
    std::size_t k = 0;
    while (k + 1 < kPrimaries.size() && (u -= kPrimaries[k].per100) > 0.) ++k;

    const auto* lm = G4NuclearLevelData::GetInstance()->GetLevelManager(13, 28);
    const double eLev = kPrimaries[k].level_keV > 0. ? lm->LevelEnergy(lm->NearestLevelIndex(kPrimaries[k].level_keV * keV)) : 0.;
    const double m0 = G4NucleiProperties::GetNuclearMass(28, 13), mL = m0 + eLev;

    target.SetIsotope(nullptr);
    theParticleChange.Clear();
    theParticleChange.SetStatusChange(stopAndKill);
    const G4LorentzVector P = track.Get4Momentum() + G4LorentzVector(0, 0, 0, G4NucleiProperties::GetNuclearMass(27, 13));
    const double M = P.m(), e = (M * M - mL * mL) / (2. * M);              // primary gamma in the compound frame
    G4LorentzVector g(e * G4RandomDirection(), e);
    g.boost(P.boostVector());
    gLastPrimary = e / MeV;
    theParticleChange.AddSecondary(new G4DynamicParticle(G4Gamma::Gamma(), g.vect()));

    G4LorentzVector rec = P - g;
    if (eLev > 0.) {
        static G4ThreadLocal G4PhotonEvaporation* pe = nullptr;
        if (!pe) { pe = new G4PhotonEvaporation(); pe->Initialise(); pe->SetICM(true); }
        G4Fragment frag(28, 13, rec);
        G4FragmentVector* out = pe->BreakItUp(frag);
        for (auto* f : *out) {
            const auto* pd = f->GetParticleDefinition();
            if (pd && f->GetA_asInt() == 0) {                               // gamma or conversion electron
                theParticleChange.AddSecondary(new G4DynamicParticle(pd, f->GetMomentum()));
            } else rec = f->GetMomentum();                                  // the residual nucleus
            delete f;
        }
        delete out;
    }
    theParticleChange.AddSecondary(new G4DynamicParticle(G4IonTable::GetIonTable()->GetIon(13, 28, 0.), rec.vect()));
    return &theParticleChange;
}
