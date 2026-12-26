// KXrayProcess.cc -- see KXrayProcess.hh
#include "KXrayProcess.hh"

#include "G4AtomicTransitionManager.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4Gamma.hh"
#include "G4Material.hh"
#include "G4RandomDirection.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>

namespace {
// K shell: Z, edge [eV], Be, Anlj, G[4] (overvoltage > 16), A[5] (<= 16)
struct K { int z; double B, Be, An, G[4], A[5]; };
const K kBote[] = {
    {13, 1.54992E+3, 1.15, 4.51e-7, {0.0551, 7.23, -0.183, 0.0897}, {0.0185, 0.000119, -0.0241, 0.0242, -0.0266}},
    {14, 1.82850E+3, 1.14, 3.74e-7, {0.0621, 7.14, -0.207, 0.0953}, {0.0156, 0.000106, -0.0201, 0.0202, -0.0225}},
    {15, 2.13045E+3, 1.13, 3.16e-7, {0.0722, 7.06, -0.243, 0.111}, {0.0133, 9.58e-5, -0.0169, 0.0166, -0.0173}},
    {16, 2.45590E+3, 1.11, 2.7e-7, {0.0804, 6.98, -0.272, 0.117}, {0.0115, 8.74e-5, -0.0145, 0.0142, -0.0151}},
    {17, 2.80494E+3, 1.09, 2.33e-7, {0.0871, 6.9, -0.298, 0.119}, {0.01, 8.12e-5, -0.0125, 0.012, -0.0123}},
    {18, 3.17764E+3, 1.08, 2.03e-7, {0.103, 6.83, -0.357, 0.149}, {0.0088, 7.58e-5, -0.0109, 0.0104, -0.0105}},
    {19, 3.58338E+3, 1.05, 1.77e-7, {0.109, 6.76, -0.371, 0.143}, {0.00778, 7.1e-5, -0.00958, 0.00923, -0.00927}},
    {20, 4.01514E+3, 1.03, 1.56e-7, {0.129, 6.71, -0.44, 0.182}, {0.00692, 6.73e-5, -0.00845, 0.0082, -0.00864}},
    {21, 4.46595E+3, 1.01, 1.39e-7, {0.146, 6.66, -0.503, 0.211}, {0.0062, 6.36e-5, -0.00756, 0.00769, -0.00905}},
    {22, 4.94073E+3, 0.979, 1.24e-7, {0.147, 6.59, -0.507, 0.19}, {0.00558, 6.14e-5, -0.00672, 0.00647, -0.00679}},
    {23, 5.43970E+3, 0.953, 1.12e-7, {0.165, 6.54, -0.573, 0.222}, {0.00505, 5.91e-5, -0.00604, 0.00581, -0.00611}},
    {24, 5.96304E+3, 0.924, 1.01e-7, {0.182, 6.49, -0.63, 0.246}, {0.00459, 5.71e-5, -0.00546, 0.00523, -0.0055}},
    {25, 6.51094E+3, 0.894, 9.18e-8, {0.203, 6.44, -0.698, 0.28}, {0.00418, 5.53e-5, -0.00495, 0.00471, -0.00493}},
    {26, 7.08348E+3, 0.863, 8.37e-8, {0.225, 6.39, -0.77, 0.317}, {0.00383, 5.38e-5, -0.00451, 0.00429, -0.00451}},
    {27, 7.68079E+3, 0.832, 7.67e-8, {0.248, 6.35, -0.85, 0.358}, {0.00352, 5.24e-5, -0.00412, 0.00392, -0.00413}},
    {28, 8.30301E+3, 0.799, 7.04e-8, {0.273, 6.3, -0.931, 0.401}, {0.00325, 5.11e-5, -0.00378, 0.00363, -0.00399}},
    {29, 8.95025E+3, 0.765, 6.49e-8, {0.302, 6.26, -1.02, 0.454}, {0.003, 5.0e-5, -0.00348, 0.00334, -0.00368}},
    {30, 9.62267E+3, 0.73, 6.0e-8, {0.335, 6.22, -1.13, 0.517}, {0.00278, 4.91e-5, -0.0032, 0.003, -0.00311}},
};
const double kEmin = 1.5*keV, kEmax = 1.*GeV; const int kN = 600; const double kStep = std::log(kEmax / kEmin) / (kN - 1);
}

KXrayProcess::KXrayProcess() : G4VDiscreteProcess("kXray", fElectromagnetic) { SetProcessSubType(100); }

G4bool KXrayProcess::IsApplicable(const G4ParticleDefinition& p) {
    return &p == G4Electron::Definition() || &p == G4Positron::Definition();
}

G4double KXrayProcess::SigmaK(G4int Z, G4double ekin) {
    if (Z < 13 || Z > 30) return 0.;
    const K& k = kBote[Z - 13]; const double E = ekin / eV, V = E / k.B, R = 5.10998918e5;
    if (V <= 1.) return 0.;
    double x;
    if (V <= 16.) {
        const double o = 1. / (1. + V), f = k.A[0] + k.A[1]*V + o*(k.A[2] + o*o*(k.A[3] + o*o*k.A[4]));
        x = (V - 1.) * (f / V) * (f / V);
    } else {
        const double b2 = E*(E + 2*R) / ((E + R)*(E + R)), p = std::sqrt(E*(E + 2*R)) / R;
        const double f = (2*std::log(p) - b2)*(1. + k.G[0]/p) + k.G[1] + k.G[2]*std::sqrt(R/(E + R)) + k.G[3]/p;
        x = k.An / b2 * V / (V + k.Be) * f;
    }
    return 4*pi * 5.291772108e-9*5.291772108e-9 * x * cm2;
}

void KXrayProcess::BuildPhysicsTable(const G4ParticleDefinition& p) {
    auto* tm = G4AtomicTransitionManager::Instance(); tm->Initialise();
    for (int z = 13; z <= 30; ++z) fOmega[z] = tm->TotalRadiativeTransitionProbability(z, 0);
    const auto* tab = G4Material::GetMaterialTable(); fMat.assign(tab->size(), {});
    for (const auto* m : *tab) {
        Mat q; const auto* n = m->GetVecNbOfAtomsPerVolume();
        for (size_t i = 0; i < m->GetNumberOfElements(); ++i) {
            const int z = m->GetElement(i)->GetZasInt();
            if (z >= 13 && z <= 30 && n[i] > 0.) { q.Z.push_back(z); q.n.push_back(n[i]); }
        }
        if (!q.Z.empty()) for (int k = 0; k < kN; ++k) {
            double s = 0.; for (size_t i = 0; i < q.Z.size(); ++i) s += q.n[i] * fOmega[q.Z[i]] * SigmaK(q.Z[i], kEmin * std::exp(k * kStep));
            q.inv.push_back((float)(s * mm));
        }
        fMat[m->GetIndex()] = std::move(q);
    }
    if (&p == G4Electron::Definition())
        G4cout << "KXrayProcess: K X-rays of Z 13-30 after ionisation (sigma_K Bote et al. 2009); Cu at 6 MeV "
               << SigmaK(29, 6*MeV)/barn << " b, omega_K " << fOmega[29] << G4endl;
}

G4double KXrayProcess::InvLambda(const Mat& m, G4double e) const {
    if (m.inv.empty() || e <= kEmin) return 0.;
    const double x = std::log(e / kEmin) / kStep; const int i = std::min(int(x), kN - 2); const double f = std::min(x - i, 1.);
    return (m.inv[i]*(1. - f) + m.inv[i + 1]*f) / mm;
}

G4double KXrayProcess::GetMeanFreePath(const G4Track& t, G4double, G4ForceCondition* c) {
    *c = NotForced; const double s = InvLambda(fMat[t.GetMaterial()->GetIndex()], t.GetKineticEnergy());
    return s > 0. ? 1. / s : DBL_MAX;
}

G4VParticleChange* KXrayProcess::PostStepDoIt(const G4Track& t, const G4Step&) {
    aParticleChange.Initialize(t); ClearNumberOfInteractionLengthLeft();
    const Mat& m = fMat[t.GetMaterial()->GetIndex()]; const double e = t.GetKineticEnergy();
    std::vector<double> c; double s = 0.;
    for (size_t i = 0; i < m.Z.size(); ++i) { s += m.n[i] * fOmega[m.Z[i]] * SigmaK(m.Z[i], e); c.push_back(s); }
    if (s <= 0.) return &aParticleChange;
    const double r = G4UniformRand() * s; size_t i = 0; while (i + 1 < c.size() && c[i] < r) ++i;
    const auto* sh = G4AtomicTransitionManager::Instance()->ReachableShell(m.Z[i], 0);
    double u = G4UniformRand() * fOmega[m.Z[i]]; size_t k = 0; const size_t nk = sh->TransitionProbabilities().size();
    while (k + 1 < nk && (u -= sh->TransitionProbability((G4int)k)) > 0.) ++k;
    const double eg = sh->TransitionEnergy((G4int)k);
    if (eg < 1.4*keV || eg >= e) return &aParticleChange;
    aParticleChange.ProposeEnergy(e - eg);
    aParticleChange.SetNumberOfSecondaries(1);
    aParticleChange.AddSecondary(new G4DynamicParticle(G4Gamma::Gamma(), G4RandomDirection(), eg));
    return &aParticleChange;
}
