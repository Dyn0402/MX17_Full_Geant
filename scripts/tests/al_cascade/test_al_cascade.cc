// Calls the neutron capture model of the simulation's own physics list on 27Al and prints gamma yields per capture and the energy balance, with and without --al-cascade.
#include "AlCaptureCascade.hh"
#include "PhysicsList.hh"
#include "G4Box.hh"
#include "G4DynamicParticle.hh"
#include "G4HadProjectile.hh"
#include "G4HadronicProcess.hh"
#include "G4LogicalVolume.hh"
#include "G4Neutron.hh"
#include "G4NistManager.hh"
#include "G4Nucleus.hh"
#include "G4PVPlacement.hh"
#include "G4ProcessManager.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
struct Det : G4VUserDetectorConstruction { G4VPhysicalVolume* Construct() override {
    auto* l = new G4LogicalVolume(new G4Box("w", 1*m, 1*m, 1*m), G4NistManager::Instance()->FindOrBuildMaterial(std::getenv("TEST_MAT") ? std::getenv("TEST_MAT") : "G4_Al"), "w"); return new G4PVPlacement(nullptr, {}, l, "w", nullptr, false, 0); } };
struct Gen : G4VUserPrimaryGeneratorAction { void GeneratePrimaries(G4Event*) override {} };
int main(int argc, char** argv) {
    const bool on = argc > 1 && std::atoi(argv[1]); const int N = argc > 2 ? std::atoi(argv[2]) : 200000;
    const int Z = argc > 3 ? std::atoi(argv[3]) : 13, A = argc > 4 ? std::atoi(argv[4]) : 27;      // another nuclide: is the HP energy release sane?
    G4RunManager rm; rm.SetVerboseLevel(0); rm.SetUserInitialization(new Det); rm.SetUserInitialization(new PhysicsList(1., 100., false, on)); rm.SetUserAction(new Gen); rm.Initialize(); rm.BeamOn(0);
    auto* pl = G4Neutron::Neutron()->GetProcessManager()->GetProcessList(); G4HadronicInteraction* mod = nullptr;
    for (std::size_t i = 0; i < pl->size(); ++i) if (auto* p = dynamic_cast<G4HadronicProcess*>((*pl)[i])) if (p->GetProcessSubType() == 131) for (auto* q : p->GetHadronicInteractionList()) if (q->GetMinEnergy() < 1*eV) mod = q;
    auto* al = G4NistManager::Instance()->FindOrBuildMaterial(std::getenv("TEST_MAT") ? std::getenv("TEST_MAT") : "G4_Al"); const G4Isotope* iso = nullptr; { auto* el = G4NistManager::Instance()->FindOrBuildElement(Z); for (std::size_t q = 0; q < el->GetNumberOfIsotopes(); ++q) if (el->GetIsotope(q)->GetN() == A) iso = el->GetIsotope(q); } auto* dp = new G4DynamicParticle(G4Neutron::Neutron(), G4ThreeVector(0,0,1), 0.0253*eV); auto* tr = new G4Track(dp, 0., {});
    auto* st = new G4Step; tr->SetStep(st); auto* pt = new G4StepPoint; pt->SetMaterial(al); st->SetPreStepPoint(pt); tr->SetTouchableHandle(nullptr);
    std::map<int,int> line; double sE = 0, sE2 = 0, mult = 0, above[5] = {}; int recoil = 0; double pmax = 0, prim = 0;
    for (int k = 0; k < N; ++k) {
        G4HadProjectile pr(*tr); G4Nucleus nuc(A, Z); nuc.SetIsotope(iso);
        auto* r = mod->ApplyYourself(pr, nuc); double e = 0; G4LorentzVector tot;
        for (std::size_t j = 0; j < r->GetNumberOfSecondaries(); ++j) { auto* s = r->GetSecondary(j)->GetParticle(); tot += s->Get4Momentum(); const auto n = s->GetDefinition()->GetParticleName(); const double E = s->GetKineticEnergy()/MeV;
            if (n == "gamma") { e += E; mult += 1; line[int(std::lround(E*1000))]++; const double c[5] = {2,3,4,5,7}; for (int q = 0; q < 5; ++q) above[q] += E > c[q]; } else if (n == "e-") e += E; else if (s->GetDefinition()->GetAtomicMass() == A + 1) ++recoil; }
        sE += e; sE2 += e*e; pmax = std::max(pmax, tot.vect().mag()/MeV); prim += AlCaptureCascade::TakeLastPrimary() > 7.7; r->Clear();
    }
    std::printf("cascade %s: N %d  gammas/capture %.3f  mean gamma+e energy %.4f MeV, rms %.4f  recoil 28Al %.4f  max |total p| %.2e MeV  primary flag > 7.7: %.4f\n per 100 above 2/3/4/5/7 MeV:", on ? "ON" : "OFF", N, mult/N, sE/N, std::sqrt(std::max(0., sE2/N - sE*sE/N/N)), double(recoil)/N, pmax, prim/N);
    for (double a : above) std::printf(" %.2f", 100*a/N); std::printf("\n lines per 100:");
    for (int E : {31, 983, 1623, 3034, 3465, 3591, 4133, 4259, 4691, 4734, 5134, 6102, 6316, 7693, 7724}) { double s = 0; for (int d = -2; d <= 2; ++d) if (line.count(E+d)) s += line[E+d]; std::printf(" %d:%.2f", E, 100*s/N); } std::printf("\n"); return 0;
}
