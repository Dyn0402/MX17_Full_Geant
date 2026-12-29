#pragma once
// X17PrimaryGenerator.hh
// Pair mode    : fires correlated e+/e- from X17→e+e- decay with correct Lorentz boost.
// Single mode  : fires one particle at a chosen energy/angle (efficiency cross-checks).
// Neutron mode : fires beam neutrons sampled from the EAR2 flux + radial profile,
//                or (--beam ill) from the PF1B/H113 reactor beam model.
// Gamma mode   : re-emits capture-cascade gammas from a capture-vertex library,
//                or (--gamma-lines) mono-energetic γ lines from the pair vertices.

#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ParticleGun.hh"
#include "SimConfig.hh"
#include "EventData.hh"
#include <memory>

class G4Event;
class G4ParticleDefinition;

class X17PrimaryGenerator : public G4VUserPrimaryGeneratorAction {
public:
    explicit X17PrimaryGenerator(const SimConfig& cfg);
    ~X17PrimaryGenerator() override = default;

    void GeneratePrimaries(G4Event* event) override;

private:
    void     GeneratePair(G4Event* event, EventTypeInfo* info);   // X17 → e+e- (decay vertex: --x17-tau)
    G4double GenerateIPC(G4Event* event);    // IPC γ* → e+e-, returns Mee [MeV]
    void     GenerateSingle(G4Event* event); // single particle (cross-check mode)
    G4double GenerateHalo(G4Event* event);
    G4double GenerateNeutron(G4Event* event);     // beam neutron, returns E_n [eV]
    G4double GenerateIllNeutron(G4Event* event, long& nThrown); // PF1B/H113 beam, E_n [eV]
    G4double GenerateGammaSource(G4Event* event); // capture γ, returns Eγ [MeV]
    G4double GenerateCosmic(G4Event* event);      // cosmic μ±, returns p [GeV/c]
    G4double GenerateCrossing(G4Event* event, double& weight);   // --crossing, returns T [MeV]
    void     GenerateIon(G4Event* event);          // --ion, at rest, G4RadioactiveDecay
    G4double GenerateGammaLines(G4Event* event);  // --gamma-lines γ, returns Eγ [MeV]

    const SimConfig&          fConfig;
    std::unique_ptr<G4ParticleGun> fGun;

    G4ParticleDefinition* fElectron = nullptr;
    G4ParticleDefinition* fPositron = nullptr;
    G4ParticleDefinition* fNeutron  = nullptr;
    G4ParticleDefinition* fGamma    = nullptr;
    G4ParticleDefinition* fMuPlus   = nullptr;
    G4ParticleDefinition* fMuMinus  = nullptr;
};
