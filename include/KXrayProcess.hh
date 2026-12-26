#pragma once
// KXrayProcess.hh -- characteristic K X-rays after ionisation by electrons and positrons (--pixe k).
//
// Why not Geant4's PIXE (--pixe full): the two agree (nTof_x17 rerun/ntof holistic2/geant/pixe/slab.csv: Cu 9 um to 1 mm, steel, Al, chamber
// gas; 0.94-1.02 of n sigma_K omega_K L; in argon the full option is 9 +- 3 % above this process), but Geant4 samples nine shells of every element in every step and takes 20 x the CPU time in the n_TOF set-up (12B electrons; this process +4 %).
//
// What: a discrete process with 1/lambda = sum_Z n_Z sigma_K,Z(E) omega_K,Z for Z = 13-30.  sigma_K is the relativistic distorted-wave
// result in the analytic form of Bote, Salvat, Jablonski and Powell, At. Data Nucl. Data Tables 95 (2009) 871 (threshold to 1 GeV);
// omega_K and the line energies are Geant4's (EADL).  The photon's energy is taken from the electron.  No Auger electrons: their
// energy is already part of the continuous loss.  Lines below 1.4 keV and L lines are not made.
#include "G4VDiscreteProcess.hh"
#include <vector>

class KXrayProcess : public G4VDiscreteProcess {
public:
    KXrayProcess();
    G4bool IsApplicable(const G4ParticleDefinition& p) override;
    void BuildPhysicsTable(const G4ParticleDefinition&) override;
    G4double GetMeanFreePath(const G4Track&, G4double, G4ForceCondition*) override;
    G4VParticleChange* PostStepDoIt(const G4Track&, const G4Step&) override;
    static G4double SigmaK(G4int Z, G4double ekin);      // Bote et al. 2009, electrons
private:
    struct Mat { std::vector<int> Z; std::vector<double> n; std::vector<float> inv; };   // inv: 1/lambda on the log grid
    G4double InvLambda(const Mat& m, G4double ekin) const;
    std::vector<Mat> fMat;                                // by material index
    G4double fOmega[31] = {};
};
