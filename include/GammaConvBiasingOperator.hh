#pragma once
// GammaConvBiasingOperator.hh  (lnl_x17 lifetime/layers, run TAU3, 2026-12-16)
// Occurrence biasing of the gamma conversion ("conv") by a fixed factor in the volumes it is attached to,
// as Geant4's extended/biasing/GB01 (G4BOptnChangeCrossSection, handled across steps as in GB01's
// GB01BOptrChangeCrossSection).  Each conversion in an attached volume carries the weight 1/factor times the
// gamma's non-interaction weight; summing weights gives the analog rate.  Used for the external conversions of
// the 8Be gamma lines in the thin volumes behind the flat Li target (backing, scintillator layers, foils, end cap).

#include "G4VBiasingOperator.hh"
#include "globals.hh"

class G4BOptnChangeCrossSection;
class G4BiasingProcessInterface;
class G4Track;

class GammaConvBiasingOperator : public G4VBiasingOperator {
public:
    GammaConvBiasingOperator(const G4String& name, G4double factor);
    ~GammaConvBiasingOperator() override;

private:
    G4VBiasingOperation* ProposeOccurenceBiasingOperation(
        const G4Track* track, const G4BiasingProcessInterface* callingProcess) override;
    G4VBiasingOperation* ProposeFinalStateBiasingOperation(
        const G4Track*, const G4BiasingProcessInterface*) override { return nullptr; }
    G4VBiasingOperation* ProposeNonPhysicsBiasingOperation(
        const G4Track*, const G4BiasingProcessInterface*) override { return nullptr; }

    G4BOptnChangeCrossSection* fOperation;
    G4double                   fFactor;
};
