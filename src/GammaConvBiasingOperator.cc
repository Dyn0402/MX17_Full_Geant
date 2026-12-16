// GammaConvBiasingOperator.cc  (lnl_x17 lifetime/layers, run TAU3, 2026-12-16): see the header.
#include "GammaConvBiasingOperator.hh"

#include "G4BOptnChangeCrossSection.hh"
#include "G4BiasingProcessInterface.hh"
#include "G4VProcess.hh"
#include "G4Track.hh"

#include <cfloat>

GammaConvBiasingOperator::GammaConvBiasingOperator(const G4String& name, G4double factor)
    : G4VBiasingOperator(name), fOperation(new G4BOptnChangeCrossSection(name + "_op")), fFactor(factor) {}

GammaConvBiasingOperator::~GammaConvBiasingOperator() { delete fOperation; }

G4VBiasingOperation* GammaConvBiasingOperator::ProposeOccurenceBiasingOperation(
    const G4Track* track, const G4BiasingProcessInterface* callingProcess) {
    if (track->GetDefinition()->GetPDGEncoding() != 22) return nullptr;
    if (callingProcess->GetWrappedProcess()->GetProcessName() != "conv") return nullptr;
    const G4double analogLength = callingProcess->GetWrappedProcess()->GetCurrentInteractionLength();
    if (analogLength > DBL_MAX / 10.0) return nullptr;
    const G4double biasedXS = fFactor / analogLength;
    // GB01: sample a new interaction length only at the first step under this operation or after an
    // interaction; otherwise carry the remaining length over the previous step.
    const G4VBiasingOperation* previous = callingProcess->GetPreviousOccurenceBiasingOperation();
    if (previous == nullptr || previous != fOperation) {
        fOperation->SetBiasedCrossSection(biasedXS);
        fOperation->Sample();
    } else if (fOperation->GetInteractionOccured()) {
        fOperation->SetBiasedCrossSection(biasedXS);
        fOperation->Sample();
    } else {
        fOperation->UpdateForStep(callingProcess->GetPreviousStepSize());
        fOperation->SetBiasedCrossSection(biasedXS);
        fOperation->UpdateForStep(0.0);
    }
    return fOperation;
}
