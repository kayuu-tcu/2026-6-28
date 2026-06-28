#include "SteppingAction.hh"

#include "IonChargeInfo.hh"

#include "G4DynamicParticle.hh"
#include "G4Element.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4ParticleDefinition.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4ThreeVector.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
constexpr double kAtomicMassUnitGram = 1.66054e-24;
}

namespace B2
{

SteppingAction::SteppingAction()
  : fChargeStateTable("data/ChargeStates")
{
}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  G4Track* track = step->GetTrack();
  if (track->GetTrackID() != 1) {
    return;
  }

  const G4ParticleDefinition* particle = track->GetParticleDefinition();
  const G4int projectileZ = particle->GetAtomicNumber();
  const G4int projectileA = particle->GetBaryonNumber();
  if (projectileZ < 29 || projectileZ > 94 || projectileA <= 0) {
    return;
  }

  if (!IsInSensitiveDetector(step)) {
    return;
  }

  const G4Material* material = step->GetPreStepPoint()->GetMaterial();
  const G4double stepLengthCm = step->GetStepLength() / cm;
  if (stepLengthCm <= 0.0) {
    return;
  }

  auto* info = dynamic_cast<IonChargeInfo*>(track->GetUserInformation());
  if (info == nullptr) {
    const G4int initialQ = RoundChargeToInteger(track->GetDynamicParticle()->GetCharge());
    const G4int initialDQ = std::max(0, std::min(6, projectileZ - initialQ));
    info = new IonChargeInfo(initialQ, initialDQ);
    track->SetUserInformation(info);
  }

  const G4double energyMeVu =
    step->GetPreStepPoint()->GetKineticEnergy() / MeV / projectileA;
  if (energyMeVu < 50.0 || energyMeVu > 1000.0) {
    return;
  }

  G4int currentDQ = info->GetCurrentDQ();
  G4int currentQ = info->GetCurrentQ();
  G4double travelledCm = 0.0;

  while (travelledCm < stepLengthCm && currentDQ >= 0 && currentDQ <= 6) {
    double rateToLowerDQ = 0.0;  // Q increases: dQ -> dQ - 1
    double rateToHigherDQ = 0.0; // Q decreases: dQ -> dQ + 1

    if (currentDQ > 0) {
      const double lambdaCm =
        GetMeanFreePathCm(projectileZ, energyMeVu, currentDQ, currentDQ - 1, material);
      if (std::isfinite(lambdaCm) && lambdaCm > 0.0) {
        rateToLowerDQ = 1.0 / lambdaCm;
      }
    }

    if (currentDQ < 6) {
      const double lambdaCm =
        GetMeanFreePathCm(projectileZ, energyMeVu, currentDQ, currentDQ + 1, material);
      if (std::isfinite(lambdaCm) && lambdaCm > 0.0) {
        rateToHigherDQ = 1.0 / lambdaCm;
      }
    }

    const double totalRate = rateToLowerDQ + rateToHigherDQ;
    if (totalRate <= 0.0) {
      break;
    }

    const double u = std::max(G4UniformRand(), std::numeric_limits<double>::min());
    const double distanceToChangeCm = -std::log(u) / totalRate;
    if (travelledCm + distanceToChangeCm > stepLengthCm) {
      break;
    }

    travelledCm += distanceToChangeCm;

    if (G4UniformRand() < rateToLowerDQ / totalRate) {
      --currentDQ;
      ++currentQ;
    } else {
      ++currentDQ;
      --currentQ;
    }

    const G4ThreeVector pre = step->GetPreStepPoint()->GetPosition();
    const G4ThreeVector post = step->GetPostStepPoint()->GetPosition();
    const G4double fraction = travelledCm / stepLengthCm;
    const G4ThreeVector changePosition = pre + (post - pre) * fraction;
    info->RecordChargeChange(currentQ, currentDQ, changePosition);
  }
}

double SteppingAction::GetMeanFreePathCm(G4int projectileZ,
                                         G4double energyMeVu,
                                         G4int fromDQ,
                                         G4int toDQ,
                                         const G4Material* material)
{
  if (material == nullptr) {
    return std::numeric_limits<double>::infinity();
  }

  const double densityGramPerCm3 = material->GetDensity() / (g / cm3);
  const G4ElementVector* elements = material->GetElementVector();
  const G4double* massFractions = material->GetFractionVector();
  const auto medium = material->GetState() == kStateGas
    ? ChargeStateTable::Medium::Gas
    : ChargeStateTable::Medium::Solid;
  double inverseLambdaCm = 0.0;

  for (std::size_t i = 0; i < material->GetNumberOfElements(); ++i) {
    const G4Element* element = (*elements)[i];
    const int targetZ = static_cast<int>(std::lround(element->GetZ()));
    if (targetZ < 1 || targetZ > 94) {
      continue;
    }

    const double sigmaBarn = fChargeStateTable.GetCrossSection(
      projectileZ,
      energyMeVu,
      targetZ,
      medium,
      fromDQ,
      toDQ);

    if (sigmaBarn <= 0.0) {
      continue;
    }

    const double massFraction = massFractions[i];
    const double atomicWeight = element->GetA() / (g / mole);
    inverseLambdaCm +=
      densityGramPerCm3 * massFraction * sigmaBarn * 1.0e-24 /
      (atomicWeight * kAtomicMassUnitGram);
  }

  if (inverseLambdaCm <= 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  return 1.0 / inverseLambdaCm;
}

G4bool SteppingAction::IsInSensitiveDetector(const G4Step* step)
{
  if (step == nullptr || step->GetPreStepPoint() == nullptr) {
    return false;
  }

  const auto* touchable = step->GetPreStepPoint()->GetTouchable();
  if (touchable == nullptr || touchable->GetVolume() == nullptr) {
    return false;
  }

  const G4LogicalVolume* logicalVolume = touchable->GetVolume()->GetLogicalVolume();
  return logicalVolume != nullptr && logicalVolume->GetSensitiveDetector() != nullptr;
}

G4int SteppingAction::RoundChargeToInteger(G4double charge)
{
  return static_cast<G4int>(std::lround(charge / eplus));
}

}  // namespace B2
