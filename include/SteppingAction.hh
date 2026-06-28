#ifndef B2SteppingAction_h
#define B2SteppingAction_h 1

#include "ChargeStateTable.hh"

#include "G4UserSteppingAction.hh"
#include "globals.hh"
#include "G4ThreeVector.hh"

class G4Step;
class G4Material;


namespace B2
{

class SteppingAction : public G4UserSteppingAction
{
  public:
    SteppingAction();
    ~SteppingAction() override = default;

    void UserSteppingAction(const G4Step* step) override;

  private:
    double GetMeanFreePathCm(G4int projectileZ,
                             G4double energyMeVu,
                             G4int fromDQ,
                             G4int toDQ,
                             const G4Material* material);

    static G4bool IsInSensitiveDetector(const G4Step* step);
    static G4int RoundChargeToInteger(G4double charge);

    ChargeStateTable fChargeStateTable;
};

}  // namespace B2

#endif
