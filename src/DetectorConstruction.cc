//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
/// \file B2/B2a/src/DetectorConstruction.cc
/// \brief Implementation of the B2a::DetectorConstruction class

#include "DetectorConstruction.hh"

#include "DetectorMessenger.hh"
#include "TrackerSD.hh"

#include "G4AutoDelete.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4GeometryManager.hh"
#include "G4GeometryTolerance.hh"
#include "G4GlobalMagFieldMessenger.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SDManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"
#include "G4RunManager.hh"
#include "EventAction.hh"
using namespace B2;
namespace B2a
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4ThreadLocal G4GlobalMagFieldMessenger* DetectorConstruction::fMagFieldMessenger = nullptr;

DetectorConstruction::DetectorConstruction()
{
  fMessenger = new DetectorMessenger(this);

  fDetectorName = "F3";

// parameter values of the detector
if(fDetectorName == "F3"){
  fICsizeX = 260 * mm;
  fICsizeY = 180 * mm;
  fICsizeZ = 670 * mm;
  fCylRadius = 40.0 * mm;
  fCylLength = 6 * 92.0 * mm;
  fNbOfSegments = 6;
}
if(fDetectorName == "F7"){
  fICsizeX = 334 * mm;   
  fICsizeY = 334 * mm;  
  fICsizeZ = 586 * mm;  
  fCylRadius = 100.0 * mm;   
  fCylLength = 408.0 * mm;   
  fNbOfSegments = 6;
}
if(fDetectorName == "F8"){
  fICsizeX = 334 * mm;   
  fICsizeY = 334 * mm;  
  fICsizeZ = 670 * mm;  
  fCylRadius = 60.0 * mm;   
  fCylLength = 560.0 * mm;   
  fNbOfSegments = 6;
}
if(fDetectorName == "F11"){
  fICsizeX = 396 * mm;
fICsizeY = 285 * mm;
fICsizeZ = 660 * mm;
fElectrodeX = 240 * mm;
fElectrodeY = 150 * mm;
fElectrodeZ = 450 * mm;
 fNbOfSegments = 6;
}
  fLogicIC = nullptr;
  fLogicCylinder = nullptr;
  fScoringVolume = nullptr;
  fICMaterial = nullptr;
  fCylinderMaterial = nullptr;
  fStepLimit = nullptr;
  fCheckOverlaps = true;
// segmentation parameters

  
  fSegmentLength = fCylLength / fNbOfSegments;
  fSegmentSpacing = fSegmentLength; 


  fLogicSegment = new G4LogicalVolume*[fNbOfSegments];
 fSegmentSDNames = new G4String[fNbOfSegments];  // 新增
  for (G4int i = 0; i < fNbOfSegments; ++i) {
    fLogicSegment[i] = nullptr;
    fSegmentSDNames[i] = "/SegmentSD_" + std::to_string(i);  // 为每个分段创建独立的SD名称
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

DetectorConstruction::~DetectorConstruction()
{
  delete [] fLogicSegment;
  delete [] fSegmentSDNames; 
  delete fStepLimit;
  delete fMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  // Define materials
  DefineMaterials();

  // Define volumes
  return DefineVolumes();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::DefineMaterials()
{

  G4NistManager* nistManager = G4NistManager::Instance();
  nistManager->FindOrBuildMaterial("G4_AIR");
  G4double density_P10 = 1.5632 * mg / cm3;
  G4double density_Xe = 2.86 * mg / cm3; 
  G4double temperature = 293.15 * kelvin;
  if(fDetectorName == "F3" || fDetectorName == "F8" || fDetectorName == "F11"){
pressure = 1.0 * atmosphere;
  }
else if(fDetectorName == "F7"){
pressure = 0.8816 * atmosphere;
  }

  G4Material* P10 = new G4Material("P10", density_P10, 2, kStateGas, temperature, pressure);
  P10->AddMaterial(nistManager->FindOrBuildMaterial("G4_Ar"), 0.9);
  P10->AddMaterial(nistManager->FindOrBuildMaterial("G4_METHANE"), 0.1);

  G4Material* Xe = new G4Material("Xe", density_Xe, 2, kStateGas, temperature, pressure);
  Xe->AddMaterial(nistManager->FindOrBuildMaterial("G4_Xe"), 0.7);
  Xe->AddMaterial(nistManager->FindOrBuildMaterial("G4_METHANE"), 0.3);

if(fDetectorName == "F3" || fDetectorName == "F8" || fDetectorName == "F11"){
fICMaterial = P10;
  fCylinderMaterial = P10;
}
if(fDetectorName == "F7"){
fICMaterial = Xe;
  fCylinderMaterial = Xe;
}
  // Print materials
  G4cout << "Created materials:" << G4endl;
  G4cout << "  IC Material: " << fICMaterial->GetName() << G4endl;
  G4cout << "  Cylinder Material: " << fCylinderMaterial->GetName() << G4endl;
  G4cout << *(G4Material::GetMaterialTable()) << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::DefineVolumes()
{
  G4Material* air = G4Material::GetMaterial("G4_AIR");
// World
G4double worldSize = 1.2 * std::max({fICsizeX, fICsizeY, fICsizeZ});
G4GeometryManager::GetInstance()->SetWorldMaximumExtent(worldSize);
auto worldS = new G4Box("World",
                          worldSize / 2,
                          worldSize / 2,
                          worldSize / 2);
  auto worldLV = new G4LogicalVolume(worldS,
                                     air,
                                     "World");
auto worldPV = new G4PVPlacement(nullptr,
                                   G4ThreeVector(),
                                   worldLV,
                                   "World",
                                   nullptr,
                                   false,
                                   0,
                                   fCheckOverlaps);
// Ionization Chamber
  auto solidIC = new G4Box("IonizationChamber",
                           0.5 * fICsizeX,
                           0.5 * fICsizeY,
                           0.5 * fICsizeZ);
  fLogicIC = new G4LogicalVolume(solidIC,
                                 fICMaterial,
                                 "logicIC");
new G4PVPlacement(nullptr,
                    G4ThreeVector(0, 0, 0),
                    fLogicIC,
                    "physIC",
                    worldLV,
                    false,
                    0,
                    fCheckOverlaps);
  // Cylinder
  if(fDetectorName == "F3" || fDetectorName == "F7" || fDetectorName == "F8"){
G4double firstPosZ = -fCylLength / 2.0 + fSegmentLength / 2.0;
  G4double halfSegmentLen = 0.5 * fSegmentLength;
  G4VisAttributes segmentVisAtt(G4Colour::Yellow());
   for (G4int copyNo = 0; copyNo < fNbOfSegments; copyNo++) {
    G4double zPos = firstPosZ + copyNo * fSegmentSpacing;
    G4String solidName = "SegmentSolid_" + std::to_string(copyNo);
    auto solidSegment = new G4Tubs(solidName,
                                   0.0,
                                   fCylRadius,
                                   halfSegmentLen,
                                   0.0,
                                   360.0 * deg);
  G4String logicName = "SegmentLV_" + std::to_string(copyNo);
    fLogicSegment[copyNo] = new G4LogicalVolume(solidSegment,
                                                fCylinderMaterial,
                                                logicName);
fLogicSegment[copyNo]->SetVisAttributes(segmentVisAtt);
G4String physName = "SegmentPV_" + std::to_string(copyNo);
    new G4PVPlacement(nullptr,
                      G4ThreeVector(0.0, 0.0, zPos),
                      fLogicSegment[copyNo],
                      physName,
                      fLogicIC,
                      false,
                      copyNo,        // 拷贝编号，用于区分
                      fCheckOverlaps);
    }
  }
if(fDetectorName == "F11"){
  G4double fSegmentLength = fElectrodeZ / fNbOfSegments;

G4double firstPosZ = -fElectrodeZ/2.0 + fSegmentLength/2.0;

G4VisAttributes segmentVisAtt(G4Colour::Yellow());

for (G4int copyNo = 0; copyNo < fNbOfSegments; copyNo++) {
    G4double zPos = firstPosZ + copyNo * fSegmentLength;
    G4String solidName =
        "SegmentSolid_" + std::to_string(copyNo);
    auto solidSegment =
        new G4Box(
            solidName,
            fElectrodeX/2.0,      // X半长 = 120 mm
            fElectrodeY/2.0,      // Y半长 = 75 mm
            fSegmentLength/2.0    // Z半长 = 37.5 mm
        );
    G4String logicName = "SegmentLV_" + std::to_string(copyNo);
    fLogicSegment[copyNo] =
        new G4LogicalVolume(
            solidSegment,
            fCylinderMaterial,
            logicName);

    fLogicSegment[copyNo]->SetVisAttributes(segmentVisAtt);
    G4String physName =
        "SegmentPV_" + std::to_string(copyNo);
    new G4PVPlacement(
        nullptr,
        G4ThreeVector(0.0, 0.0, zPos),
        fLogicSegment[copyNo],
        physName,
        fLogicIC,
        false,
        copyNo,
        fCheckOverlaps);
}
}
///////////
  G4VisAttributes boxVisAtt(G4Colour::Cyan());
  G4VisAttributes cylinderVisAtt(G4Colour::Yellow());
  G4VisAttributes worldVisAtt(G4Colour::White());
  
  worldLV->SetVisAttributes(worldVisAtt);
   fLogicIC->SetVisAttributes(boxVisAtt);
  // fLogicCylinder->SetVisAttributes(cylinderVisAtt);

  
  return worldPV;
  }


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::ConstructSDandField()
{
  // Sensitive detectors
auto eventAction =
  const_cast<B2::EventAction*>(
    static_cast<const B2::EventAction*>(
      G4RunManager::GetRunManager()->GetUserEventAction()
    )
  );

for (G4int i = 0; i < fNbOfSegments; ++i) {
    G4String sdName = fSegmentSDNames[i];
    // 每个分段使用相同的 TrackerSD 类型，但不同的实例和名称
    auto trackerSD = new TrackerSD(sdName, 
                                   "TrackerHitsCollection_" + std::to_string(i), 
                                   eventAction,
                                   i);  // 传入分段ID
    G4SDManager::GetSDMpointer()->AddNewDetector(trackerSD);
    
    // 将每个分段的逻辑体积设置为敏感探测器
    if (fLogicSegment[i]) {
      SetSensitiveDetector(fLogicSegment[i], trackerSD);
    }
  }

  // Print detector construction summary
  G4SDManager* sdManager = G4SDManager::GetSDMpointer();
  G4cout << G4endl << "===== Detector Construction Summary =====" << G4endl;
  G4cout << "Ionization Chamber: " << fICsizeX / cm << " x " 
         << fICsizeY / cm << " x " << fICsizeZ / cm << " cm" << G4endl;
  G4cout << "Gas Cylinder: radius = " << fCylRadius / cm 
         << " cm, length = " << fCylLength / cm << " cm" 
         << " SegmentLength = " << fSegmentLength / cm << " cm" << G4endl;
  G4cout << "IC Material: " << fICMaterial->GetName() << G4endl;
  G4cout << "Cylinder Material: " << fCylinderMaterial->GetName() << G4endl;
 G4cout << "Sensitive Detectors: " << G4endl;
for (G4int i = 0; i < fNbOfSegments; ++i) {
    G4cout << "  - " << fSegmentSDNames[i] << G4endl;
}
G4cout << "==========================================" << G4endl << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetICMaterial(G4String materialName)
{
  G4NistManager* nistManager = G4NistManager::Instance();
  
  G4Material* newMaterial = nullptr;
newMaterial = G4Material::GetMaterial(materialName);
 
  if (newMaterial && fLogicIC) {
    fLogicIC->SetMaterial(newMaterial);
    G4cout << G4endl << "----> Ionization chamber material set to: " 
           << newMaterial->GetName() << G4endl;
  } else {
    G4cout << G4endl << "--> WARNING: Material " << materialName 
           << " not found or logic volume not ready" << G4endl;
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetCylinderMaterial(G4String materialName)
{
  G4NistManager* nistManager = G4NistManager::Instance();
  G4Material* newMaterial = nullptr;
newMaterial = G4Material::GetMaterial(materialName);

  // 遍历所有分段，设置相同材料（全局）
  for (G4int i = 0; i < fNbOfSegments; ++i) {
    if (fLogicSegment[i]) {
      fLogicSegment[i]->SetMaterial(newMaterial);
    }
  }
  fCylinderMaterial = newMaterial;

  G4cout << G4endl << "----> Cylinder gas material set to: " << newMaterial->GetName()
         << " (applied to all " << fNbOfSegments << " segments)" << G4endl;
}
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
void DetectorConstruction::SetMaxStep(G4double maxStep)
{
  if ((fStepLimit) && (maxStep > 0.)) fStepLimit->SetMaxAllowedStep(maxStep);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetCheckOverlaps(G4bool checkOverlaps)
{
  fCheckOverlaps = checkOverlaps;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}  // namespace B2a
