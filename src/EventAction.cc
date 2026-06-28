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
/// \file B2/B2a/src/EventAction.cc
/// \brief Implementation of the B2::EventAction class

#include "EventAction.hh"
#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4SDManager.hh"
#include "TrackerHit.hh"

namespace B2
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

EventAction::EventAction()
 : G4UserEventAction(),
   fTotalSegments(6)
{
  fEdepSeg.resize(fTotalSegments, 0.);
  fIonEdepSeg.resize(fTotalSegments, 0.);
  fElectronEdepSeg.resize(fTotalSegments, 0.);
  fEnterBeta.resize(fTotalSegments, 0.);
  fEnterXSeg.resize(fTotalSegments, 0.);
  fEnterYSeg.resize(fTotalSegments, 0.);
  fQEnterSeg.resize(fTotalSegments, -1);
  fQExitSeg.resize(fTotalSegments, -1);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

EventAction::~EventAction() {}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void EventAction::BeginOfEventAction(const G4Event*)
{
  // 每事件清零
  for (G4int i = 0; i < fTotalSegments; ++i) {
    fEdepSeg[i] = 0.;
    fIonEdepSeg[i] = 0.;
    fElectronEdepSeg[i] = 0.;
    fEnterBeta[i] = 0.;
    fEnterXSeg[i] = 0.;
    fEnterYSeg[i] = 0.;
    fQEnterSeg[i] = -1;
    fQExitSeg[i] = -1;
  }

  // 获取 HCID（只做一次）
  if (fTrackerHCIDs.empty()) {
    auto sdManager = G4SDManager::GetSDMpointer();

    for (G4int i = 0; i < fTotalSegments; ++i) {
      G4String hcName = "TrackerHitsCollection_" + std::to_string(i);
      G4int hcID = sdManager->GetCollectionID(hcName);

      if (hcID == -1) {
        G4cerr << "Warning: " << hcName << " not found!" << G4endl;
      }

      fTrackerHCIDs.push_back(hcID);
    }
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void EventAction::EndOfEventAction(const G4Event* event)
{
  auto hcOfThisEvent = event->GetHCofThisEvent();
  if (!hcOfThisEvent) return;

  // ===== 全局变量 =====
  G4double enterEnergy = 0.;
  G4double exitEnergy  = 0.;
  G4int Z = 0;
  G4int A = 0;

  // ===== 遍历每个 segment =====
  for (G4int segID = 0; segID < fTotalSegments; ++segID) {

    G4int hcID = fTrackerHCIDs[segID];
    if (hcID < 0) continue;

    auto hc = static_cast<TrackerHitsCollection*>(hcOfThisEvent->GetHC(hcID));
    if (!hc) continue;

    for (size_t i = 0; i < hc->GetSize(); ++i) {

      auto hit = (*hc)[i];

      // ===== 分段能量 =====
      fEdepSeg[segID]        += hit->GetEdep();
      fIonEdepSeg[segID]     += hit->GetIonEdep();
      fElectronEdepSeg[segID] += hit->GetElectronEdep();
      fEnterBeta[segID] = hit->GetEnterBeta();

      // 记录位置
      // fEnterXSeg[segID] = hit->GetEnterX();
      // fEnterYSeg[segID] = hit->GetEnterY();

      // 记录电荷状态
      fQEnterSeg[segID] = hit->GetQEnter();
      fQExitSeg[segID] = hit->GetQExit();
      if (hit->GetNChargeChanges() > fNChargeChanges) {
        fNChargeChanges = hit->GetNChargeChanges();
      }

      // ===== 第一个 segment =====
      if (segID == 0) {
        if (hit->GetEnterEnergy() > 0.)
          enterEnergy = hit->GetEnterEnergy();

        Z = hit->GetParticleZ();
        A = hit->GetParticleA();
      }
   
      

      // ===== 最后一个 segment =====
      if (segID == fTotalSegments - 1) {
        if (hit->GetExitEnergy() > 0.)
          exitEnergy = hit->GetExitEnergy();
      }
    }
  }

  // ===== 写入 ROOT =====
  auto analysisManager = G4AnalysisManager::Instance();
  G4int eventID = event->GetEventID();

  analysisManager->FillNtupleIColumn(0, 0, eventID);
  analysisManager->FillNtupleDColumn(0, 1, Z);
  analysisManager->FillNtupleDColumn(0, 2, A);
  analysisManager->FillNtupleDColumn(0, 3, enterEnergy);
  analysisManager->FillNtupleDColumn(0, 4, exitEnergy);

  // ===== Edep =====
  analysisManager->FillNtupleDColumn(0, 5,  fEdepSeg[0]);
  analysisManager->FillNtupleDColumn(0, 6,  fEdepSeg[1]);
  analysisManager->FillNtupleDColumn(0, 7,  fEdepSeg[2]);
  analysisManager->FillNtupleDColumn(0, 8,  fEdepSeg[3]);
  analysisManager->FillNtupleDColumn(0, 9,  fEdepSeg[4]);
  analysisManager->FillNtupleDColumn(0, 10, fEdepSeg[5]);

  // ===== Ion =====
  analysisManager->FillNtupleDColumn(0, 11, fIonEdepSeg[0]);
  analysisManager->FillNtupleDColumn(0, 12, fIonEdepSeg[1]);
  analysisManager->FillNtupleDColumn(0, 13, fIonEdepSeg[2]);
  analysisManager->FillNtupleDColumn(0, 14, fIonEdepSeg[3]);
  analysisManager->FillNtupleDColumn(0, 15, fIonEdepSeg[4]);
  analysisManager->FillNtupleDColumn(0, 16, fIonEdepSeg[5]);

  // ===== Electron =====
  analysisManager->FillNtupleDColumn(0, 17, fElectronEdepSeg[0]);
  analysisManager->FillNtupleDColumn(0, 18, fElectronEdepSeg[1]);
  analysisManager->FillNtupleDColumn(0, 19, fElectronEdepSeg[2]);
  analysisManager->FillNtupleDColumn(0, 20, fElectronEdepSeg[3]);
  analysisManager->FillNtupleDColumn(0, 21, fElectronEdepSeg[4]);
  analysisManager->FillNtupleDColumn(0, 22, fElectronEdepSeg[5]);

    // ===== Beta =====
  // analysisManager->FillNtupleDColumn(0, 23, fEnterBeta[0]);
  // analysisManager->FillNtupleDColumn(0, 24, fEnterBeta[1]);
  // analysisManager->FillNtupleDColumn(0, 25, fEnterBeta[2]);
  // analysisManager->FillNtupleDColumn(0, 26, fEnterBeta[3]);
  // analysisManager->FillNtupleDColumn(0, 27, fEnterBeta[4]);
  // analysisManager->FillNtupleDColumn(0, 28, fEnterBeta[5]);
  // 记录位置
// analysisManager->FillNtupleDColumn(0, 29, fEnterXSeg[0]);
// analysisManager->FillNtupleDColumn(0, 30, fEnterXSeg[1]);
// analysisManager->FillNtupleDColumn(0, 31, fEnterXSeg[2]);
// analysisManager->FillNtupleDColumn(0, 32, fEnterXSeg[3]);
// analysisManager->FillNtupleDColumn(0, 33, fEnterXSeg[4]);
// analysisManager->FillNtupleDColumn(0, 34, fEnterXSeg[5]);
// analysisManager->FillNtupleDColumn(0, 35, fEnterYSeg[0]);
// analysisManager->FillNtupleDColumn(0, 36, fEnterYSeg[1]);
// analysisManager->FillNtupleDColumn(0, 37, fEnterYSeg[2]);
// analysisManager->FillNtupleDColumn(0, 38, fEnterYSeg[3]);
// analysisManager->FillNtupleDColumn(0, 39, fEnterYSeg[4]);
// analysisManager->FillNtupleDColumn(0, 40, fEnterYSeg[5]);

analysisManager->FillNtupleDColumn(0, 23, InitialEnergy);

analysisManager->FillNtupleIColumn(0, 24, fQEnterSeg[0]);
  analysisManager->FillNtupleIColumn(0, 25, fQEnterSeg[1]);
  analysisManager->FillNtupleIColumn(0, 26, fQEnterSeg[2]);
  analysisManager->FillNtupleIColumn(0, 27, fQEnterSeg[3]);
  analysisManager->FillNtupleIColumn(0, 28, fQEnterSeg[4]);
  analysisManager->FillNtupleIColumn(0, 29, fQEnterSeg[5]);
  analysisManager->FillNtupleIColumn(0, 30, fQExitSeg[0]);
  analysisManager->FillNtupleIColumn(0, 31, fQExitSeg[1]);
  analysisManager->FillNtupleIColumn(0, 32, fQExitSeg[2]);
  analysisManager->FillNtupleIColumn(0, 33, fQExitSeg[3]);
  analysisManager->FillNtupleIColumn(0, 34, fQExitSeg[4]);
  analysisManager->FillNtupleIColumn(0, 35, fQExitSeg[5]);
  analysisManager->FillNtupleIColumn(0, 36, fQExitSeg[5]);
  analysisManager->FillNtupleIColumn(0, 37, fNChargeChanges);

  analysisManager->AddNtupleRow();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

} // namespace B2
