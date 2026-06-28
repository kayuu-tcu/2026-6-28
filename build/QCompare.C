#include <cstring>
#include <vector>

double ChargePercent(TTree* tree,
                     int z,
                     int seg,
                     int dq,
                     const char* branchPrefix)
{
    const int dqMax = 6;
    const Long64_t total =
        tree->GetEntries(Form("Z == %d && %s%d >= %d && %s%d <= %d",
                              z, branchPrefix, seg, z - dqMax, branchPrefix, seg, z));
    if (total <= 0) {
        return -1.0;
    }

    const Long64_t selected =
        tree->GetEntries(Form("Z == %d && %s%d == %d",
                              z, branchPrefix, seg, z - dq));
    return 100.0 * selected / total;
}

TTree* OpenTree(const char* filename, TFile*& file)
{
    file = TFile::Open(filename);
    if (file == nullptr || file->IsZombie()) {
        Error("QCompare", "Cannot open file: %s", filename);
        return nullptr;
    }

    TTree* tree = (TTree*)file->Get("tree");
    if (tree == nullptr) {
        Error("QCompare", "Cannot find TTree named tree in %s", filename);
        file->Close();
        file = nullptr;
        return nullptr;
    }

    return tree;
}

TGraph* BuildZGraph(TTree* tree,
                    int dq,
                    int seg,
                    int zMin,
                    int zMax,
                    const char* branchPrefix)
{
    std::vector<double> zValues;
    std::vector<double> percentages;

    for (int z = zMin; z <= zMax; ++z) {
        const double percentage = ChargePercent(tree, z, seg, dq, branchPrefix);
        if (percentage < 0.0) {
            continue;
        }

        zValues.push_back(z);
        percentages.push_back(percentage);
    }

    if (zValues.empty()) {
        return nullptr;
    }

    return new TGraph(zValues.size(), &zValues[0], &percentages[0]);
}

TGraph* BuildSegmentGraph(TTree* tree,
                          int z,
                          int dq,
                          const char* branchPrefix)
{
    const int nSeg = 6;
    std::vector<double> segments;
    std::vector<double> percentages;

    for (int seg = 0; seg < nSeg; ++seg) {
        const double percentage = ChargePercent(tree, z, seg, dq, branchPrefix);
        if (percentage < 0.0) {
            continue;
        }

        segments.push_back(seg);
        percentages.push_back(percentage);
    }

    if (segments.empty()) {
        return nullptr;
    }

    return new TGraph(segments.size(), &segments[0], &percentages[0]);
}

void StyleGraph(TGraph* graph, int color, int markerStyle)
{
    graph->SetMarkerColor(color);
    graph->SetLineColor(color);
    graph->SetMarkerStyle(markerStyle);
    graph->SetMarkerSize(1.1);
    graph->SetLineWidth(2);
}

void QCompare(int dq = 0,
              int zForSegmentPlot = 60,
              int segForZPlot = 5,
              const char* preqFile = "Edeposit_F3_250MeV_PreQ.root",
              const char* stepFile = "Edeposit_F3_250MeV.root",
              const char* preqBranch = "QExit",
              const char* stepBranch = "QEnter",
              int zMin = 25,
              int zMax = 60)
{
    TFile* preqTFile = nullptr;
    TFile* stepTFile = nullptr;
    TTree* preqTree = OpenTree(preqFile, preqTFile);
    TTree* stepTree = OpenTree(stepFile, stepTFile);
    if (preqTree == nullptr || stepTree == nullptr) {
        return;
    }

    gStyle->SetOptStat(0);

    TCanvas* c1 = new TCanvas("c_QCompare", "Charge-state comparison", 1200, 520);
    c1->Divide(2, 1);

    TGraph* preqZ = BuildZGraph(preqTree, dq, segForZPlot, zMin, zMax, preqBranch);
    TGraph* stepZ = BuildZGraph(stepTree, dq, segForZPlot, zMin, zMax, stepBranch);

    c1->cd(1);
    gPad->SetGrid();
    if (preqZ != nullptr && stepZ != nullptr) {
        StyleGraph(preqZ, kRed, 20);
        StyleGraph(stepZ, kBlue, 21);
        preqZ->SetTitle(Form("Z-Q=%d at seg%d;Z;Percentage (%%)", dq, segForZPlot));
        preqZ->SetMinimum(0.0);
        preqZ->SetMaximum(105.0);
        preqZ->Draw("ALP");
        stepZ->Draw("LP same");

        TLegend* leg = new TLegend(0.52, 0.16, 0.88, 0.34);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(preqZ, Form("PreQ %s%d", preqBranch, segForZPlot), "lp");
        leg->AddEntry(stepZ, Form("Step %s%d", stepBranch, segForZPlot), "lp");
        leg->Draw();
    }

    TGraph* preqSeg = BuildSegmentGraph(preqTree, zForSegmentPlot, dq, preqBranch);
    TGraph* stepSeg = BuildSegmentGraph(stepTree, zForSegmentPlot, dq, stepBranch);

    c1->cd(2);
    gPad->SetGrid();
    if (preqSeg != nullptr && stepSeg != nullptr) {
        StyleGraph(preqSeg, kRed, 20);
        StyleGraph(stepSeg, kBlue, 21);
        preqSeg->SetTitle(Form("Z=%d, Z-Q=%d;Segment;Percentage (%%)",
                               zForSegmentPlot, dq));
        preqSeg->SetMinimum(0.0);
        preqSeg->SetMaximum(105.0);
        preqSeg->Draw("ALP");
        preqSeg->GetXaxis()->SetLimits(-0.5, 5.5);
        stepSeg->Draw("LP same");

        TLegend* leg = new TLegend(0.52, 0.16, 0.88, 0.34);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(preqSeg, Form("PreQ %s", preqBranch), "lp");
        leg->AddEntry(stepSeg, Form("Step %s", stepBranch), "lp");
        leg->Draw();
    }

    printf("\nQ comparison: Z-Q=%d\n", dq);
    printf("PreQ file: %s, branch: %s\n", preqFile, preqBranch);
    printf("Step file: %s, branch: %s\n", stepFile, stepBranch);
    printf("Left: seg%d vs Z. Right: Z=%d vs segment.\n",
           segForZPlot, zForSegmentPlot);
}
