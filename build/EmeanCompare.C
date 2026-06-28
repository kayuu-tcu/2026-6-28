#include <cstring>
#include <vector>

const int kEmeanCompareDefaultZMin = 25;
const int kEmeanCompareDefaultZMax = 60;
const char* kEmeanCompareDefaultFiles[] = {
    "Edeposit_F3IC.root",
    "Edeposit_250MeV.root"
};

struct EmeanCompareData
{
    std::vector<double> z;
    std::vector<double> mean;
    std::vector<double> error;
};

EmeanCompareData GetEmeanCompareData(const char* filename,
                                     const char* tag,
                                     int zMin,
                                     int zMax)
{
    EmeanCompareData data;

    TFile* file = TFile::Open(filename);
    if (file == nullptr || file->IsZombie()) {
        Error("EmeanCompare", "Cannot open file: %s", filename);
        return data;
    }

    TTree* tree = (TTree*)file->Get("tree");
    if (tree == nullptr) {
        Error("EmeanCompare", "Cannot find TTree named tree in %s", filename);
        file->Close();
        return data;
    }

    tree->SetAlias("Edep_sum",
                   "Edep0 + Edep1 + Edep2 + Edep3 + Edep4 + Edep5");

    for (int z = zMin; z <= zMax; ++z) {
        TCut cut = Form("Z == %d", z);
        TString hname = Form("hmean_%s_%d", tag, z);
        hname.ReplaceAll(" ", "_");

        TH1D* h = new TH1D(hname, "", 1000, 0, 3000);
        tree->Draw(Form("Edep_sum>>%s", hname.Data()), cut, "goff");

        if (h->GetEntries() <= 0) {
            delete h;
            continue;
        }

        const double peak = h->GetBinCenter(h->GetMaximumBin());
        TString fname = Form("gausmean_%s_%d", tag, z);
        fname.ReplaceAll(" ", "_");

        TF1* gaus = new TF1(fname, "gaus", peak - 50, peak + 50);
        gaus->SetParameters(h->GetMaximum(), peak, 5.0);
        h->Fit(gaus, "QRLN");

        const double mean = gaus->GetParameter(1);
        const double meanErr = gaus->GetParError(1);

        if (mean > 0.0) {
            data.z.push_back(z);
            data.mean.push_back(mean);
            data.error.push_back(meanErr);
        }

        delete gaus;
        delete h;
    }

    file->Close();
    return data;
}

void DrawEmeanCompare(int zMin,
                      int zMax,
                      const char* const files[],
                      int nFiles)
{
    gStyle->SetOptStat(0);

    TCanvas* c1 = new TCanvas("c_EmeanCompare",
                              "Mean Energy Deposition Comparison",
                              900,
                              650);
    c1->SetGrid();
    c1->SetRightMargin(0.30);

    const int colors[] = {
        kRed, kBlue, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kBlack
    };
    const int markerStyles[] = {20, 21, 22, 23, 24, 25, 26};
    const int nStyles = 7;

    TLegend* leg = new TLegend(0.72, 0.60, 0.98, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);

    bool hasGraph = false;
    int drawnIndex = 0;

    for (int i = 0; i < nFiles; ++i) {
        if (files[i] == nullptr || strlen(files[i]) == 0) {
            continue;
        }

        TString label = Form("File %d", i + 1);
        EmeanCompareData data =
            GetEmeanCompareData(files[i], label.Data(), zMin, zMax);
        if (data.z.empty()) {
            Warning("EmeanCompare", "Skip empty dataset: %s", files[i]);
            continue;
        }

        TGraphErrors* graph =
            new TGraphErrors(data.z.size(),
                             &data.z[0],
                             &data.mean[0],
                             nullptr,
                             &data.error[0]);

        graph->SetTitle("Mean Energy Deposition Comparison;Z;Mean Edep_{sum}");
        graph->SetMinimum(0.0);
        graph->SetMarkerStyle(markerStyles[drawnIndex % nStyles]);
        graph->SetMarkerColor(colors[drawnIndex % nStyles]);
        graph->SetLineColor(colors[drawnIndex % nStyles]);
        graph->SetLineWidth(2);

        if (!hasGraph) {
            graph->Draw("AP");
            graph->GetXaxis()->SetLimits(zMin, zMax);
            hasGraph = true;
        } else {
            graph->Draw("P same");
        }

        TString legendLabel = Form("%s: %s", label.Data(), files[i]);
        leg->AddEntry(graph, legendLabel.Data(), "lp");
        ++drawnIndex;
    }

    if (!hasGraph) {
        Error("EmeanCompare", "No data to draw");
        delete leg;
        return;
    }

    leg->Draw();
}

void EmeanCompare()
{
    DrawEmeanCompare(kEmeanCompareDefaultZMin,
                     kEmeanCompareDefaultZMax,
                     kEmeanCompareDefaultFiles,
                     sizeof(kEmeanCompareDefaultFiles) / sizeof(kEmeanCompareDefaultFiles[0]));
}

void EmeanCompare(int zMin,
                  int zMax,
                  const char* file1,
                  const char* file2 = "",
                  const char* file3 = "",
                  const char* file4 = "")
{
    const char* files[] = {file1, file2, file3, file4};
    DrawEmeanCompare(zMin, zMax, files, sizeof(files) / sizeof(files[0]));
}
