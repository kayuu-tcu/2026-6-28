#include <cmath>
#include <cstring>
#include <vector>

const int kEsigaCompareDefaultZMin = 25;
const int kEsigaCompareDefaultZMax = 60;
const char* kEsigaCompareDefaultFiles[] = {
    "Edeposit_160MeV.root",
    "Edeposit_200MeV.root",
    "Edeposit_250MeV.root",
    "Edeposit_F3_300MeV.root"
};

struct EsigaCompareData
{
    std::vector<double> z;
    std::vector<double> resolution;
    std::vector<double> error;
};

EsigaCompareData GetEsigaCompareData(const char* filename,
                                     const char* tag,
                                     int zMin,
                                     int zMax)
{
    EsigaCompareData data;

    TFile* file = TFile::Open(filename);
    if (file == nullptr || file->IsZombie()) {
        Error("EsigaCompare", "Cannot open file: %s", filename);
        return data;
    }

    TTree* tree = (TTree*)file->Get("tree");
    if (tree == nullptr) {
        Error("EsigaCompare", "Cannot find TTree named tree in %s", filename);
        file->Close();
        return data;
    }

    tree->SetAlias("Edep_sum",
                   "Edep0 + Edep1 + Edep2 + Edep3 + Edep4 + Edep5");

    for (int z = zMin; z <= zMax; ++z) {
        TCut cut = Form("Z == %d", z);
        TString hname = Form("h_%s_%d", tag, z);
        hname.ReplaceAll(" ", "_");

        TH1D* h = new TH1D(hname, "", 1000, 0, 3000);
        tree->Draw(Form("Edep_sum>>%s", hname.Data()), cut, "goff");

        if (h->GetEntries() <= 0) {
            delete h;
            continue;
        }

        const double peak = h->GetBinCenter(h->GetMaximumBin());
        TString fname = Form("gaus_%s_%d", tag, z);
        fname.ReplaceAll(" ", "_");

        TF1* gaus = new TF1(fname, "gaus", peak - 50, peak + 50);
        gaus->SetParameters(h->GetMaximum(), peak, 5.0);
        h->Fit(gaus, "QRLN");

        const double mean = gaus->GetParameter(1);
        const double sigma = gaus->GetParameter(2);
        const double meanErr = gaus->GetParError(1);
        const double sigmaErr = gaus->GetParError(2);

        if (mean > 0.0 && sigma > 0.0) {
            const double resolution = (sigma / mean) * 100.0;
            const double resolutionErr =
                resolution * sqrt(pow(sigmaErr / sigma, 2) + pow(meanErr / mean, 2));

            data.z.push_back(z);
            data.resolution.push_back(resolution);
            data.error.push_back(resolutionErr);
        }

        delete gaus;
        delete h;
    }

    file->Close();
    return data;
}

void DrawEsigaCompare(int zMin,
                      int zMax,
                      const char* const files[],
                      int nFiles)
{
    gStyle->SetOptStat(0);

    TCanvas* c1 = new TCanvas("c_EsigaCompare",
                              "Energy Resolution Comparison",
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
        EsigaCompareData data =
            GetEsigaCompareData(files[i], label.Data(), zMin, zMax);
        if (data.z.empty()) {
            Warning("EsigaCompare", "Skip empty dataset: %s", files[i]);
            continue;
        }

        TGraphErrors* graph =
            new TGraphErrors(data.z.size(),
                             &data.z[0],
                             &data.resolution[0],
                             nullptr,
                             &data.error[0]);

        graph->SetTitle("Energy Resolution Comparison;Z;Resolution (%)");
        graph->SetMinimum(0.0);
        graph->SetMaximum(2.0);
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
        Error("EsigaCompare", "No data to draw");
        delete leg;
        return;
    }

    leg->Draw();
}

void EsigaCompare()
{
    DrawEsigaCompare(kEsigaCompareDefaultZMin,
                     kEsigaCompareDefaultZMax,
                     kEsigaCompareDefaultFiles,
                     sizeof(kEsigaCompareDefaultFiles) / sizeof(kEsigaCompareDefaultFiles[0]));
}

void EsigaCompare(int zMin,
                  int zMax,
                  const char* file1,
                  const char* file2 = "",
                  const char* file3 = "",
                  const char* file4 = "")
{
    const char* files[] = {file1, file2, file3, file4};
    DrawEsigaCompare(zMin, zMax, files, sizeof(files) / sizeof(files[0]));
}
