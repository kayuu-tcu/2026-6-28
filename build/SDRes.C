#include <cmath>
#include <cstring>
#include <vector>

// ===== User settings: change these values first =====
const char* kSDResInputFile = "Edeposit_F3_250MeV.root";
const int kSDResZMin = 25;
const int kSDResZMax = 60;
const int kSDResMinEntries = 20;
const double kSDResFitRmsWidth = 2.5;
// ================================================

struct SDResPoint
{
    double sd = 0.0;
    double resolution = 0.0;
    double error = 0.0;
    double mean = 0.0;
    double sigma = 0.0;
    Long64_t entries = 0;
};

struct SDResData
{
    int z = 0;
    std::vector<double> sd;
    std::vector<double> resolution;
    std::vector<double> error;
};

TString SDResSafeName(const char* text)
{
    TString name = text;
    name.ReplaceAll("/", "_");
    name.ReplaceAll(".", "_");
    name.ReplaceAll("-", "_");
    name.ReplaceAll(" ", "_");
    return name;
}

TTree* SDResOpenTree(const char* filename, TFile*& file)
{
    file = TFile::Open(filename);
    if (file == nullptr || file->IsZombie()) {
        Error("SDRes", "Cannot open file: %s", filename);
        return nullptr;
    }

    TTree* tree = (TTree*)file->Get("tree");
    if (tree == nullptr) {
        Error("SDRes", "Cannot find TTree named tree in %s", filename);
        file->Close();
        file = nullptr;
        return nullptr;
    }

    return tree;
}

bool SDResGetDrawRange(TTree* tree,
                       const char* expression,
                       const TCut& cut,
                       double& xMin,
                       double& xMax,
                       Long64_t& entries)
{
    entries = tree->Draw(expression, cut, "goff");
    if (entries <= 0) {
        return false;
    }

    const double* values = tree->GetV1();
    xMin = values[0];
    xMax = values[0];

    for (Long64_t i = 1; i < entries; ++i) {
        if (values[i] < xMin) {
            xMin = values[i];
        }
        if (values[i] > xMax) {
            xMax = values[i];
        }
    }

    if (xMin == xMax) {
        const double pad = fabs(xMin) > 0.0 ? fabs(xMin) * 0.05 : 1.0;
        xMin -= pad;
        xMax += pad;
    } else {
        const double pad = 0.10 * (xMax - xMin);
        xMin -= pad;
        xMax += pad;
    }

    if (xMin < 0.0) {
        xMin = 0.0;
    }

    return xMax > xMin;
}

bool SDResFitOne(TTree* tree,
                 const char* filenameTag,
                 int z,
                 int sd,
                 int minEntries,
                 SDResPoint& point)
{
    TString branch = Form("Edep%d", sd);
    if (tree->GetBranch(branch.Data()) == nullptr) {
        Warning("SDRes", "Skip missing branch %s", branch.Data());
        return false;
    }

    const TCut cut = Form("Z == %d", z);
    double xMin = 0.0;
    double xMax = 0.0;
    Long64_t entries = 0;

    if (!SDResGetDrawRange(tree, branch.Data(), cut, xMin, xMax, entries)) {
        return false;
    }
    if (entries < minEntries) {
        Warning("SDRes", "Skip Z=%d SD=%d: only %lld entries", z, sd, entries);
        return false;
    }

    TString hname = Form("h_SDRes_%s_Z%d_SD%d", filenameTag, z, sd);
    hname = SDResSafeName(hname.Data());
    delete gROOT->FindObject(hname.Data());

    TH1D* h = new TH1D(hname.Data(), "", 300, xMin, xMax);
    tree->Draw(Form("%s>>%s", branch.Data(), hname.Data()), cut, "goff");

    if (h->GetEntries() < minEntries) {
        delete h;
        return false;
    }

    const double peak = h->GetBinCenter(h->GetMaximumBin());
    const double rms = h->GetRMS();
    const double binWidth = h->GetXaxis()->GetBinWidth(1);
    double fitHalfWidth = kSDResFitRmsWidth * rms;
    if (fitHalfWidth < 5.0 * binWidth) {
        fitHalfWidth = 5.0 * binWidth;
    }

    double fitMin = peak - fitHalfWidth;
    double fitMax = peak + fitHalfWidth;
    if (fitMin < xMin) {
        fitMin = xMin;
    }
    if (fitMax > xMax) {
        fitMax = xMax;
    }

    TString fname = Form("gaus_SDRes_%s_Z%d_SD%d", filenameTag, z, sd);
    fname = SDResSafeName(fname.Data());
    delete gROOT->FindObject(fname.Data());

    TF1* gaus = new TF1(fname.Data(), "gaus", fitMin, fitMax);
    gaus->SetParameters(h->GetMaximum(), peak, rms > 0.0 ? rms : binWidth);
    h->Fit(gaus, "QRLN");

    const double mean = gaus->GetParameter(1);
    const double sigma = fabs(gaus->GetParameter(2));
    const double meanErr = gaus->GetParError(1);
    const double sigmaErr = gaus->GetParError(2);

    bool ok = false;
    if (mean > 0.0 && sigma > 0.0 && meanErr >= 0.0 && sigmaErr >= 0.0) {
        point.sd = sd;
        point.resolution = (sigma / mean) * 100.0;
        point.error = point.resolution *
            sqrt(pow(sigmaErr / sigma, 2) + pow(meanErr / mean, 2));
        point.mean = mean;
        point.sigma = sigma;
        point.entries = entries;
        ok = true;
    }

    delete gaus;
    delete h;
    return ok;
}

SDResData SDResBuildZData(TTree* tree,
                          const char* filenameTag,
                          int z,
                          int minEntries)
{
    SDResData data;
    data.z = z;

    for (int sd = 0; sd < 6; ++sd) {
        SDResPoint point;
        if (!SDResFitOne(tree, filenameTag, z, sd, minEntries, point)) {
            continue;
        }

        data.sd.push_back(point.sd);
        data.resolution.push_back(point.resolution);
        data.error.push_back(point.error);

        printf("Z=%2d SD=%d entries=%lld mean=%.6g sigma=%.6g res=%.4f +/- %.4f %%\n",
               z,
               sd,
               point.entries,
               point.mean,
               point.sigma,
               point.resolution,
               point.error);
    }

    return data;
}

void SDRes(const char* filename = kSDResInputFile,
           int zMin = kSDResZMin,
           int zMax = kSDResZMax,
           int minEntries = kSDResMinEntries)
{
    TFile* file = nullptr;
    TTree* tree = SDResOpenTree(filename, file);
    if (tree == nullptr) {
        return;
    }
    tree->SetEstimate(tree->GetEntries() + 1);

    gStyle->SetOptStat(0);
    gStyle->SetPalette(kRainBow);

    TString filenameTag = SDResSafeName(filename);
    std::vector<SDResData> allData;
    double yMax = 0.0;

    for (int z = zMin; z <= zMax; ++z) {
        SDResData data = SDResBuildZData(tree, filenameTag.Data(), z, minEntries);
        if (data.sd.empty()) {
            continue;
        }

        for (size_t i = 0; i < data.resolution.size(); ++i) {
            const double y = data.resolution[i] + data.error[i];
            if (y > yMax) {
                yMax = y;
            }
        }

        allData.push_back(data);
    }

    if (allData.empty()) {
        Error("SDRes", "No usable Edep0-5 data in %s for Z=%d..%d",
              filename, zMin, zMax);
        file->Close();
        return;
    }

    TCanvas* c1 = new TCanvas("c_SDRes",
                              "Energy-loss resolution vs SD",
                              1000,
                              700);
    c1->SetGrid();
    c1->SetRightMargin(0.28);

    TMultiGraph* mg = new TMultiGraph();
    TLegend* leg = new TLegend(0.74, 0.10, 0.98, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(2);

    const int markerStyles[] = {20, 21, 22, 23, 24, 25, 26, 27, 28, 30};
    const int nMarkerStyles = sizeof(markerStyles) / sizeof(markerStyles[0]);
    const int nColors = gStyle->GetNumberOfColors();

    for (size_t i = 0; i < allData.size(); ++i) {
        SDResData& data = allData[i];
        TGraphErrors* graph =
            new TGraphErrors(data.sd.size(),
                             &data.sd[0],
                             &data.resolution[0],
                             nullptr,
                             &data.error[0]);

        const int paletteIndex =
            allData.size() > 1 ? (int)((nColors - 1.0) * i / (allData.size() - 1)) : 0;
        const int color = TColor::GetColorPalette(paletteIndex);
        graph->SetMarkerColor(color);
        graph->SetLineColor(color);
        graph->SetMarkerStyle(markerStyles[i % nMarkerStyles]);
        graph->SetMarkerSize(0.9);
        graph->SetLineWidth(2);

        mg->Add(graph, "LP");
        leg->AddEntry(graph, Form("Z=%d", data.z), "lp");
    }

    mg->SetTitle(Form("%s;SD index;Energy-loss resolution (%%)", filename));
    mg->SetMinimum(0.0);
    mg->SetMaximum(yMax > 0.0 ? 1.15 * yMax : 1.0);
    mg->Draw("A");
    mg->GetXaxis()->SetLimits(-0.5, 5.5);
    mg->GetXaxis()->SetNdivisions(6);
    leg->Draw();

    printf("\nDrawn %zu Z curves from %s. Empty Z/SD points were skipped.\n",
           allData.size(),
           filename);

    file->Close();
}
