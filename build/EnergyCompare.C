#include <cmath>
#include <cstring>
#include <vector>

const int kEnergyCompareDefaultZList[] = {25, 30, 35, 40, 45, 50, 55, 60};
const char* kEnergyCompareDefaultFiles[] = {
    "Edeposit_160MeV.root",
    "Edeposit_200MeV.root",
    "Edeposit_250MeV.root",
    "Edeposit_F3_300MeV.root"
};
const double kEnergyCompareDefaultEnergies[] = {
    160.0,
    200.0,
    250.0,
    300.0
};

struct EnergyComparePoint
{
    double energy = 0.0;
    double sigmaZ = 0.0;
    double sigmaZError = 0.0;
};

const char* EnergyCompareElementSymbol(int z)
{
    const char* symbols[] = {
        "",
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
        "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
        "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
        "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
        "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
        "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
        "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu"
    };

    if (z < 1 || z >= (int)(sizeof(symbols) / sizeof(symbols[0]))) {
        return "";
    }
    return symbols[z];
}

bool GetEnergyComparePoint(const char* filename,
                           double energy,
                           int z,
                           EnergyComparePoint& point)
{
    TFile* file = TFile::Open(filename);
    if (file == nullptr || file->IsZombie()) {
        Error("EnergyCompare", "Cannot open file: %s", filename);
        return false;
    }

    TTree* tree = (TTree*)file->Get("tree");
    if (tree == nullptr) {
        Error("EnergyCompare", "Cannot find TTree named tree in %s", filename);
        file->Close();
        return false;
    }

    tree->SetAlias("Edep_sum",
                   "Edep0 + Edep1 + Edep2 + Edep3 + Edep4 + Edep5");

    TString hname = Form("hEnergyCompare_%s_Z%d", filename, z);
    hname.ReplaceAll("/", "_");
    hname.ReplaceAll(".", "_");
    hname.ReplaceAll(" ", "_");

    TCut cut = Form("Z == %d", z);
    TH1D* h = new TH1D(hname, "", 1000, 0, 3000);
    tree->Draw(Form("Edep_sum>>%s", hname.Data()), cut, "goff");

    if (h->GetEntries() <= 0) {
        Warning("EnergyCompare", "No entries for Z=%d in %s", z, filename);
        delete h;
        file->Close();
        return false;
    }

    const double peak = h->GetBinCenter(h->GetMaximumBin());
    TString fname = Form("gausEnergyCompare_%s_Z%d", filename, z);
    fname.ReplaceAll("/", "_");
    fname.ReplaceAll(".", "_");
    fname.ReplaceAll(" ", "_");

    TF1* gaus = new TF1(fname, "gaus", peak - 50, peak + 50);
    gaus->SetParameters(h->GetMaximum(), peak, 5.0);
    h->Fit(gaus, "QRLN");

    const double mean = gaus->GetParameter(1);
    const double sigma = gaus->GetParameter(2);
    const double meanErr = gaus->GetParError(1);
    const double sigmaErr = gaus->GetParError(2);

    bool ok = false;
    if (mean > 0.0 && sigma > 0.0) {
        point.energy = energy;
        point.sigmaZ = 0.5 * z * (sigma / mean);
        point.sigmaZError =
            point.sigmaZ * sqrt(pow(sigmaErr / sigma, 2) + pow(meanErr / mean, 2));
        ok = true;
    }

    delete gaus;
    delete h;
    file->Close();
    return ok;
}

void DrawEnergyCompare(int z,
                       const char* const files[],
                       const double energies[],
                       int nFiles)
{
    gStyle->SetOptStat(0);

    std::vector<double> energy;
    std::vector<double> energyError;
    std::vector<double> sigmaZ;
    std::vector<double> sigmaZError;

    for (int i = 0; i < nFiles; ++i) {
        if (files[i] == nullptr || strlen(files[i]) == 0) {
            continue;
        }

        EnergyComparePoint point;
        if (!GetEnergyComparePoint(files[i], energies[i], z, point)) {
            continue;
        }

        energy.push_back(point.energy);
        energyError.push_back(0.0);
        sigmaZ.push_back(point.sigmaZ);
        sigmaZError.push_back(point.sigmaZError);
    }

    if (sigmaZ.empty()) {
        Error("EnergyCompare", "No data to draw");
        return;
    }

    TCanvas* c1 = new TCanvas("c_EnergyCompare",
                              "Energy vs Z Sigma",
                              850,
                              650);
    c1->SetGrid();

    TGraphErrors* graph =
        new TGraphErrors(energy.size(),
                         &energy[0],
                         &sigmaZ[0],
                         &energyError[0],
                         &sigmaZError[0]);

    TString title = Form("Z=%d", z);
    const char* symbol = EnergyCompareElementSymbol(z);
    if (strlen(symbol) > 0) {
        title = Form("Z=%d (%s)", z, symbol);
    }
    title += ";Energy (MeV/u);#sigma_{Z}";

    graph->SetTitle(title);
    graph->SetMarkerStyle(20);
    graph->SetMarkerColor(kBlue);
    graph->SetLineColor(kBlue);
    graph->SetLineWidth(2);
    graph->Draw("AP");
}

void DrawEnergyCompareAll(const int zList[],
                          int nZ,
                          const char* const files[],
                          const double energies[],
                          int nFiles)
{
    gStyle->SetOptStat(0);

    TCanvas* c1 = new TCanvas("c_EnergyCompare",
                              "Z Sigma vs Energy",
                              900,
                              650);
    c1->SetGrid();
    c1->SetRightMargin(0.30);

    const int colors[] = {
        kRed, kBlue, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2, kBlack, kViolet + 1
    };
    const int markerStyles[] = {20, 21, 22, 23, 24, 25, 26, 27};
    const int nStyles = 8;

    TLegend* leg = new TLegend(0.72, 0.55, 0.98, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);

    bool hasGraph = false;
    int drawnIndex = 0;

    for (int iz = 0; iz < nZ; ++iz) {
        const int z = zList[iz];
        std::vector<double> energy;
        std::vector<double> energyError;
        std::vector<double> sigmaZ;
        std::vector<double> sigmaZError;

        for (int i = 0; i < nFiles; ++i) {
            if (files[i] == nullptr || strlen(files[i]) == 0) {
                continue;
            }

            EnergyComparePoint point;
            if (!GetEnergyComparePoint(files[i], energies[i], z, point)) {
                continue;
            }

            energy.push_back(point.energy);
            energyError.push_back(0.0);
            sigmaZ.push_back(point.sigmaZ);
            sigmaZError.push_back(point.sigmaZError);
        }

        if (energy.empty()) {
            continue;
        }

        TGraphErrors* graph =
            new TGraphErrors(energy.size(),
                             &energy[0],
                             &sigmaZ[0],
                             &energyError[0],
                             &sigmaZError[0]);

        graph->SetTitle("Z Sigma vs Energy;Energy (MeV/u);#sigma_{Z}");
        graph->SetMinimum(0.0);
        graph->SetMaximum(0.5);
        graph->SetMarkerStyle(markerStyles[drawnIndex % nStyles]);
        graph->SetMarkerColor(colors[drawnIndex % nStyles]);
        graph->SetLineColor(colors[drawnIndex % nStyles]);
        graph->SetLineWidth(2);

        if (!hasGraph) {
            graph->Draw("AP");
            hasGraph = true;
        } else {
            graph->Draw("P same");
        }

        TString label = Form("Z=%d", z);
        const char* symbol = EnergyCompareElementSymbol(z);
        if (strlen(symbol) > 0) {
            label = Form("Z=%d (%s)", z, symbol);
        }
        leg->AddEntry(graph, label.Data(), "lp");
        ++drawnIndex;
    }

    if (!hasGraph) {
        Error("EnergyCompare", "No data to draw");
        delete leg;
        return;
    }

    leg->Draw();
}

bool EnergyCompareCheckDefaults(int& nFiles)
{
    nFiles = sizeof(kEnergyCompareDefaultFiles) / sizeof(kEnergyCompareDefaultFiles[0]);
    const int nEnergies =
        sizeof(kEnergyCompareDefaultEnergies) / sizeof(kEnergyCompareDefaultEnergies[0]);

    if (nFiles != nEnergies) {
        Error("EnergyCompare", "File count and energy count do not match");
        return false;
    }

    return true;
}

void EnergyCompare()
{
    int nFiles = 0;
    if (!EnergyCompareCheckDefaults(nFiles)) {
        return;
    }

    DrawEnergyCompareAll(kEnergyCompareDefaultZList,
                         sizeof(kEnergyCompareDefaultZList) / sizeof(kEnergyCompareDefaultZList[0]),
                         kEnergyCompareDefaultFiles,
                         kEnergyCompareDefaultEnergies,
                         nFiles);
}

void EnergyCompare(int z)
{
    int nFiles = 0;
    if (!EnergyCompareCheckDefaults(nFiles)) {
        return;
    }

    DrawEnergyCompare(z,
                      kEnergyCompareDefaultFiles,
                      kEnergyCompareDefaultEnergies,
                      nFiles);
}
