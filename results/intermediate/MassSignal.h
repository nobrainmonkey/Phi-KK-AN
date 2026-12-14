#pragma once
// Same shifted, bin-integrated signal template as incoherent steps 05 and 06.
// Use the nominal reconstructed mass distribution before the mass-window cut.
#include "TFile.h"
#include "TH1D.h"
#include "TMath.h"
#include "cuts.h"

double binWidth = 0;
// Signal: Voigtian (Breit-Wigner convolved with a Gaussian), in pairs per bin.
// par[0] = signal yield, par[1] = mass, par[2] = sigma (resolution), par[3] = Gamma (fixed to PDG).
// With useSignalTemplate (cuts.h) the Voigtian is replaced by the reconstructed mass distribution of the
// simulation: signalTemplate, a histogram normalised to unit sum, shifted so that its peak (PDG mass in the
// simulation) sits at par[1]. par[2] and par[3] are then not used.
TH1D *signalTemplate = 0;             // loaded only for signal_template
const double templateMass = 1.019461; // GeV/c^2, phi mass of the simulation (PDG)

// Fraction of the template between two masses (a histogram: its content is spread evenly inside each bin).
double templateFraction(double low, double high)
{
    TAxis *axis = signalTemplate->GetXaxis();
    if (low < axis->GetXmin()) low = axis->GetXmin();
    if (high > axis->GetXmax()) high = axis->GetXmax();
    if (high <= low) return 0;
    int binLow = axis->FindBin(low), binHigh = axis->FindBin(high);
    if (binHigh > axis->GetNbins()) binHigh = axis->GetNbins();
    if (binLow == binHigh) return signalTemplate->GetBinContent(binLow) * (high - low) / axis->GetBinWidth(binLow);
    double sum = signalTemplate->GetBinContent(binLow) * (axis->GetBinUpEdge(binLow) - low) / axis->GetBinWidth(binLow);
    for (int b = binLow + 1; b < binHigh; b++) sum += signalTemplate->GetBinContent(b);
    sum += signalTemplate->GetBinContent(binHigh) * (high - axis->GetBinLowEdge(binHigh)) / axis->GetBinWidth(binHigh);
    return sum;
}

double Signal(double *x, double *par)
{
    if (signalTemplate)
    {
        // The template has no formula. The function is made constant inside every bin of the mass histogram of
        // the data, equal to what the shifted template puts into that bin. The fit integrates the function over
        // each bin, so it gets exactly that content, and no numerical integration of a histogram is needed.
        double shift = par[1] - templateMass;
        int k = int((x[0] - fitMassMin) / binWidth);
        double low = fitMassMin + k * binWidth;
        return par[0] * templateFraction(low - shift, low + binWidth - shift);
    }
    return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}

void setupMassSignal()
{
    binWidth = (fitMassMax - fitMassMin) / nMassBins;
    delete signalTemplate;
    signalTemplate = nullptr;
    if (!useSignalTemplate) return;
    TFile source("output/nominal/mc_efficiency/mc_efficiency.root", "READ");
    auto h = source.Get<TH1D>("rc_mass");
    if (!h || !(h->Integral() > 0)) throw std::runtime_error("Run nominal step 16 before signal_template");
    signalTemplate = (TH1D *)h->Clone("signal_template");
    signalTemplate->SetDirectory(nullptr);
    signalTemplate->Scale(1.0 / signalTemplate->Integral());
}
