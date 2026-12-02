// Check (read-only): repeat the Voigtian and template fits of plots/mc/draw_validation.C and print the
// uncertainty of the peak position. Reads only; writes nothing.
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TFitResult.h"
#include <cmath>
#include <cstdio>
const double kaonMass = 0.493677, phiWidth = 0.004249, templateMass = 1.019461;
const double fitMassMin = 2 * kaonMass;
double binWidth = 0;
TH1D *signalTemplate = 0;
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
double signalShape(double *x, double *par)
{
    if (signalTemplate)
    {
        double shift = par[1] - templateMass;
        int k = int((x[0] - fitMassMin) / binWidth);
        double low = fitMassMin + k * binWidth;
        return par[0] * templateFraction(low - shift, low + binWidth - shift);
    }
    return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}
double backgroundShape(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
double totalShape(double *x, double *par) { return signalShape(x, par) + backgroundShape(x, par + 4); }
void template_peak_error()
{
    const char *sample[2] = {"coherent", "incoherent"};
    for (int s = 0; s < 2; s++)
    {
        TFile *yieldFile = TFile::Open(Form("../../../results/%s/output/nominal/yield_2d/yield_2d.root", sample[s]));
        TH1D *massData = (TH1D *)yieldFile->Get("mass_all");
        massData->SetDirectory(0);
        TFile *effFile = TFile::Open(Form("../../../results/%s/output/nominal/mc_efficiency/mc_efficiency.root", sample[s]));
        TH1D *templ = (TH1D *)effFile->Get("rc_mass");
        templ->SetDirectory(0);
        templ->Scale(1.0 / templ->Integral());
        binWidth = massData->GetXaxis()->GetBinWidth(1);
        double fitMassMax = massData->GetXaxis()->GetXmax();
        for (int k = 0; k < 2; k++)
        {
            signalTemplate = k == 1 ? templ : 0;
            TF1 *fit = new TF1(Form("fit_%d_%d", s, k), totalShape, fitMassMin, fitMassMax, 7);
            fit->SetParameters(50, 1.019, 0.004, phiWidth, 50, 1, 5);
            fit->FixParameter(3, phiWidth);
            fit->SetParLimits(1, 1.010, 1.030);
            fit->SetParLimits(2, 0.0005, 0.02);
            if (k == 1) fit->FixParameter(2, 0.001);
            TFitResultPtr r = massData->Fit(fit, "WLSRQI0");
            printf("%s %s: status %d, M = %.2f +- %.2f MeV, shift = %+.2f MeV, yield par %.2f +- %.2f\n", sample[s], k ? "template" : "Voigtian",
                   int(r), 1000 * fit->GetParameter(1), 1000 * fit->GetParError(1), 1000 * (fit->GetParameter(1) - templateMass),
                   fit->GetParameter(0), fit->GetParError(0));
            // MINOS on the mass
            TFitResultPtr r2 = massData->Fit(fit, "WLSRQI0E");
            printf("   with MINOS: M error -%.2f +%.2f MeV\n", -1000 * r2->LowerError(1), 1000 * r2->UpperError(1));
        }
    }
}
