// Check (read-only): threshold exponent a of the nominal background q^a e^{-bq} in the integrated mass fit
// (Voigtian + q^a e^{-bq}, weighted likelihood, as in step 5), for the data and for bootstrap resamples of the
// pairs (Poisson(1) per pair): median, 68% range, and the fraction of resamples with a < 0.5.
//   sample 0: coherent, 40 mass bins, 2000 resamples;  sample 1: incoherent, 140 mass bins, 300 resamples
// From scratch macros barlow/exponent.C, exponent_inc.C (with r_uncertainty.C, r_unc_inc.C) of session 3f2a7a4b.
// Writes nothing. Run from this folder:   root -l -b -q 'bkg_exponent.C+(0)'   and   'bkg_exponent.C+(1)'
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "Math/MinimizerOptions.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

const double kaonMass = 0.493677, phiWidth = 0.004249;
const double fitMassMin = 2 * kaonMass, fitMassMax = 1.2, windowLow = 1.00, windowHigh = 1.04;
int nMassBins = 40;
double binWidth = (fitMassMax - fitMassMin) / 40;

double Signal(double *x, double *par) { return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]); }
double BkgExpPower(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
double TotalExpPower(double *x, double *par) { return Signal(x, par) + BkgExpPower(x, &par[4]); }

// background in the window over the background outside, for background parameters p
double sidebandRatio(const double *p)
{
    TF1 bkg("bkgTmp", BkgExpPower, fitMassMin, fitMassMax, 3);
    bkg.SetParameters(p);
    double bWin = bkg.Integral(windowLow, windowHigh, 1e-6);
    double bOut = bkg.Integral(fitMassMin, windowLow, 1e-6) + bkg.Integral(windowHigh, fitMassMax, 1e-6);
    return bWin / bOut;
}

void bkg_exponent(int sample = 0)
{
    const char *name[2] = {"coherent", "incoherent"};
    nMassBins = sample == 0 ? 40 : 140;
    binWidth = (fitMassMax - fitMassMin) / nMassBins;
    const int nResamples = sample == 0 ? 2000 : 300;
    const double amplitude = sample == 0 ? 50 : 200;
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    TFile *skim = TFile::Open(Form("../../../results/%s/output/nominal/data_skim/skim.root", name[sample]));
    TTree *tree = (TTree *)skim->Get("uls");
    Double_t mass, w;
    tree->SetBranchAddress("mass", &mass);
    tree->SetBranchAddress("w", &w);
    std::vector<double> masses, weights;
    for (Long64_t i = 0; i < tree->GetEntries(); i++) { tree->GetEntry(i); masses.push_back(mass); weights.push_back(w); }
    gROOT->cd();
    TRandom3 random(12345);
    std::vector<double> aToys, rToys;
    for (int t = -1; t < nResamples; t++) // t = -1: the data
    {
        TH1D hist("h", "", nMassBins, fitMassMin, fitMassMax);
        hist.Sumw2();
        for (size_t i = 0; i < masses.size(); i++)
        {
            int n = t < 0 ? 1 : random.Poisson(1);
            for (int k = 0; k < n; k++) hist.Fill(masses[i], weights[i]);
        }
        TF1 f("f", TotalExpPower, fitMassMin, fitMassMax, 7);
        double start[7] = {amplitude, 1.019, 0.004, phiWidth, 50, 1, 5};
        for (int i = 0; i < 7; i++) f.SetParameter(i, start[i]);
        f.FixParameter(3, phiWidth);
        f.SetParLimits(1, 1.010, 1.030);
        f.SetParLimits(2, 0.0005, 0.02);
        TFitResultPtr r = hist.Fit(&f, "WLSRQI0");
        double p[3] = {f.GetParameter(4), f.GetParameter(5), f.GetParameter(6)};
        if (t < 0) printf("%s data: a = %.3f, b = %.2f, R = %.4f (status %d)\n", name[sample], f.GetParameter(5), f.GetParameter(6), sidebandRatio(p), r->Status());
        else if (r->Status() == 0) { aToys.push_back(f.GetParameter(5)); rToys.push_back(sidebandRatio(p)); }
    }
    std::sort(aToys.begin(), aToys.end());
    int n = aToys.size();
    printf("bootstrap (%d of %d fits ok): a median %.3f, 68%% range %.3f to %.3f; a < 0.5 in %.1f%% of the resamples\n", n, nResamples, aToys[n / 2],
           aToys[int(0.1587 * n)], aToys[int(0.8413 * n)], 100.0 * (std::lower_bound(aToys.begin(), aToys.end(), 0.5) - aToys.begin()) / n);
}
