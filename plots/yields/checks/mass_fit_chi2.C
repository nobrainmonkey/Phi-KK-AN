// Check (read-only): refit the saved coherent mass spectrum (step 5 model and options) and print
// the correlation matrix and how ROOT's Chi2() after a weighted likelihood fit is computed.
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TMath.h"
#include "TMatrixDSym.h"
#include "Math/MinimizerOptions.h"
#include <cmath>
#include <cstdio>

const double kaonMass = 0.493677, phiWidth = 0.004249;
const double fitMassMin = 2 * kaonMass, fitMassMax = 1.2;
double binWidth = 0;

double Signal(double *x, double *par) { return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]); }
double BkgExpPower(double *x, double *par) { double q = x[0] - 2 * kaonMass; return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0; }
double BkgSqrtLinear(double *x, double *par) { double q = x[0] - 2 * kaonMass; return q > 0 ? par[0] * std::sqrt(q) * (1 + par[1] * q) : 0; }
double BkgPower(double *x, double *par) { double q = x[0] - 2 * kaonMass; return q > 0 ? par[0] * std::pow(q, par[1]) : 0; }
double BkgLinear(double *x, double *par) { double q = x[0] - 2 * kaonMass; return q > 0 ? par[0] * (1 + par[1] * q) : 0; }
double TotalExpPower(double *x, double *par) { return Signal(x, par) + BkgExpPower(x, &par[4]); }
double TotalSqrtLinear(double *x, double *par) { return Signal(x, par) + BkgSqrtLinear(x, &par[4]); }
double TotalPower(double *x, double *par) { return Signal(x, par) + BkgPower(x, &par[4]); }
double TotalLinear(double *x, double *par) { return Signal(x, par) + BkgLinear(x, &par[4]); }

void mass_fit_chi2(const char *file = "../../../results/coherent/output/nominal/yield_2d/yield_2d.root")
{
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    TFile *in = TFile::Open(file);
    TH1D *h = (TH1D *)in->Get("mass_all");
    binWidth = (fitMassMax - fitMassMin) / h->GetNbinsX();
    int nEmpty = 0;
    for (int b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) == 0) nEmpty++;
    printf("bins %d, empty %d, width %.4f\n", h->GetNbinsX(), nEmpty, binWidth);
    const char *name[4] = {"exppower", "sqrtlinear", "power", "linear"};
    double (*tot[4])(double *, double *) = {TotalExpPower, TotalSqrtLinear, TotalPower, TotalLinear};
    int nPar[4] = {7, 6, 6, 6};
    double start[4][7] = {{15, 1.019, 0.004, phiWidth, 50, 1, 5}, {50, 1.019, 0.004, phiWidth, 5, 0, 0}, {50, 1.019, 0.004, phiWidth, 10, 1, 0}, {50, 1.019, 0.004, phiWidth, 1, 5, 0}};
    for (int s = 0; s < 4; s++)
    {
        TF1 *f = new TF1(Form("f_%s", name[s]), tot[s], fitMassMin, fitMassMax, nPar[s]);
        for (int i = 0; i < nPar[s]; i++) f->SetParameter(i, start[s][i]);
        f->SetParameter(0, 50);
        f->FixParameter(3, phiWidth);
        f->SetParLimits(1, 1.010, 1.030);
        f->SetParLimits(2, 0.0005, 0.02);
        TFitResultPtr r = h->Fit(f, "WLSRQI0");
        // manual chi2: Neyman with bin errors, skipping empty bins; and with all bins (Pearson-like for empty)
        double chiN = 0, chiP = 0, chiBC = 0, chiBCu = 0; int nUsed = 0;
        for (int b = 1; b <= h->GetNbinsX(); b++)
        {
            double lo = h->GetBinLowEdge(b), hi = lo + h->GetBinWidth(b);
            double mu = f->Integral(lo, hi, 1e-8) / (hi - lo);
            double y = h->GetBinContent(b), e = h->GetBinError(b);
            if (e > 0) { chiN += (y - mu) * (y - mu) / (e * e); nUsed++; }
            if (mu > 0) chiP += (y - mu) * (y - mu) / mu;
            // Baker-Cousins with bin weight w = e^2/y (global weight for empty bins)
            double wGlob = 0, sw=0, sw2=0;
            for (int k = 1; k <= h->GetNbinsX(); k++) { sw += h->GetBinContent(k); sw2 += h->GetBinError(k)*h->GetBinError(k); }
            wGlob = sw2/sw;
            double w = y > 0 ? e*e/y : wGlob;
            double term = (mu - y) + (y > 0 ? y*std::log(y/mu) : 0);
            chiBC += 2*term/w; chiBCu += 2*term;
        }
        printf("\n[%s] status %d chi2 %.2f ndf %d | manual Neyman (non-empty bins %d) %.2f | Pearson %.2f | BakerCousins weighted %.2f unweighted %.2f | minFCN %.3f\n", name[s], r->Status(), r->Chi2(), r->Ndf(), nUsed, chiN, chiP, chiBC, chiBCu, r->MinFcnValue());
        printf("  N_sig %.2f +- %.2f\n", f->GetParameter(0), f->GetParError(0));
        TMatrixDSym cor = r->GetCorrelationMatrix();
        printf("  correlation matrix (free params):\n");
        for (int i = 0; i < nPar[s]; i++)
        {
            if (i == 3) continue;
            printf("   p%d %10.4g +- %9.3g :", i, f->GetParameter(i), f->GetParError(i));
            for (int j = 0; j < nPar[s]; j++) { if (j == 3) continue; printf(" %6.3f", cor(i, j)); }
            printf("\n");
        }
    }
}
