// Check (read-only): the double-Gaussian Vz fits of the UPC-like events (ULS and ULS - LS, with and
// without Vr < 3 cm), the fits of ../../events/vz.C without its figures: mu1, sigma1, mu2, sigma2, w2,
// chi2/ndf, and the fractions f_narrow, f_both, f_count inside |Vz + 5| <= 45 cm.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

double vzGausFraction(double mean, double sigma)
{
    return 0.5 * (TMath::Erf((40 - mean) / (std::sqrt(2.) * sigma)) - TMath::Erf((-50 - mean) / (std::sqrt(2.) * sigma)));
}

void vzFitOne(TH1D *h, const char *name)
{
    const double range = 190; // as VzFit.h: inside the +-200 cm edge of the vertex finder
    TF1 fit(Form("fit_%s", name), "gaus(0)+gaus(3)", -range, range);
    fit.SetParameters(h->GetMaximum(), -5, 20, 0.05 * h->GetMaximum(), -5, 80);
    fit.SetParLimits(2, 5, 40);
    fit.SetParLimits(5, 25, 2000);
    h->Fit(&fit, "QRN0");
    double m1 = fit.GetParameter(1), s1 = std::abs(fit.GetParameter(2));
    double m2 = fit.GetParameter(4), s2 = std::abs(fit.GetParameter(5));
    double a1 = fit.GetParameter(0) * s1, a2 = fit.GetParameter(3) * s2;
    double w2 = a2 / (a1 + a2);
    double fNarrow = vzGausFraction(m1, s1);
    double fBoth = (1 - w2) * fNarrow + w2 * vzGausFraction(m2, s2);
    double fCount = h->Integral(h->FindBin(-50 + 1e-3), h->FindBin(40 - 1e-3)) / h->Integral();
    printf("%-16s mu1 %6.2f sigma1 %5.2f | mu2 %6.2f sigma2 %6.1f w2 %.3f | chi2/ndf %6.1f/%d | f_narrow %.4f f_both %.4f f_count %.4f\n", name, m1, s1,
           m2, s2, w2, fit.GetChisquare(), fit.GetNDF(), fNarrow, fBoth, fCount);
}

void vz_upclike_fits()
{
    TFile *file = TFile::Open("../../../data/phi-kk-mudst-vz.root");
    TTree *tree = (TTree *)file->Get("vz_data");
    const TString valid = "vertex_position_valid";
    const TString vrCut[2] = {"", "&&vertex_vr<3"};
    const char *name[2] = {"vz_fit", "vz_fit_vr3"};
    for (int i = 0; i < 2; i++)
    {
        TH1D *uls = new TH1D(Form("%s_uls_h", name[i]), "", 80, -200, 200);
        TH1D *ls = new TH1D(Form("%s_ls_h", name[i]), "", 80, -200, 200);
        tree->Draw(Form("vertex_vz>>%s_uls_h", name[i]), valid + vrCut[i] + "&&is_uls", "goff");
        tree->Draw(Form("vertex_vz>>%s_ls_h", name[i]), valid + vrCut[i] + "&&is_ls", "goff");
        uls->Sumw2();
        ls->Sumw2();
        TH1D *sub = (TH1D *)uls->Clone(Form("%s_sub_h", name[i]));
        sub->Add(ls, -1);
        vzFitOne(uls, Form("%s_uls", name[i]));
        vzFitOne(sub, Form("%s_sub", name[i]));
    }
}
