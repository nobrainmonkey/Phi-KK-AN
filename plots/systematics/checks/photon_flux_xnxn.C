// Check (read-only): photon flux n(k+) + n(k-) for phi at mid-rapidity from the flux tables of
// ~/photon-flux-UPCs (OUTSIDE the repository): breakup mode 2 (mutual neutron emission, XnXn) gives the factor
// applied to the incoherent bSat curve, averaged over |y| < 0.5 (5.83, the constant of results/combined/final_plots.C)
// and at y = 0 (5.92) (sec:final_xnxn); breakup mode 5 is printed for comparison, with the P(b) tables.
// Copied from scratch macro xsec/dump_flux.C of session 3f2a7a4b. Writes nothing.
// Run from this folder:   root -l -b -q photon_flux_xnxn.C+
#include "TFile.h"
#include "TH1D.h"
#include "TGraph.h"
#include <cmath>
#include <cstdio>

void photon_flux_xnxn()
{
    const char *dir = "/Users/xihehan/photon-flux-UPCs/";
    for (int mode : {2, 5})
    {
        TFile f(Form("%sTable_photonFlux_breakupmode=%d_kdNdk_RHIC.root", dir, mode));
        TH1D *hy = (TH1D *)f.Get("h_photonFlux_y");
        TH1D *hm = (TH1D *)f.Get("h_photonFlux_y_mirror");
        TH1D *hk = (TH1D *)f.Get("h_photonFlux_k");
        printf("\nbreakup mode %d\n", mode);
        printf("  k dN/dk vs k: ");
        for (int b = 1; b <= 12; b++) printf(" k=%.2f: %.3f ", hk->GetBinCenter(b), hk->GetBinContent(b));
        printf("\n   y      n(k+)     n(k-)     sum\n");
        double sum = 0, sumW = 0;
        int n = hy->GetNbinsX();
        for (int b = 1; b <= n; b++)
        {
            double y = hy->GetBinCenter(b);
            double plus = hy->GetBinContent(b), minus = hm->GetBinContent(b);
            sum += plus + minus;
            // same, weighted with sigma(W) ~ W^0.32 relative to y = 0 (W^2 ~ exp(+-y))
            sumW += plus * exp(0.5 * 0.32 * y) + minus * exp(-0.5 * 0.32 * y);
            if ((b - 1) % 30 == 0 || b == n) printf("  %+.3f   %.4f   %.4f   %.4f\n", y, plus, minus, plus + minus);
        }
        printf("  average over |y| < 0.5 of n(k+) + n(k-): %.4f   (with W^0.32 weight: %.4f)\n", sum / n, sumW / n);
        printf("  at y = 0: 2 n(k) = %.4f\n", 2 * hy->GetBinContent(hy->FindBin(0.0001)));
    }
    TFile g(Form("%sTable_noHadronicCollisions_RHIC_BreakUpMode.root", dir));
    for (int mode : {2, 5})
    {
        TGraph *gr = (TGraph *)g.Get(Form("breakupmode=%d", mode));
        printf("\nP(b) table, breakup mode %d, %d points:", mode, gr->GetN());
        for (int i = 0; i < gr->GetN(); i += gr->GetN() / 14) printf("  b=%.1f: %.4g", gr->GetX()[i], gr->GetY()[i]);
        printf("\n");
    }
}
