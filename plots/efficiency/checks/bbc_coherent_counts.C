// Check (read-only): numbers of the coherent BBC veto study (../../events/BBC_veto.C) that the figures
// do not print: ULS and LS pairs and LS/ULS over 0.6 < M < 1.2 GeV/c^2 for all events, events passing
// the either-side veto and events rejected by it; the remnant background f_p of the Soding fit as a
// fraction of the ULS - LS count over the fit range; and the efficiency in bins of M and y from
// ULS - LS counts in 0.60 < M < 0.95, with its chi2 against the count of the whole window.
#include "../../events/DiPion.h"
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <vector>

void bbc_coherent_counts()
{
    TFile *file = TFile::Open("../../../data/rho_pipi_upcdst.root");
    TTree *ulsTree = (TTree *)file->Get("uls_data");
    TTree *lsTree = (TTree *)file->Get("ls_data");
    // Selection of BBC_veto.C
    const TString noVeto = "P_pair_n_tof_matched>=1&&abs(P_kaon1_nsigma_pion)<3&&abs(P_kaon2_nsigma_pion)<3&&P_phi_pt<0.1";
    const TString veto = "&&P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0";
    const TString rejected = "&&!(P_pair_BBC_Veto_East==0&&P_pair_BBC_Veto_West==0)";
    auto count = [&](TTree *t, const char *prefix, TString c) {
        c.ReplaceAll("P_", TString(prefix) + "_");
        return double(t->GetEntries(c));
    };

    const double lo = 0.6, hi = 1.2;
    const TString cut[3] = {noVeto, noVeto + veto, noVeto + rejected};
    const char *label[3] = {"all events", "pass veto ", "rejected  "};
    const TString range = "&&P_phi_mass>0.6&&P_phi_mass<1.2";
    const TString window = "&&P_phi_mass>0.6&&P_phi_mass<0.95";
    double nLs[3], nLsWin[3];
    printf("0.6 < M < 1.2 GeV/c^2: raw pairs, and the Soding fit (remnant background f_p = p8 + p9 M)\n");
    for (int i = 0; i < 3; i++)
    {
        double uls = count(ulsTree, "uls", cut[i] + range), ls = count(lsTree, "ls", cut[i] + range);
        nLs[i] = ls;
        nLsWin[i] = count(lsTree, "ls", cut[i] + window);
        TH1D *spectrum = MassSpectrum(ulsTree, lsTree, cut[i], Form("spec%d", i), 0.5, hi);
        TF1 *fit = new TF1(Form("fit%d", i), SodingFull, lo, hi, 10);
        FitSoding(spectrum, fit);
        double err = 0;
        double sub = spectrum->IntegralAndError(spectrum->FindBin(lo + 1e-6), spectrum->FindBin(hi - 1e-6), err, "width");
        TF1 fp(Form("fp%d", i), "[0]+[1]*x", lo, hi);
        fp.SetParameters(fit->GetParameter(8), fit->GetParameter(9));
        double fpIntegral = fp.Integral(lo, hi);
        printf("  %s ULS %7.0f  LS %5.0f  LS/ULS %.4f | ULS - LS %8.0f, f_p %6.0f = %.4f of ULS - LS (chi2/ndf %.1f/%d)\n", label[i], uls, ls, ls / uls,
               sub, fpIntegral, fpIntegral / sub, fit->GetChisquare(), fit->GetNDF());
    }
    printf("LS pairs passing the veto: %.0f of %.0f (%.3f) in 0.6-1.2; %.0f of %.0f (%.3f) in 0.60-0.95\n", nLs[1], nLs[0], nLs[1] / nLs[0], nLsWin[1],
           nLsWin[0], nLsWin[1] / nLsWin[0]);

    // Efficiency in bins of M and y, ULS - LS counts in 0.60 < M < 0.95, binomial errors (as BBC_veto.C)
    auto pairs = [&](TString c) { return count(ulsTree, "uls", c) - count(lsTree, "ls", c); };
    double windowEff = pairs(noVeto + window + veto) / pairs(noVeto + window);
    printf("\nULS - LS count of the whole window 0.60-0.95: efficiency %.4f\n", windowEff);
    const char *var[2] = {"P_phi_mass", "P_phi_rapidity"};
    std::vector<double> edges[2] = {{0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95}, {-1.0, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1.0}};
    for (int s = 0; s < 2; s++)
    {
        double chi2 = 0, mn = 1, mx = 0;
        printf("%s:", var[s]);
        for (size_t b = 0; b + 1 < edges[s].size(); b++)
        {
            TString r = Form("&&%s>=%g&&%s<%g", var[s], edges[s][b], var[s], edges[s][b + 1]);
            double all = pairs(noVeto + window + r), pass = pairs(noVeto + window + r + veto);
            double e = pass / all, de = std::sqrt(e * (1 - e) / all);
            chi2 += std::pow((e - windowEff) / de, 2);
            mn = std::min(mn, e);
            mx = std::max(mx, e);
            printf(" %.4f+-%.4f", e, de);
        }
        printf("\n   %zu bins, range %.3f - %.3f, chi2 against the whole window %.1f\n", edges[s].size() - 1, mn, mx, chi2);
    }
}
