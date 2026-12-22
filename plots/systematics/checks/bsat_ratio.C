// Check (read-only): data / bSat integrated over the measured pT^2 bins, for the old bSat comparison (no longer in the note).
//   coherent:   the bSat histogram summed over 0 < t < 0.01 (GeV/c)^2, extended from its first edge
//               (t = 1e-4) to t = 0 with the content of its first bin; the size of that extension
//   incoherent: the bSat histogram x 5.83 summed over 0.09 < t < 0.81, from the bin contents (nominal)
//               and from a line through the bin centres (TGraph::Eval, linear beyond the last centre)
//   statistical and systematic error of the ratios (data errors / bSat integral), and the bSat bins
//   that overlap the incoherent range.
// From scratch macros th.C and an/theory/theory_ratio.C of session 3f2a7a4b. Writes nothing.
// Run from this folder:   root -l -b -q bsat_ratio.C+
#include "TFile.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TParameter.h"
#include "TMath.h"
#include <cstdio>
#include <cmath>

// integral of the histogram between a and b: bin contents times the overlap of each bin with [a, b]
double histIntegral(TH1D *h, double a, double b)
{
    double sum = 0;
    for (int i = 1; i <= h->GetNbinsX(); i++)
    {
        double lo = TMath::Max(h->GetXaxis()->GetBinLowEdge(i), a), hi = TMath::Min(h->GetXaxis()->GetBinUpEdge(i), b);
        if (hi > lo) sum += h->GetBinContent(i) * (hi - lo);
    }
    return sum;
}

// integral of the line through the bin centres between a and b (midpoint rule, 2000 steps)
double lineIntegral(TH1D *h, double a, double b)
{
    TGraph g;
    for (int i = 1; i <= h->GetNbinsX(); i++) g.SetPoint(i - 1, h->GetBinCenter(i), h->GetBinContent(i));
    const int n = 2000;
    double sum = 0;
    for (int i = 0; i < n; i++) sum += g.Eval(a + (b - a) * (i + 0.5) / n) * (b - a) / n;
    return sum;
}

void bsat_ratio()
{
    const double flux = 5.83; // photon flux factor of the incoherent curve (results/combined/final_plots.C)
    TFile *fc = TFile::Open("../../../results/combined/theory/dsigmadt_bSat_333_14.3_coh.root");
    TFile *fi = TFile::Open("../../../results/combined/theory/dsigmadt_bSat_333_14.3_incoh.root");
    TH1D *coh = (TH1D *)fc->Get("hdsigmadt_coherent");     // ub/(GeV/c)^2
    TH1D *inc = (TH1D *)fi->Get("hdsigmadt_incoherent");   // ub/(GeV/c)^2, without the flux
    TFile *sc = TFile::Open("../../../results/coherent/output/systematics/systematics.root");
    TFile *si = TFile::Open("../../../results/incoherent/output/systematics/systematics.root");
    double sigma[2], stat[2], up[2], down[2];
    TFile *sf[2] = {sc, si};
    for (int s = 0; s < 2; s++)
    {
        sigma[s] = ((TParameter<double> *)sf[s]->Get("sigma"))->GetVal();
        stat[s] = ((TParameter<double> *)sf[s]->Get("sigma_stat"))->GetVal();
        up[s] = ((TParameter<double> *)sf[s]->Get("syst_up"))->GetVal();
        down[s] = ((TParameter<double> *)sf[s]->Get("syst_down"))->GetVal();
    }
    printf("data: coherent %.4f +- %.4f mb (syst_up %.4f, syst_down %.4f); incoherent %.4f +- %.4f mb (syst_up %.4f, syst_down %.4f)\n",
           sigma[0], stat[0], up[0], down[0], sigma[1], stat[1], up[1], down[1]);
    // syst_up/down are relative if below 1
    double sysUp[2], sysDown[2];
    for (int s = 0; s < 2; s++)
    {
        sysUp[s] = up[s] < 1 ? up[s] * sigma[s] : up[s];
        sysDown[s] = down[s] < 1 ? down[s] * sigma[s] : down[s];
    }

    // coherent
    double tFirst = coh->GetXaxis()->GetBinLowEdge(1);
    double cohBins = histIntegral(coh, 0, 0.01) / 1000;          // mb
    double cohExt = coh->GetBinContent(1) * tFirst / 1000;        // mb, first bin content from t = 0 to the first edge
    double cohTheory = cohBins + cohExt;
    printf("\ncoherent bSat: %d bins from t = %g to %g; sum over 0 < t < 0.01: %.4f mb; extension to t = 0: %.4f mb (+%.2f%%)\n",
           coh->GetNbinsX(), tFirst, coh->GetXaxis()->GetXmax(), cohBins, cohExt, 100 * cohExt / cohBins);
    printf("  data / bSat = %.3f +- %.3f (stat) +%.3f -%.3f (syst)   [without the extension: %.3f]\n", sigma[0] / cohTheory, stat[0] / cohTheory,
           sysUp[0] / cohTheory, sysDown[0] / cohTheory, sigma[0] / cohBins);
    printf("  significance of the excess: %.2f sigma (stat and syst in quadrature)\n",
           (sigma[0] / cohTheory - 1) / std::hypot(stat[0] / cohTheory, sysDown[0] / cohTheory));

    // incoherent
    double incHist = flux * histIntegral(inc, 0.09, 0.81) / 1000;
    double incLine = flux * lineIntegral(inc, 0.09, 0.81) / 1000;
    printf("\nincoherent bSat x %.2f: %d bins from t = %g to %g\n", flux, inc->GetNbinsX(), inc->GetXaxis()->GetXmin(), inc->GetXaxis()->GetXmax());
    for (int i = 1; i <= inc->GetNbinsX(); i++)
    {
        double lo = inc->GetXaxis()->GetBinLowEdge(i), hi = inc->GetXaxis()->GetBinUpEdge(i);
        double overlap = TMath::Min(hi, 0.81) - TMath::Max(lo, 0.09);
        if (overlap > 0) printf("  bin %2d  %.5f - %.5f  overlaps the measured range 0.09-0.81 by %.5f (%.0f%% of the bin)\n", i, lo, hi, overlap, 100 * overlap / (hi - lo));
    }
    printf("  sum over 0.09 < t < 0.81: bin contents %.4f mb, line through the bin centres %.4f mb\n", incHist, incLine);
    printf("  data / bSat (bin contents)  = %.3f +- %.3f (stat) +%.3f -%.3f (syst)\n", sigma[1] / incHist, stat[1] / incHist, sysUp[1] / incHist, sysDown[1] / incHist);
    printf("  data / bSat (linear interp.) = %.3f\n", sigma[1] / incLine);
    printf("  significance of the excess: %.2f sigma (stat and syst in quadrature)\n",
           (sigma[1] / incHist - 1) / std::hypot(stat[1] / incHist, sysDown[1] / incHist));
}
