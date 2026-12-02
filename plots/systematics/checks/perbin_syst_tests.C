// Check (read-only): systematic uncertainty from the per-bin application of the variation tests, to compare
// with the integrated test (sec:syst_rule, "9 to 18% per pT bin where the integral gives 7%": incoherent,
// threshold 1, sideband yield with the bin-by-bin correction). For every bin of dsigma/dpT and dsigma/dy and for
// the sum of the pT bins: Barlow contribution sqrt(Delta^2 - sigma_Delta^2) if |Delta|/sigma_Delta > threshold
// (1 and 2), full difference for the same-event variations, the background shapes against the R part of the
// statistical error, the pileup weight from its own step; largest variation per source, sources in quadrature.
// Normalisation uncertainties are not included. Copied from scratch macro barlow/syst_bands_v2.C of session
// 3f2a7a4b, without its plots. Writes nothing. Run from this folder:   root -l -b -q perbin_syst_tests.C+
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

// histogram of one variation. A name starting with '@' is another method of the NOMINAL run:
// "@binfit_binbybin" or "@sideband_unfolding".
TH1D *getHist(TString sample, TString variation, TString observable)
{
    TString folder = variation, method = "sideband_binbybin";
    if (variation.BeginsWith("@"))
    {
        folder = "nominal";
        method = variation(1, variation.Length() - 1);
    }
    TFile *file = TFile::Open("../../../results/" + sample + "/output/" + folder + "/cross_section/cross_section.root");
    TH1D *hist = (TH1D *)file->Get("dsigma_" + observable + "_" + method);
    hist->SetDirectory(0);
    file->Close();
    return hist;
}

// contribution of one variation in one bin, for a Barlow threshold (type 0) or in full (type 1)
double contribution(double x, double ex, double nominal, double eNominal, int type, double threshold, double sigmaReference = 0)
{
    double delta = x - nominal;
    if (type == 1) return std::abs(delta);
    double sigmaDelta = std::sqrt(std::abs(ex * ex - eNominal * eNominal));
    if (type == 2) sigmaDelta = sigmaReference;
    if (std::abs(delta) <= threshold * sigmaDelta) return 0;
    return std::sqrt(delta * delta - sigmaDelta * sigmaDelta);
}

void perbin_syst_tests()
{
    const char *samples[2] = {"coherent", "incoherent"};
    const double thresholds[2] = {1, 2};

    // sources: name, up to 3 variations, type (0: cut variation, Barlow; 1: same events, full difference)
    const int nSources = 13;
    const char *sourceName[nSources] = {"N_prim cut", "BBC veto", "vertex z", "vertex r", "nhits", "chi2_KK", "chi2_pipi", "mass window",
                                        "fit range", "background shape", "yield method", "correction method", "pileup weight"};
    const char *sourceVar[2][nSources][3] = {
        // coherent
        {{"no_nprim2", "", ""}, {"no_bbc_veto", "bbc_both_sides", ""}, {"vz35", "vz100", ""}, {"vr3", "", ""}, {"nhits15", "nhits25", ""}, {"chi2kk10", "chi2kk20", ""},
         {"", "", ""}, {"mass_narrow", "mass_wide", ""}, {"fitmax115", "fitmax110", ""}, {"bkg_power", "bkg_linear", ""}, {"@binfit_binbybin", "", ""},
         {"@sideband_unfolding", "", ""}, {"", "", ""}},
        // incoherent
        {{"no_nprim2", "", ""}, {"no_bbc_veto", "bbc_either_side", ""}, {"vz35", "vz100", ""}, {"vr3", "", ""}, {"nhits15", "nhits25", ""}, {"chi2kk8", "chi2kk15", ""},
         {"chi2pipi10", "chi2pipi20", ""}, {"mass_narrow", "mass_wide", ""}, {"fitmax115", "fitmax110", ""}, {"bkg_sqrtlinear", "bkg_power", "bkg_linear"},
         {"@binfit_binbybin", "", ""}, {"@sideband_unfolding", "", ""}, {"", "", ""}}};
    // type 3: pileup weight, taken from the pileup-uncertainty step of the chain (map statistics and method closure, in quadrature)
    const int sourceType[nSources] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 1, 1, 3};

    for (int s = 0; s < 2; s++)
    {
        // ---------------------------------------------------------------------------------
        // Systematic of every bin, for dsigma/dpT (obs 0) and dsigma/dy (obs 1), thresholds 1 and 2
        // ---------------------------------------------------------------------------------
        const char *observable[2] = {"dpt", "dy"};
        TH1D *nominal[2];
        static double total[2][2][10];           // [observable][threshold][bin], absolute
        static double sumSource[2][nSources];    // integrated over pT: [threshold][source], mb
        static double perSource[2][2][nSources][10]; // [observable][threshold][source][bin], absolute
        double nominalSum = 0, nominalSumVar = 0;
        for (int o = 0; o < 2; o++)
        {
            nominal[o] = getHist(samples[s], "nominal", observable[o]);
            for (int t = 0; t < 2; t++)
                for (int b = 0; b < 10; b++) total[o][t][b] = 0;
        }
        // R part of the statistical error, relative, in every bin: W_out sigma_R / S (step 5 of the chain)
        TFile *yieldFile = TFile::Open(Form("../../../results/%s/output/nominal/yield_2d/yield_2d.root", samples[s]));
        double sigmaR = ((TParameter<double> *)yieldFile->Get("R_sigma"))->GetVal();
        TH1D *wOut[2] = {(TH1D *)yieldFile->Get("proj_pt_wout"), (TH1D *)yieldFile->Get("proj_y_wout")};
        TH1D *signal[2] = {(TH1D *)yieldFile->Get("proj_pt_sub"), (TH1D *)yieldFile->Get("proj_y_sub")};
        double relativeFromR[2][10], sumFromR = 0;
        for (int o = 0; o < 2; o++)
            for (int b = 1; b <= nominal[o]->GetNbinsX(); b++) relativeFromR[o][b - 1] = wOut[o]->GetBinContent(b) * sigmaR / signal[o]->GetBinContent(b);
        for (int b = 1; b <= nominal[0]->GetNbinsX(); b++) sumFromR += relativeFromR[0][b - 1] * nominal[0]->GetBinContent(b) * nominal[0]->GetBinWidth(b); // common to the bins: linear sum
        for (int b = 1; b <= nominal[0]->GetNbinsX(); b++)
        {
            nominalSum += nominal[0]->GetBinContent(b) * nominal[0]->GetBinWidth(b);
            nominalSumVar += std::pow(nominal[0]->GetBinError(b) * nominal[0]->GetBinWidth(b), 2);
        }

        for (int k = 0; k < nSources; k++)
        {
            double best[2][2][10] = {{{0}}}; // largest contribution of this source: [observable][threshold][bin]
            double bestSum[2] = {0, 0};
            if (sourceType[k] == 3)
            {
                TFile *pileupFile = TFile::Open(Form("../../../results/%s/output/nominal/pileup_uncertainty/pileup_uncertainty.root", samples[s]));
                const char *axis[2] = {"pt", "y"};
                for (int o = 0; o < 2; o++)
                {
                    TH1D *mapStat = (TH1D *)pileupFile->Get(Form("rel_map_stat_%s", axis[o]));
                    TH1D *method = (TH1D *)pileupFile->Get(Form("rel_method_%s", axis[o]));
                    for (int t = 0; t < 2; t++)
                        for (int b = 1; b <= nominal[o]->GetNbinsX(); b++)
                            best[o][t][b - 1] = nominal[o]->GetBinContent(b) * std::hypot(mapStat->GetBinContent(b), method->GetBinContent(b));
                }
                double relTotal = std::hypot(((TParameter<double> *)pileupFile->Get("rel_map_stat_total"))->GetVal(), ((TParameter<double> *)pileupFile->Get("rel_method_total"))->GetVal());
                bestSum[0] = relTotal * nominalSum;
                bestSum[1] = relTotal * nominalSum;
            }
            for (int v = 0; v < 3; v++)
            {
                TString variation = sourceVar[s][k][v];
                if (variation == "") continue;
                for (int o = 0; o < 2; o++)
                {
                    TH1D *hist = getHist(samples[s], variation, observable[o]);
                    for (int t = 0; t < 2; t++)
                        for (int b = 1; b <= hist->GetNbinsX(); b++)
                        {
                            double c = contribution(hist->GetBinContent(b), hist->GetBinError(b), nominal[o]->GetBinContent(b), nominal[o]->GetBinError(b), sourceType[k],
                                                    thresholds[t], relativeFromR[o][b - 1] * nominal[o]->GetBinContent(b));
                            if (c > best[o][t][b - 1]) best[o][t][b - 1] = c;
                        }
                    if (o == 0) // the same test on the sum of the pT bins
                    {
                        double sum = 0, sumVar = 0;
                        for (int b = 1; b <= hist->GetNbinsX(); b++)
                        {
                            sum += hist->GetBinContent(b) * hist->GetBinWidth(b);
                            sumVar += std::pow(hist->GetBinError(b) * hist->GetBinWidth(b), 2);
                        }
                        for (int t = 0; t < 2; t++)
                        {
                            double c = contribution(sum, std::sqrt(sumVar), nominalSum, std::sqrt(nominalSumVar), sourceType[k], thresholds[t], sumFromR);
                            if (c > bestSum[t]) bestSum[t] = c;
                        }
                    }
                }
            }
            for (int o = 0; o < 2; o++)
                for (int t = 0; t < 2; t++)
                    for (int b = 0; b < 10; b++)
                    {
                        total[o][t][b] += best[o][t][b] * best[o][t][b];
                        perSource[o][t][k][b] = best[o][t][b];
                    }
            for (int t = 0; t < 2; t++) sumSource[t][k] = bestSum[t];
        }
        for (int o = 0; o < 2; o++)
            for (int t = 0; t < 2; t++)
                for (int b = 0; b < 10; b++) total[o][t][b] = std::sqrt(total[o][t][b]);

        // ---------------------------------------------------------------------------------
        // Tables
        // ---------------------------------------------------------------------------------
        printf("\n==================== %s ====================\n", samples[s]);
        printf("integrated over the pT bins: %.4f +- %.4f (stat) mb = %.1f%% stat\n", nominalSum, std::sqrt(nominalSumVar), 100 * std::sqrt(nominalSumVar) / nominalSum);
        printf("%-20s %14s %14s\n", "source", "threshold 1", "threshold 2");
        double quad[2] = {0, 0};
        for (int k = 0; k < nSources; k++)
        {
            if (TString(sourceVar[s][k][0]) == "" && sourceType[k] != 3) continue;
            printf("%-20s %13.1f%% %13.1f%%%s\n", sourceName[k], 100 * sumSource[0][k] / nominalSum, 100 * sumSource[1][k] / nominalSum, sourceType[k] == 1 ? "   (full difference)" : (sourceType[k] == 2 ? "   (against the R part of the stat error)" : (sourceType[k] == 3 ? "   (map statistics and method closure)" : "")));
            quad[0] += sumSource[0][k] * sumSource[0][k];
            quad[1] += sumSource[1][k] * sumSource[1][k];
        }
        printf("%-20s %13.1f%% %13.1f%%\n", "total (quadrature)", 100 * std::sqrt(quad[0]) / nominalSum, 100 * std::sqrt(quad[1]) / nominalSum);
        for (int o = 0; o < 2; o++)
        {
            printf("per bin, %s:  bin, value, stat, syst (threshold 1), syst (threshold 2)\n", o == 0 ? "dsigma/dpT" : "dsigma/dy");
            for (int b = 1; b <= nominal[o]->GetNbinsX(); b++)
                printf("  %6.3f - %6.3f   %8.4f   stat %5.1f%%   syst %5.1f%%   %5.1f%%\n", nominal[o]->GetXaxis()->GetBinLowEdge(b), nominal[o]->GetXaxis()->GetBinUpEdge(b),
                       nominal[o]->GetBinContent(b), 100 * nominal[o]->GetBinError(b) / nominal[o]->GetBinContent(b), 100 * total[o][0][b - 1] / nominal[o]->GetBinContent(b),
                       100 * total[o][1][b - 1] / nominal[o]->GetBinContent(b));
        }
    }
}
