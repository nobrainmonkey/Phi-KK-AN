// Run from results/incoherent/:
//     root -l -b -q 'step18_unfolding.C("nominal")'
//     root -l -b -q 'step18_unfolding.C("nominal", false)'    without the bin-wise feed-in correction of the data
//
// STEP 18. Unfolding of the incoherent phi -> K+K- yields in pair pT and in pair rapidity: the
// alternative to the bin-by-bin correction (rc/mc of step 16).
// (Copy of mc_analysis/step2_incoherent/unfolding/unfolding.C.)
//
// 1-D iterative D'Agostini unfolding with exact 3-term Jacobian covariance propagation:
//     prior          T_j(0) = generated MC pairs per truth bin (hPtGen, hYGen of step 17)
//     fold           mHat_i = sum_j R_ij T_j                       R = hResponseNorm (efficiency included)
//     update         T_j <- (T_j / eps_j) * sum_i R_ij M_i / mHat_i,   eps_j = sum_i R_ij
//     nIter = 3 iterations (nominal)
//     covariance     cov = J diag(Merr^2) J^T, J = dT/dM propagated through every iteration.
//                    It contains the data errors only (not the MC statistics of the response).
// Feed-in: the response describes pairs generated inside the truth acceptance (step 17). Before
// unfolding, the data yield M_i and its error are multiplied by hRec_i / hRecoAll_i of the MC, the
// fraction of the selected pairs of reco bin i that were generated inside the truth acceptance.
//
// The result is the number of phi -> K+K- per analysis bin, produced with
// |vz - cutVzCentre| <= cutVzHalfWidth in    pT bin: |y| < cutPairYMax     y bin: cutPairPtMin < pT < cutPairPtMax.
// It has the same meaning as S / (rc/mc) of the bin-by-bin correction (corrected_pt, corrected_y of
// step 19): the kaon PID efficiency is included (pid_p is in the response). It is NOT corrected
// for: the vertex window, the BBC veto, N_prim, luminosity, branching ratio.
//
// Both yield sources are unfolded:
//     "sideband"   proj_pt_sub, proj_y_sub    projections of the 2-D cells (step 5)
//     "binfit"     yield_pt_fit, yield_y_fit  1-D bin fits (step 6)
//
// Truth bins (step 17): pair pT: one outer bin, the nPtBins analysis bins (fiducial, j = 2..nPtBins + 1), one outer bin;
//                       pair y:  one outer bin, the nYBins analysis bins (fiducial, j = 2..nYBins + 1), one outer bin.
//
// Reads
//   output/<variation>/response/response.root            hResponseNorm, hPtGen, hYGen, hPtRec, hYRec, hRecoAll, slopeB;
//                                                        the same in alt_response/ (alternative prior)   (step 17)
//   output/<variation>/yield_2d/yield_2d.root            proj_pt_sub, proj_y_sub      (step 5)
//   output/<variation>/yield_1d/yield_1d.root            yield_pt_fit, yield_y_fit    (step 6)
//   output/<variation>/mc_efficiency/mc_efficiency.root  eff_pt, eff_y: bin by bin, for the comparison only (step 16)
// Writes, in output/<variation>/unfolding/     <s> = sideband, binfit;  <x> = pt, y
//   unfolding.root
//       corrected_<x>_<s>          unfolded phi -> K+K- per analysis bin, errors = sqrt of the covariance diagonal
//       cov_<x>_<s>, corr_<x>_<s>  covariance and correlation matrix of the analysis bins
//       dN_d<x>_<s>                corrected_<x>_<s> divided by the bin width
//       alt_prior_dN_d<x>_<s>      the same with the alternative response and prior (a bound of the phi slope, step 17)
//       data_<x>_<s>               the data yields as unfolded (after the feed-in factor)
//       folded_<x>_<s>             refolding check: R * unfolded, to compare with data_<x>_<s>
//       ratio_to_bbb_<x>_<s>       unfolded / bin by bin
//       bbb_corrected_<x>_<s>, bbb_dN_d<x>_<s>   bin by bin, S / (rc/mc), for the comparison
//       relErr_<x>_bin<k>_<s>      relative statistical error against the number of iterations
//       applyFeedIn, nIter (TParameter<int>)
//   unfolding_pt.pdf/.png, unfolding_y.pdf/.png   sideband: dN/dx against bin by bin, ratio, correlation matrix
//   unfolding_diagnostics.pdf/.png                sideband: refolding check, statistical error against nIter
//   the same three plots with _binfit for the bin-fit yields
//   unfolding.txt                                 the numbers
#include "TFile.h"
#include "TParameter.h"
#include "TDirectory.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TString.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"

// Run nIter iterations of D'Agostini unfolding and exact 3-term Jacobian propagation.
// Fills fiducial truth yields Tfid[1..nReco], folded prediction mHatFinal[1..nReco],
// and fiducial covariance cov[1..nReco][1..nReco] (using 1-based ROOT bin indexing).
void unfoldWithJacobian(const TH1D *hData, const TH2D *hResp, const TH1D *hPrior,
                        int fidStart, int nIter,
                        double Tfid[], double mHatFinal[], double cov[][12],
                        bool printIter = false)
{
    const int nReco  = hResp->GetNbinsX();
    const int nTruth = hResp->GetNbinsY();

    double M[12]    = {};
    double Merr[12] = {};
    double eps[12]  = {};
    double T[12]    = {};
    double Tnew[12] = {};
    double mHat[12] = {};

    double U[12][12]    = {};
    double J[12][12]    = {};
    double Jnew[12][12] = {};

    // Load measured data M_i and error Merr_i
    for (int i = 1; i <= nReco; i++) {
        M[i]    = hData->GetBinContent(i);
        Merr[i] = hData->GetBinError(i);
    }

    // Starting prior T_j^(0) = G_j and column efficiency eps_j = sum_i R_ij
    for (int j = 1; j <= nTruth; j++) {
        T[j] = hPrior->GetBinContent(j);
        eps[j] = 0.0;
        for (int i = 1; i <= nReco; i++) {
            eps[j] += hResp->GetBinContent(i, j);
        }
    }

    // Iteration loop: forward fold -> update truth -> update 3-term Jacobian -> copy
    for (int iter = 1; iter <= nIter; iter++) {

        // (a) Forward fold: mHat[i] = sum_j R_ij * T[j]
        for (int i = 1; i <= nReco; i++) {
            mHat[i] = 0.0;
            for (int j = 1; j <= nTruth; j++) {
                mHat[i] += hResp->GetBinContent(i, j) * T[j];
            }
        }

        // (b) Update truth: Tnew[j] = (T[j] / eps[j]) * sum_i (R_ij * M[i] / mHat[i])
        for (int j = 1; j <= nTruth; j++) {
            double sum = 0.0;
            for (int i = 1; i <= nReco; i++) {
                if (mHat[i] > 0.0) {
                    sum += hResp->GetBinContent(i, j) * M[i] / mHat[i];
                }
            }
            Tnew[j] = (eps[j] > 0.0) ? (T[j] / eps[j]) * sum : 0.0;
        }

        // (c) Compute U[j][i] and update Jacobian Jnew[j][m] = term1 + term2 - term3
        for (int j = 1; j <= nTruth; j++) {
            for (int i = 1; i <= nReco; i++) {
                U[j][i] = (eps[j] > 0.0 && mHat[i] > 0.0)
                              ? hResp->GetBinContent(i, j) * T[j] / (eps[j] * mHat[i])
                              : 0.0;
            }
        }
        for (int j = 1; j <= nTruth; j++) {
            for (int m = 1; m <= nReco; m++) {
                double term1 = U[j][m];
                double term2 = (T[j] > 0.0) ? (Tnew[j] / T[j]) * J[j][m] : 0.0;
                double term3 = 0.0;
                for (int i = 1; i <= nReco; i++) {
                    if (mHat[i] <= 0.0) continue;
                    double dMhat = 0.0;
                    for (int l = 1; l <= nTruth; l++) {
                        dMhat += hResp->GetBinContent(i, l) * J[l][m];
                    }
                    term3 += U[j][i] * (M[i] / mHat[i]) * dMhat;
                }
                Jnew[j][m] = term1 + term2 - term3;
            }
        }

        // (d) Copy Tnew -> T and Jnew -> J
        for (int j = 1; j <= nTruth; j++) {
            T[j] = Tnew[j];
            for (int m = 1; m <= nReco; m++) {
                J[j][m] = Jnew[j][m];
            }
        }

        // Print the fiducial bins of this iteration
        if (printIter) {
            double sumFid = 0.0;
            printf("  Iter %d:", iter);
            for (int b = 1; b <= nReco; b++) {
                double val = T[fidStart + b - 1];
                sumFid += val;
                printf("  %6.1f", val);
            }
            printf("  | sum = %.1f\n", sumFid);
        }
    }

    // Final forward-folded prediction from T^(nIter)
    for (int i = 1; i <= nReco; i++) {
        mHatFinal[i] = 0.0;
        for (int j = 1; j <= nTruth; j++) {
            mHatFinal[i] += hResp->GetBinContent(i, j) * T[j];
        }
    }

    // Extract fiducial bins (b = 1..nReco -> truth bin j = fidStart + b - 1) and covariance
    for (int b1 = 1; b1 <= nReco; b1++) {
        int j1 = fidStart + b1 - 1;
        Tfid[b1] = T[j1];
        for (int b2 = 1; b2 <= nReco; b2++) {
            int j2 = fidStart + b2 - 1;
            cov[b1][b2] = 0.0;
            for (int m = 1; m <= nReco; m++) {
                cov[b1][b2] += J[j1][m] * J[j2][m] * Merr[m] * Merr[m];
            }
        }
    }
}

void step18_unfolding(TString variation = "nominal", bool applyFeedIn = true)
{
    setCuts(variation);
    TString outDir = outputDir(variation, "unfolding");
    TString base = "output/" + variation + "/";

    const int nIter = 3;

    // ---------------------------------------------------------------------------------
    // 1. Open the response (nominal phi slope + cross-check with a bound of that slope), the data yields and the bin-by-bin efficiency
    // ---------------------------------------------------------------------------------
    TFile *fFold = TFile::Open(base + "response/response.root");
    TFile *fEff  = TFile::Open(base + "mc_efficiency/mc_efficiency.root");
    TFile *fY2d  = TFile::Open(base + "yield_2d/yield_2d.root");
    TFile *fY1d  = TFile::Open(base + "yield_1d/yield_1d.root");
    if (!fFold || fFold->IsZombie() || !fEff || fEff->IsZombie() || !fY2d || fY2d->IsZombie() || !fY1d || fY1d->IsZombie()) {
        printf("Could not open response.root, mc_efficiency.root, yield_2d.root or yield_1d.root in %s\n", base.Data());
        return;
    }

    TDirectory *dAlt  = (TDirectory *)fFold->Get("alt_response");
    TDirectory *dY    = (TDirectory *)fFold->Get("rapidity");
    TDirectory *dAltY = (TDirectory *)fFold->Get("alt_response/rapidity");

    TH2D *hResp[2]          = { (TH2D *)fFold->Get("hResponseNorm"), (TH2D *)dY->Get("hResponseNorm") };
    TH1D *hPrior[2]         = { (TH1D *)fFold->Get("hPtGen"),        (TH1D *)dY->Get("hYGen") };
    TH2D *hRespAlt[2]       = { (TH2D *)dAlt->Get("hResponseNorm"),  (TH2D *)dAltY->Get("hResponseNorm") };
    TH1D *hPriorAlt[2]      = { (TH1D *)dAlt->Get("hPtGen"),         (TH1D *)dAltY->Get("hYGen") };
    TH1D *hEff[2]           = { (TH1D *)fEff->Get("eff_pt"),         (TH1D *)fEff->Get("eff_y") }; // rc / mc, bin by bin

    // Slopes b of the two generated pT shapes (step 17), for the labels
    const double phiB = ((TParameter<double> *)fFold->Get("slopeB"))->GetVal(); // nominal, fitted to the phi data
    const double altB = ((TParameter<double> *)dAlt->Get("slopeB"))->GetVal();  // alternative: a bound of the phi slope

    // The two yield sources: [source][projection]
    const int nSources = 2;
    const char *sourceName[nSources]  = { "sideband", "binfit" };
    const char *sourceTitle[nSources] = { "2-D sideband yields", "1-D bin fits" };
    const char *plotTag[nSources]     = { "", "_binfit" };
    TH1D *hDataAll[nSources][2] = { { (TH1D *)fY2d->Get("proj_pt_sub"),  (TH1D *)fY2d->Get("proj_y_sub") },
                                    { (TH1D *)fY1d->Get("yield_pt_fit"), (TH1D *)fY1d->Get("yield_y_fit") } };

    // Configuration per projection: 0 = pair pT, 1 = pair rapidity y
    const int nBins[2]          = { nPtBins, nYBins };
    const int fidStart[2]       = { 2, 2 }; // both pT and y have a lower outer bin at j = 1
    const char *tags[2]         = { "pt", "y" };
    const char *obsLabel[2]     = { "pair p_{T} [GeV/c]", "pair y" };
    TString dNTitle[2]          = { Form("Incoherent #phi: dN/dp_{T} (|y| < %g)", cutPairYMax),
                                    Form("Incoherent #phi: dN/dy (%g < p_{T} < %g GeV/c)", cutPairPtMin, cutPairPtMax) };
    const char *dNYAxis[2]      = { "dN / dp_{T} [(GeV/c)^{-1}]", "dN / dy" };
    const double xShift[2]      = { 0.008, 0.014 };
    // Bin labels, from the edges of cuts.h
    TString binLabel[2][12];
    for (int b = 0; b < nPtBins; b++) binLabel[0][b] = Form("%g-%g", ptEdges[b], ptEdges[b + 1]);
    for (int b = 0; b < nYBins; b++) binLabel[1][b] = Form("%g to %g", yEdges[b], yEdges[b + 1]);

    // Summary file; every line of the tables is also printed.
    FILE *summary = fopen(outDir + "unfolding.txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Unfolding, %s, variation %s. Iterative D'Agostini, %d iterations, feed-in correction %s.\n", sampleName, variation.Data(), nIter,
                applyFeedIn ? "applied" : "NOT applied");
        fprintf(out, "# Nominal response: phi slope b = %.6f (GeV/c)^-2; alternative: bound of the phi slope, b = %.6f (GeV/c)^-2.\n", phiB, altB);
        fprintf(out, "# Errors: data only, from the propagated covariance.\n");
    }

    // Output file. Everything is written at the end of each source.
    TFile *out = new TFile(outDir + "unfolding.root", "RECREATE");
    TParameter<int>("applyFeedIn", applyFeedIn).Write();
    TParameter<int>("nIter", nIter).Write();

    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");
    gStyle->SetPalette(kCool);

    // =====================================================================================
    // Loop over the two yield sources
    // =====================================================================================
    for (int s = 0; s < nSources; s++) {
    TH1D *hData[2] = { hDataAll[s][0], hDataAll[s][1] };
    if (!hData[0] || !hData[1]) {
        printf("Missing the data yields of source %s\n", sourceName[s]);
        return;
    }

    // Output histograms
    gROOT->cd();
    TH1D *hCorr[2], *hDN[2], *hDNAlt[2], *hFolded[2], *hRatioBBB[2];
    TH2D *hCov[2], *hCorrMat[2];
    TH1D *hDataCopy[2], *hBBBCorr[2], *hBBBDN[2];
    double foldChi2[2] = {0.0, 0.0};

    // Relative error vs iteration (1..10) for diagnostics
    const int nScanIter = 10;
    TH1D *hRelErrVsIter[2][12];

    // ---------------------------------------------------------------------------------
    // 2. Run unfolding for pT (proj = 0) and rapidity y (proj = 1)
    // ---------------------------------------------------------------------------------
    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        for (FILE *o : streams) {
            fprintf(o, "\n======================================================================\n");
            fprintf(o, "Incoherent %s unfolding (Iter %d, nominal phi b = %.2f response), yields: %s (%s)\n", tags[p], nIter, phiB, sourceName[s], sourceTitle[s]);
            fprintf(o, "======================================================================\n");
        }

        // Each response models truth-accepted pairs. Match the real data to that population.
        TH1D nominalInput(*hData[p]), alternativeInput(*hData[p]);
        nominalInput.SetDirectory(nullptr);
        alternativeInput.SetDirectory(nullptr);
        if (applyFeedIn) {
            TDirectory *nominalDir = (p == 0) ? static_cast<TDirectory *>(fFold) : dY;
            TDirectory *alternativeDir = (p == 0) ? dAlt : dAltY;
            const char *recoKey = (p == 0) ? "hPtRec" : "hYRec";
            TH1D *inside = nominalDir->Get<TH1D>(recoKey);
            TH1D *all = nominalDir->Get<TH1D>("hRecoAll");
            TH1D *insideAlt = alternativeDir->Get<TH1D>(recoKey);
            TH1D *allAlt = alternativeDir->Get<TH1D>("hRecoAll");
            if (!inside || !all || !insideAlt || !allAlt) {
                printf("Missing reconstructed MC counts for %s\n", tags[p]);
                return;
            }
            // Both counts are binned in reco. Scale the data counting error at fixed MC fraction.
            for (int b = 1; b <= nb; ++b) {
                if (all->GetBinContent(b) <= 0 || allAlt->GetBinContent(b) <= 0) {
                    printf("Empty reconstructed MC bin %d in %s\n", b, tags[p]);
                    return;
                }
                double keep = inside->GetBinContent(b) / all->GetBinContent(b);
                double keepAlt = insideAlt->GetBinContent(b) / allAlt->GetBinContent(b);
                nominalInput.SetBinContent(b, keep * hData[p]->GetBinContent(b));
                nominalInput.SetBinError(b, keep * hData[p]->GetBinError(b));
                alternativeInput.SetBinContent(b, keepAlt * hData[p]->GetBinContent(b));
                alternativeInput.SetBinError(b, keepAlt * hData[p]->GetBinError(b));
                for (FILE *o : streams)
                    fprintf(o, "  %s bin %d feed-in: nominal %.3f%%, alternative %.3f%%\n",
                            tags[p], b, 100*(1-keep), 100*(1-keepAlt));
            }
        }

        // Nominal: phi slope response and prior
        double Tfid[12] = {}, mHat[12] = {}, cov[12][12] = {};
        unfoldWithJacobian(&nominalInput, hResp[p], hPrior[p], fidStart[p], nIter, Tfid, mHat, cov, true);

        // Cross-check with the alternative response/prior
        double Talt[12] = {}, mHatAlt[12] = {}, covAlt[12][12] = {};
        unfoldWithJacobian(&alternativeInput, hRespAlt[p], hPriorAlt[p], fidStart[p], nIter, Talt, mHatAlt, covAlt, false);

        // Book 1-D histograms with exact data bin edges
        hDataCopy[p]     = (TH1D *)nominalInput.Clone(Form("data_%s_%s", tags[p], sourceName[s]));

        hCorr[p] = (TH1D *)hData[p]->Clone(Form("corrected_%s_%s", tags[p], sourceName[s]));
        hCorr[p]->SetTitle(Form("Unfolded yield (Iter %d, %s);%s;#phi #rightarrow K^{+}K^{-} per bin", nIter, sourceName[s], obsLabel[p]));
        hCorr[p]->Reset();

        hDN[p] = (TH1D *)hData[p]->Clone(Form("dN_d%s_%s", tags[p], sourceName[s]));
        hDN[p]->SetTitle(Form("%s;%s;%s", dNTitle[p].Data(), obsLabel[p], dNYAxis[p]));
        hDN[p]->Reset();

        hDNAlt[p] = (TH1D *)hData[p]->Clone(Form("alt_prior_dN_d%s_%s", tags[p], sourceName[s]));
        hDNAlt[p]->Reset();

        hFolded[p] = (TH1D *)hData[p]->Clone(Form("folded_%s_%s", tags[p], sourceName[s]));
        hFolded[p]->SetTitle(Form("Refolding check (%s, Iter %d);%s;pairs per bin", tags[p], nIter, obsLabel[p]));
        hFolded[p]->Reset();

        hRatioBBB[p] = (TH1D *)hData[p]->Clone(Form("ratio_to_bbb_%s_%s", tags[p], sourceName[s]));
        hRatioBBB[p]->SetTitle(Form("Unfolded Iter %d / 1-D Bin-by-bin;%s;Ratio to 1-D BBB", nIter, obsLabel[p]));
        hRatioBBB[p]->Reset();

        // Bin by bin, for the comparison: S / (rc/mc), as in step 19
        hBBBCorr[p] = (TH1D *)hData[p]->Clone(Form("bbb_corrected_%s_%s", tags[p], sourceName[s]));
        hBBBCorr[p]->SetTitle(Form("corrected yield, bin by bin;%s;#phi #rightarrow K^{+}K^{-} per bin", obsLabel[p]));
        hBBBCorr[p]->Reset();
        hBBBDN[p] = (TH1D *)hData[p]->Clone(Form("bbb_dN_d%s_%s", tags[p], sourceName[s]));
        hBBBDN[p]->SetTitle(Form("corrected yield, bin by bin;%s;%s", obsLabel[p], dNYAxis[p]));
        hBBBDN[p]->Reset();
        for (int b = 1; b <= nb; b++) {
            double signal = hData[p]->GetBinContent(b), signalError = hData[p]->GetBinError(b);
            double eff = hEff[p]->GetBinContent(b), effError = hEff[p]->GetBinError(b);
            double width = hData[p]->GetBinWidth(b);
            double corrected = signal / eff;
            double errorFromData = signalError / eff;
            double errorFromMC = corrected * effError / eff;
            double correctedError = std::sqrt(errorFromData * errorFromData + errorFromMC * errorFromMC);
            hBBBCorr[p]->SetBinContent(b, corrected);
            hBBBCorr[p]->SetBinError(b, correctedError);
            hBBBDN[p]->SetBinContent(b, corrected / width);
            hBBBDN[p]->SetBinError(b, correctedError / width);
        }

        // Book 2-D covariance and correlation histograms
        hCov[p] = new TH2D(Form("cov_%s_%s", tags[p], sourceName[s]),
            Form("Covariance matrix (%s, Iter %d);Truth %s bin;Truth %s bin", tags[p], nIter, tags[p], tags[p]),
            nb, 0.5, nb + 0.5, nb, 0.5, nb + 0.5);
        hCorrMat[p] = new TH2D(Form("corr_%s_%s", tags[p], sourceName[s]),
            Form("Correlation matrix (%s, Iter %d);Truth %s bin;Truth %s bin", tags[p], nIter, tags[p], tags[p]),
            nb, 0.5, nb + 0.5, nb, 0.5, nb + 0.5);

        // Fill histograms and print full table
        double total = 0.0, totalVar = 0.0, bbbTotal = 0.0;
        foldChi2[p] = 0.0;
        for (FILE *o : streams)
            fprintf(o, "\nBin   edges            Unfolded (Iter %d)           Bin-by-bin           Iter%d/BBB   dN/d%s              alt. slope (Iter %d)\n",
                    nIter, nIter, tags[p], nIter);
        for (int b = 1; b <= nb; b++) {
            double err   = std::sqrt(cov[b][b]);
            double width = hData[p]->GetBinWidth(b);
            double bbbN  = hBBBCorr[p]->GetBinContent(b);
            double bbbE  = hBBBCorr[p]->GetBinError(b);
            double ratio = Tfid[b] / bbbN;

            hCorr[p]->SetBinContent(b, Tfid[b]);
            hCorr[p]->SetBinError(b, err);
            hDN[p]->SetBinContent(b, Tfid[b] / width);
            hDN[p]->SetBinError(b, err / width);
            hDNAlt[p]->SetBinContent(b, Talt[b] / width);
            hDNAlt[p]->SetBinError(b, std::sqrt(covAlt[b][b]) / width);
            hFolded[p]->SetBinContent(b, mHat[b]);
            hFolded[p]->SetBinError(b, 0.0);
            hRatioBBB[p]->SetBinContent(b, ratio);
            hRatioBBB[p]->SetBinError(b, 0.0);

            double pull = (nominalInput.GetBinContent(b) - mHat[b]) / nominalInput.GetBinError(b);
            foldChi2[p] += pull * pull;

            total    += Tfid[b];
            bbbTotal += bbbN;
            for (int b2 = 1; b2 <= nb; b2++) {
                totalVar += cov[b][b2];
                hCov[p]->SetBinContent(b, b2, cov[b][b2]);
                double err2 = std::sqrt(cov[b2][b2]);
                double corr = (err > 0 && err2 > 0) ? cov[b][b2] / (err * err2) : 0.0;
                hCorrMat[p]->SetBinContent(b, b2, corr);
            }

            const char *lbl = binLabel[p][b - 1].Data();
            hCov[p]->GetXaxis()->SetBinLabel(b, lbl);
            hCov[p]->GetYaxis()->SetBinLabel(b, lbl);
            hCorrMat[p]->GetXaxis()->SetBinLabel(b, lbl);
            hCorrMat[p]->GetYaxis()->SetBinLabel(b, lbl);

            for (FILE *o : streams)
                fprintf(o, "%2d  [%6.3f, %6.3f]  %8.3f +- %6.3f (%4.1f%%)  %8.3f +- %6.3f    %.4f     %7.1f +- %5.1f   %8.3f\n",
                        b, hData[p]->GetBinLowEdge(b), hData[p]->GetBinLowEdge(b + 1),
                        Tfid[b], err, 100.0 * err / Tfid[b], bbbN, bbbE, ratio, Tfid[b] / width, err / width, Talt[b]);
        }
        for (FILE *o : streams) {
            fprintf(o, "Sum                  %8.3f +- %6.3f (%4.1f%%)  %8.3f              %.4f\n",
                    total, std::sqrt(totalVar), 100.0 * std::sqrt(totalVar) / total, bbbTotal, total / bbbTotal);
            fprintf(o, "Refolding chi2 (%d bins) = %.4f\n", nb, foldChi2[p]);

            fprintf(o, "\nCorrelation matrix (%s, Iter %d):\n", tags[p], nIter);
            for (int b = 1; b <= nb; b++) {
                fprintf(o, "  Bin %d:", b);
                for (int b2 = 1; b2 <= nb; b2++) {
                    fprintf(o, "  %+.2f", hCorrMat[p]->GetBinContent(b, b2));
                }
                fprintf(o, "\n");
            }
        }

        // Scan relative statistical error vs iteration 1..10
        for (int b = 1; b <= nb; b++) {
            hRelErrVsIter[p][b - 1] = new TH1D(Form("relErr_%s_bin%d_%s", tags[p], b, sourceName[s]),
                binLabel[p][b - 1], nScanIter, 0.5, nScanIter + 0.5);
        }
        for (int it = 1; it <= nScanIter; it++) {
            double Tscan[12] = {}, mScan[12] = {}, covScan[12][12] = {};
            unfoldWithJacobian(&nominalInput, hResp[p], hPrior[p], fidStart[p], it, Tscan, mScan, covScan, false);
            for (int b = 1; b <= nb; b++) {
                double relPct = 100.0 * std::sqrt(covScan[b][b]) / Tscan[b];
                hRelErrVsIter[p][b - 1]->SetBinContent(it, relPct);
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // 3. Plot unfolding_pt.pdf/png and unfolding_y.pdf/png
    //    Left: dN/dx (Unfolding Iter 3 vs Bin-by-bin + alternative slope) + ratio; Right: Corr TH2
    // ---------------------------------------------------------------------------------
    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        double xMin = (p == 0) ? ptEdges[0] - 0.02 : yEdges[0] - 0.04;
        double xMax = (p == 0) ? ptEdges[nPtBins] + 0.02 : yEdges[nYBins] + 0.04;

        TGraphErrors *gBBB  = new TGraphErrors(nb);
        TGraphErrors *gUnf  = new TGraphErrors(nb);
        TGraphErrors *gAlt  = new TGraphErrors(nb);
        TGraphErrors *gRat  = new TGraphErrors(nb);

        // Upper end of the dN/dx axis: above the highest point with its error, room for the legend
        double dNMax = 0;
        for (int b = 1; b <= nb; b++) {
            double x = hDN[p]->GetBinCenter(b);
            double w = hDN[p]->GetBinWidth(b);
            double dx = xShift[p];

            gBBB->SetPoint(b - 1, x - 1.5 * dx, hBBBDN[p]->GetBinContent(b));
            gBBB->SetPointError(b - 1, 0, hBBBDN[p]->GetBinError(b));

            gUnf->SetPoint(b - 1, x + 0.9 * dx, hDN[p]->GetBinContent(b));
            gUnf->SetPointError(b - 1, 0, hDN[p]->GetBinError(b));

            gAlt->SetPoint(b - 1, x + 1.9 * dx, hDNAlt[p]->GetBinContent(b));
            gAlt->SetPointError(b - 1, 0, 0);

            gRat->SetPoint(b - 1, x, hRatioBBB[p]->GetBinContent(b));
            gRat->SetPointError(b - 1, 0.5 * w, 0);

            double top = 1.35 * (hDN[p]->GetBinContent(b) + hDN[p]->GetBinError(b));
            if (top > dNMax) dNMax = top;
            top = 1.35 * (hBBBDN[p]->GetBinContent(b) + hBBBDN[p]->GetBinError(b));
            if (top > dNMax) dNMax = top;
        }

        TCanvas *c = new TCanvas(Form("c_%s_%s", tags[p], sourceName[s]), Form("Incoherent Unfolding %s", tags[p]), 1360, 640);
        TPad *pLT = new TPad(Form("pLT_%s_%s", tags[p], sourceName[s]), "", 0.0, 0.32, 0.50, 1.0);
        pLT->SetLeftMargin(0.16); pLT->SetRightMargin(0.04); pLT->SetTopMargin(0.10); pLT->SetBottomMargin(0.02); pLT->Draw();
        TPad *pLB = new TPad(Form("pLB_%s_%s", tags[p], sourceName[s]), "", 0.0, 0.0, 0.50, 0.32);
        pLB->SetLeftMargin(0.16); pLB->SetRightMargin(0.04); pLB->SetTopMargin(0.03); pLB->SetBottomMargin(0.30); pLB->Draw();
        TPad *pR  = new TPad(Form("pR_%s_%s", tags[p], sourceName[s]),  "", 0.50, 0.0, 1.0, 1.0);
        pR->SetLeftMargin(0.22); pR->SetRightMargin(0.15); pR->SetTopMargin(0.10); pR->SetBottomMargin(0.18); pR->Draw();

        // Top-left: dN/dx
        pLT->cd();
        TH1D *fTop = new TH1D(Form("fTop_%s_%s", tags[p], sourceName[s]), Form("%s, %s;%s;%s", dNTitle[p].Data(), sourceTitle[s], obsLabel[p], dNYAxis[p]), 10, xMin, xMax);
        fTop->SetMinimum(0);
        fTop->SetMaximum(dNMax);
        fTop->GetXaxis()->SetLabelSize(0);
        fTop->GetYaxis()->SetTitleSize(0.055);
        fTop->GetYaxis()->SetTitleOffset(1.35);
        fTop->GetYaxis()->SetLabelSize(0.046);
        fTop->Draw();

        // Vertical bin boundaries
        for (int b = 1; b < nb; b++) {
            double edge = hData[p]->GetBinLowEdge(b + 1);
            TLine *l = new TLine(edge, 0, edge, dNMax);
            l->SetLineStyle(3);
            l->SetLineColor(kGray + 1);
            l->Draw();
        }

        gBBB->SetMarkerStyle(20);  gBBB->SetMarkerSize(1.10);  gBBB->SetMarkerColor(kBlack);     gBBB->SetLineColor(kBlack);     gBBB->SetLineWidth(2);  gBBB->Draw("P SAME");
        gUnf->SetMarkerStyle(21);  gUnf->SetMarkerSize(1.05);  gUnf->SetMarkerColor(kRed + 1);   gUnf->SetLineColor(kRed + 1);   gUnf->SetLineWidth(2);  gUnf->Draw("P SAME");
        gAlt->SetMarkerStyle(26);  gAlt->SetMarkerSize(1.00);  gAlt->SetMarkerColor(kBlue + 1);  gAlt->Draw("P SAME");

        TLegend *leg = (p == 0)
            ? new TLegend(0.38, 0.67, 0.94, 0.88)
            : new TLegend(0.20, 0.69, 0.80, 0.88);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.036);
        leg->AddEntry(gBBB, Form("1-D bin-by-bin (rc/mc, #phi b=%.2f)", phiB), "pe");
        leg->AddEntry(gUnf, Form("1-D unfolding Iter %d (#phi b=%.2f, Jacobian err)", nIter, phiB), "pe");
        leg->AddEntry(gAlt, Form("1-D unfolding Iter %d (b=%.2f, center)", nIter, altB), "p");
        leg->Draw();

        // Bottom-left: ratio to 1-D bin-by-bin
        pLB->cd();
        TH1D *fBot = new TH1D(Form("fBot_%s_%s", tags[p], sourceName[s]), Form(";%s;Ratio to 1-D BBB", obsLabel[p]), 10, xMin, xMax);
        fBot->SetMinimum(0.85);
        fBot->SetMaximum(1.15);
        fBot->GetXaxis()->SetTitleSize(0.11);
        fBot->GetXaxis()->SetLabelSize(0.10);
        fBot->GetYaxis()->SetTitleSize(0.10);
        fBot->GetYaxis()->SetTitleOffset(0.68);
        fBot->GetYaxis()->SetLabelSize(0.09);
        fBot->GetYaxis()->SetNdivisions(505);
        fBot->Draw();

        TLine *unity = new TLine(xMin, 1.0, xMax, 1.0);
        unity->SetLineStyle(2);
        unity->SetLineColor(kGray + 2);
        unity->Draw();

        gRat->SetMarkerStyle(21);  gRat->SetMarkerSize(1.05);  gRat->SetMarkerColor(kRed + 1);   gRat->SetLineColor(kRed + 1);   gRat->SetLineWidth(2); gRat->Draw("P SAME");

        // Right: correlation matrix TH2D
        pR->cd();
        hCorrMat[p]->SetMinimum(-0.5);
        hCorrMat[p]->SetMaximum(1.0);
        hCorrMat[p]->GetXaxis()->SetLabelSize(p == 0 ? 0.030 : 0.034);
        hCorrMat[p]->GetYaxis()->SetLabelSize(p == 0 ? 0.030 : 0.034);
        hCorrMat[p]->GetXaxis()->LabelsOption("v");
        hCorrMat[p]->GetXaxis()->SetTitleOffset(2.1);
        hCorrMat[p]->GetYaxis()->SetTitleOffset(2.5);
        hCorrMat[p]->SetMarkerSize(p == 0 ? 1.45 : 1.75);
        hCorrMat[p]->Draw("COLZ TEXT");

        c->Print(outDir + Form("unfolding_%s%s.pdf", tags[p], plotTag[s]));
        c->Print(outDir + Form("unfolding_%s%s.png", tags[p], plotTag[s]));
    }

    // ---------------------------------------------------------------------------------
    // 4. Plot diagnostics: refolding check (left) + relative error vs nIter (right)
    // ---------------------------------------------------------------------------------
    TCanvas *cDiag = new TCanvas(Form("cDiag_%s", sourceName[s]), "Incoherent unfolding diagnostics", 1260, 860);
    cDiag->Divide(2, 2);
    const int binCols[7] = { kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2 };
    const int binMrk[7]  = { 20, 21, 22, 23, 24, 25, 26 };

    for (int p = 0; p < 2; p++) {
        // Left: measured data vs forward-folded Iter 3 prediction
        cDiag->cd(2 * p + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);

        // Upper end of the axis: above the highest data point with its error, room for the legend
        double dataMax = 0;
        for (int b = 1; b <= nBins[p]; b++) {
            double top = 1.25 * (hDataCopy[p]->GetBinContent(b) + hDataCopy[p]->GetBinError(b));
            if (top > dataMax) dataMax = top;
        }

        TH1D *hD = (TH1D *)hDataCopy[p]->Clone(Form("hDataDiag_%s_%s", tags[p], sourceName[s]));
        hD->SetTitle(Form("Refolding check (%s, Iter %d), %s;%s;pairs per bin", tags[p], nIter, sourceTitle[s], obsLabel[p]));
        hD->SetMinimum(0.0);
        hD->SetMaximum(dataMax);
        hD->SetMarkerStyle(20); hD->SetMarkerColor(kBlack); hD->SetLineColor(kBlack); hD->SetLineWidth(2);
        hD->Draw("E");

        hFolded[p]->SetLineColor(kRed + 1); hFolded[p]->SetLineWidth(2); hFolded[p]->SetMarkerStyle(24); hFolded[p]->SetMarkerColor(kRed + 1);
        hFolded[p]->Draw("HIST SAME");
        hFolded[p]->Draw("P SAME");

        TLegend *legR = new TLegend(0.18, 0.72, 0.62, 0.87);
        legR->SetBorderSize(0); legR->SetFillStyle(0); legR->SetTextSize(0.042);
        legR->AddEntry(hD, applyFeedIn ? "Data (feed-in corrected)" : "Measured data (M_{i})", "pe");
        legR->AddEntry(hFolded[p], Form("Refolded Iter %d (#hat{M}_{i})", nIter), "lp");
        legR->Draw();

        TLatex lat;
        lat.SetNDC(); lat.SetTextSize(0.042);
        lat.DrawLatex(0.65, 0.82, Form("#chi^{2} = %.4f (%d bins)", foldChi2[p], nBins[p]));

        // Right: relative statistical error vs nIter
        cDiag->cd(2 * p + 2);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);

        // Upper end of the axis: above the largest relative error of the scan, room for the legend
        double errMax = 0;
        for (int b = 0; b < nBins[p]; b++) {
            double top = 1.35 * hRelErrVsIter[p][b]->GetMaximum();
            if (top > errMax) errMax = top;
        }

        TH1D *fErr = new TH1D(Form("fErr_%s_%s", tags[p], sourceName[s]),
            Form("Statistical error vs nIter (%s);Number of iterations;Relative error [%%]", tags[p]),
            nScanIter, 0.5, nScanIter + 0.5);
        fErr->SetMinimum(10.0);
        fErr->SetMaximum(errMax);
        fErr->Draw();

        TLegend *legE = new TLegend(0.55, 0.62, 0.94, 0.88);
        legE->SetNColumns(p == 0 ? 2 : 1);
        legE->SetBorderSize(0); legE->SetFillStyle(0); legE->SetTextSize(0.032);
        for (int b = 0; b < nBins[p]; b++) {
            hRelErrVsIter[p][b]->SetLineColor(binCols[b % 7]);
            hRelErrVsIter[p][b]->SetMarkerColor(binCols[b % 7]);
            hRelErrVsIter[p][b]->SetMarkerStyle(binMrk[b % 7]);
            hRelErrVsIter[p][b]->SetLineWidth(2);
            hRelErrVsIter[p][b]->Draw("LP SAME");
            legE->AddEntry(hRelErrVsIter[p][b], hRelErrVsIter[p][b]->GetTitle(), "lp");
        }
        legE->Draw();

        TLine *lIter = new TLine(nIter, 10.0, nIter, errMax);
        lIter->SetLineStyle(2);
        lIter->SetLineColor(kRed + 1);
        lIter->Draw();
    }

    cDiag->Print(outDir + Form("unfolding_diagnostics%s.pdf", plotTag[s]));
    cDiag->Print(outDir + Form("unfolding_diagnostics%s.png", plotTag[s]));

    // ---------------------------------------------------------------------------------
    // 5. Save everything of this source to unfolding.root
    // ---------------------------------------------------------------------------------
    out->cd();
    for (int p = 0; p < 2; p++) {
        hCorr[p]->Write();
        hDN[p]->Write();
        hDNAlt[p]->Write();
        hCov[p]->Write();
        hCorrMat[p]->Write();
        hFolded[p]->Write();
        hRatioBBB[p]->Write();
        hDataCopy[p]->Write();
        hBBBCorr[p]->Write();
        hBBBDN[p]->Write();
        for (int b = 0; b < nBins[p]; b++) {
            hRelErrVsIter[p][b]->Write();
        }
    }
    gROOT->cd();
    } // end of the loop over the yield sources

    out->Close();
    fclose(summary);
    printf("\nWrote %sunfolding.root, unfolding.txt, unfolding_pt.{pdf,png}, unfolding_y.{pdf,png}, unfolding_diagnostics.{pdf,png} (and _binfit)\n", outDir.Data());
}
