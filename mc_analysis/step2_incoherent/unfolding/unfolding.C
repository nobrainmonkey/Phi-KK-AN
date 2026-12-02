// Run from mc_analysis/step2_incoherent/unfolding/:
//     root -l -b -q unfolding.C
// Pass false to disable the bin-wise feed-in correction on real data.
//
// Exact mirror of step1_coherent/unfolding/unfolding.C for incoherent phi -> K+K- yields.
// 1-D Iterative D'Agostini unfolding with exact 3-term Jacobian covariance propagation
// in pair pT (7 bins, 0.3-0.9 GeV/c) and pair rapidity y (5 bins, -0.5 to 0.5).
//
// Inputs:
//     ../folding/folding.root   (hDataPt, hDataY, full-statistics hResponseNorm, hPtGen, hYGen)
//     ../bin_by_bin.root        (1-D bin-by-bin, copied in for comparison)
//     ../bin_by_bin_2d.root     (2-D bin-by-bin projected to 1-D, copied in for comparison)
//
// Outputs (written beside this macro):
//     unfolding.root                 (corrected_pt/y, dN_dpt/dy, cov/corr TH2Ds, folded checks, bin-by-bin copies)
//     unfolding_pt.pdf/png           (dN/dpT vs bin-by-bin + ratio + Iter 3 correlation matrix)
//     unfolding_y.pdf/png            (dN/dy  vs bin-by-bin + ratio + Iter 3 correlation matrix)
//     unfolding_diagnostics.pdf/png  (refolding check + statistical error vs nIter for pT and y)
//
// Bin edges (same as ../folding/folding.C):
//     pT reco  (7 bins): {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900}               GeV/c
//     pT truth (9 bins): {0.200, 0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900, 1.000} GeV/c (fiducial j = 2..8; outer j = 1, 9)
//     y  reco  (5 bins): {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50}
//     y  truth (7 bins): {-0.55, -0.50, -0.30, -0.10, 0.10, 0.30, 0.50, 0.55}                   (fiducial j = 2..6; outer j = 1, 7)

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
#include <cmath>
#include <cstdio>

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

    for (int i = 1; i <= nReco; i++) {
        M[i]    = hData->GetBinContent(i);
        Merr[i] = hData->GetBinError(i);
    }

    for (int j = 1; j <= nTruth; j++) {
        T[j] = hPrior->GetBinContent(j);
        eps[j] = 0.0;
        for (int i = 1; i <= nReco; i++) {
            eps[j] += hResp->GetBinContent(i, j);
        }
    }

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

void unfolding(bool applyFeedIn = true)
{
    const int nIter = 3;

    // ---------------------------------------------------------------------------------
    // 1. Open folding.root (nominal b=3.43 + alt b=4.23 cross-check) and bin_by_bin.root
    // ---------------------------------------------------------------------------------
    TFile *fFold     = TFile::Open("../folding/folding.root");
    TFile *fBBB      = TFile::Open("../bin_by_bin.root");        // phi slope (b = 3.43), 1-D
    TFile *fBBB2     = TFile::Open("../bin_by_bin_2d.root");     // phi slope (b = 3.43), 2-D projected
    TFile *fBBB_rho  = TFile::Open("../bin_by_bin_rho.root");    // rho slope (b = 4.24), 1-D
    TFile *fBBB2_rho = TFile::Open("../bin_by_bin_2d_rho.root"); // rho slope (b = 4.24), 2-D projected
    if (!fFold || fFold->IsZombie() || !fBBB || fBBB->IsZombie() || !fBBB2 || fBBB2->IsZombie() ||
        !fBBB_rho || fBBB_rho->IsZombie() || !fBBB2_rho || fBBB2_rho->IsZombie()) {
        printf("Could not open folding.root or 1-D/2-D bin-by-bin files\n");
        return;
    }

    TDirectory *dAlt  = (TDirectory *)fFold->Get("rho_response");
    TDirectory *dY    = (TDirectory *)fFold->Get("rapidity");
    TDirectory *dAltY = (TDirectory *)fFold->Get("rho_response/rapidity");

    TH1D *hData[2]          = { (TH1D *)fFold->Get("hDataPt"),       (TH1D *)fFold->Get("hDataY") };
    TH2D *hResp[2]          = { (TH2D *)fFold->Get("hResponseNorm"), (TH2D *)dY->Get("hResponseNorm") };
    TH1D *hPrior[2]         = { (TH1D *)fFold->Get("hPtGen"),        (TH1D *)dY->Get("hYGen") };
    TH2D *hRespAlt[2]       = { (TH2D *)dAlt->Get("hResponseNorm"),  (TH2D *)dAltY->Get("hResponseNorm") };
    TH1D *hPriorAlt[2]      = { (TH1D *)dAlt->Get("hPtGen"),         (TH1D *)dAltY->Get("hYGen") };
    TH1D *hBBB_corr[2]      = { (TH1D *)fBBB->Get("corrected_pt"),      (TH1D *)fBBB->Get("corrected_y") };
    TH1D *hBBB_dN[2]        = { (TH1D *)fBBB->Get("dN_dpt"),            (TH1D *)fBBB->Get("dN_dy") };
    TH1D *hBBB2_corr[2]     = { (TH1D *)fBBB2->Get("corrected_pt"),     (TH1D *)fBBB2->Get("corrected_y") };
    TH1D *hBBB2_dN[2]       = { (TH1D *)fBBB2->Get("dN_dpt"),           (TH1D *)fBBB2->Get("dN_dy") };
    TH1D *hBBBRho_dN[2]     = { (TH1D *)fBBB_rho->Get("dN_dpt"),        (TH1D *)fBBB_rho->Get("dN_dy") };
    TH1D *hBBB2Rho_dN[2]    = { (TH1D *)fBBB2_rho->Get("dN_dpt"),       (TH1D *)fBBB2_rho->Get("dN_dy") };

    // Configuration per projection: 0 = pair pT (7 bins), 1 = pair rapidity y (5 bins)
    const int nBins[2]          = { 7, 5 };
    const int fidStart[2]       = { 2, 2 }; // both pT and y have a lower outer bin at j = 1
    const char *tags[2]         = { "pt", "y" };
    const char *obsLabel[2]     = { "pair p_{T} [GeV/c]", "pair y" };
    const char *dNTitle[2]      = { "Incoherent #phi: dN/dp_{T} (|y| < 0.5)", "Incoherent #phi: dN/dy (0.3 < p_{T} < 0.9 GeV/c)" };
    const char *dNYAxis[2]      = { "dN / dp_{T} [(GeV/c)^{-1}]", "dN / dy" };
    const double dNMax[2]       = { 4300.0, 1750.0 };
    const double xShift[2]      = { 0.008, 0.014 };
    const char *binLabelsPt[7]  = { "0.30-0.425", "0.425-0.525", "0.525-0.60", "0.60-0.675", "0.675-0.75", "0.75-0.825", "0.825-0.90" };
    const char *binLabelsY[5]   = { "-0.5 to -0.3", "-0.3 to -0.1", "-0.1 to 0.1", "0.1 to 0.3", "0.3 to 0.5" };

    gROOT->cd();
    TH1D *hCorr[2], *hDN[2], *hDNAlt[2], *hFolded[2], *hRatioBBB[2], *hRatioBBB2[2];
    TH2D *hCov[2], *hCorrMat[2];
    TH1D *hDataCopy[2], *hBBBCorrCopy[2], *hBBBDNCopy[2], *hBBB2CorrCopy[2], *hBBB2DNCopy[2];
    double foldChi2[2] = {0.0, 0.0};

    const int nScanIter = 10;
    TH1D *hRelErrVsIter[2][7];

    // ---------------------------------------------------------------------------------
    // 2. Run unfolding for pT (proj = 0) and rapidity y (proj = 1)
    // ---------------------------------------------------------------------------------
    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        printf("\n======================================================================\n");
        printf("Incoherent %s unfolding (Iter %d, nominal phi b = 3.43 response)\n", tags[p], nIter);
        printf("======================================================================\n");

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
                printf("  %s bin %d feed-in: nominal %.3f%%, alternative %.3f%%\n",
                       tags[p], b, 100*(1-keep), 100*(1-keepAlt));
            }
        }

        double Tfid[12] = {}, mHat[12] = {}, cov[12][12] = {};
        unfoldWithJacobian(&nominalInput, hResp[p], hPrior[p], fidStart[p], nIter, Tfid, mHat, cov, true);

        // Cross-check with alternative (+2 sigma, b = 4.23) response/prior
        double Talt[12] = {}, mHatAlt[12] = {}, covAlt[12][12] = {};
        unfoldWithJacobian(&alternativeInput, hRespAlt[p], hPriorAlt[p], fidStart[p], nIter, Talt, mHatAlt, covAlt, false);

        hDataCopy[p]     = (TH1D *)nominalInput.Clone(Form("data_%s", tags[p]));
        hBBBCorrCopy[p]  = (TH1D *)hBBB_corr[p]->Clone(Form("bbb_corrected_%s", tags[p]));
        hBBBDNCopy[p]    = (TH1D *)hBBB_dN[p]->Clone(Form("bbb_dN_d%s", tags[p]));
        hBBB2CorrCopy[p] = (TH1D *)hBBB2_corr[p]->Clone(Form("bbb2d_corrected_%s", tags[p]));
        hBBB2DNCopy[p]   = (TH1D *)hBBB2_dN[p]->Clone(Form("bbb2d_dN_d%s", tags[p]));

        hCorr[p] = (TH1D *)hData[p]->Clone(Form("corrected_%s", tags[p]));
        hCorr[p]->SetTitle(Form("Unfolded yield (Iter %d);%s;#phi per bin", nIter, obsLabel[p]));
        hCorr[p]->Reset();

        hDN[p] = (TH1D *)hData[p]->Clone(Form("dN_d%s", tags[p]));
        hDN[p]->SetTitle(Form("%s;%s;%s", dNTitle[p], obsLabel[p], dNYAxis[p]));
        hDN[p]->Reset();

        hDNAlt[p] = (TH1D *)hData[p]->Clone(Form("alt_prior_dN_d%s", tags[p]));
        hDNAlt[p]->Reset();

        hFolded[p] = (TH1D *)hData[p]->Clone(Form("folded_%s", tags[p]));
        hFolded[p]->SetTitle(Form("Refolding check (%s, Iter %d);%s;pairs per bin", tags[p], nIter, obsLabel[p]));
        hFolded[p]->Reset();

        hRatioBBB[p] = (TH1D *)hData[p]->Clone(Form("ratio_to_bbb_%s", tags[p]));
        hRatioBBB[p]->SetTitle(Form("Unfolded Iter %d / 1-D Bin-by-bin;%s;Ratio to 1-D BBB", nIter, obsLabel[p]));
        hRatioBBB[p]->Reset();

        hRatioBBB2[p] = (TH1D *)hData[p]->Clone(Form("ratio_bbb2d_to_bbb1d_%s", tags[p]));
        hRatioBBB2[p]->SetTitle(Form("2-D Bin-by-bin / 1-D Bin-by-bin;%s;Ratio to 1-D BBB", obsLabel[p]));
        hRatioBBB2[p]->Reset();

        hCov[p] = new TH2D(Form("cov_%s", tags[p]),
            Form("Covariance matrix (%s, Iter %d);Truth %s bin;Truth %s bin", tags[p], nIter, tags[p], tags[p]),
            nb, 0.5, nb + 0.5, nb, 0.5, nb + 0.5);
        hCorrMat[p] = new TH2D(Form("corr_%s", tags[p]),
            Form("Correlation matrix (%s, Iter %d);Truth %s bin;Truth %s bin", tags[p], nIter, tags[p], tags[p]),
            nb, 0.5, nb + 0.5, nb, 0.5, nb + 0.5);

        double total = 0.0, totalVar = 0.0, bbbTotal = 0.0;
        foldChi2[p] = 0.0;
        printf("\nBin   edges            Unfolded (Iter %d)       Bin-by-bin         Iter%d/BBB   dN/d%s\n",
               nIter, nIter, tags[p]);
        for (int b = 1; b <= nb; b++) {
            double err   = std::sqrt(cov[b][b]);
            double width = hData[p]->GetBinWidth(b);
            double bbbN  = hBBB_corr[p]->GetBinContent(b);
            double bbbE  = hBBB_corr[p]->GetBinError(b);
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
            hRatioBBB2[p]->SetBinContent(b, hBBB2_corr[p]->GetBinContent(b) / bbbN);
            hRatioBBB2[p]->SetBinError(b, 0.0);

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

            const char *lbl = (p == 0) ? binLabelsPt[b - 1] : binLabelsY[b - 1];
            hCov[p]->GetXaxis()->SetBinLabel(b, lbl);
            hCov[p]->GetYaxis()->SetBinLabel(b, lbl);
            hCorrMat[p]->GetXaxis()->SetBinLabel(b, lbl);
            hCorrMat[p]->GetYaxis()->SetBinLabel(b, lbl);

            printf("%2d  [%6.3f, %6.3f]  %7.1f +- %5.1f (%4.1f%%)  %7.1f +- %5.1f    %.3f     %7.1f +- %5.1f\n",
                   b, hData[p]->GetBinLowEdge(b), hData[p]->GetBinLowEdge(b + 1),
                   Tfid[b], err, 100.0 * err / Tfid[b], bbbN, bbbE, ratio, Tfid[b] / width, err / width);
        }
        printf("Sum                  %7.1f +- %5.1f (%4.1f%%)  %7.1f            %.3f\n",
               total, std::sqrt(totalVar), 100.0 * std::sqrt(totalVar) / total, bbbTotal, total / bbbTotal);
        printf("Refolding chi2 (%d bins) = %.4f\n", nb, foldChi2[p]);

        printf("\nCorrelation matrix (%s, Iter %d):\n", tags[p], nIter);
        for (int b = 1; b <= nb; b++) {
            printf("  Bin %d:", b);
            for (int b2 = 1; b2 <= nb; b2++) {
                printf("  %+.2f", hCorrMat[p]->GetBinContent(b, b2));
            }
            printf("\n");
        }

        // Scan relative statistical error vs iteration 1..10
        for (int b = 1; b <= nb; b++) {
            const char *lbl = (p == 0) ? binLabelsPt[b - 1] : binLabelsY[b - 1];
            hRelErrVsIter[p][b - 1] = new TH1D(Form("relErr_%s_bin%d", tags[p], b),
                lbl, nScanIter, 0.5, nScanIter + 0.5);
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
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");
    gStyle->SetPalette(kCool);

    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        double xMin = (p == 0) ? 0.28 : -0.54;
        double xMax = (p == 0) ? 0.92 : 0.54;

        TGraphErrors *gBBB  = new TGraphErrors(nb);
        TGraphErrors *gBBB2 = new TGraphErrors(nb);
        TGraphErrors *gUnf  = new TGraphErrors(nb);
        TGraphErrors *gAlt  = new TGraphErrors(nb);
        TGraphErrors *gRat  = new TGraphErrors(nb);
        TGraphErrors *gRat2 = new TGraphErrors(nb);

        for (int b = 1; b <= nb; b++) {
            double x = hDN[p]->GetBinCenter(b);
            double w = hDN[p]->GetBinWidth(b);
            double dx = xShift[p];

            gBBB->SetPoint(b - 1, x - 1.5 * dx, hBBB_dN[p]->GetBinContent(b));
            gBBB->SetPointError(b - 1, 0, hBBB_dN[p]->GetBinError(b));

            gBBB2->SetPoint(b - 1, x - 0.3 * dx, hBBB2_dN[p]->GetBinContent(b));
            gBBB2->SetPointError(b - 1, 0, hBBB2_dN[p]->GetBinError(b));

            gUnf->SetPoint(b - 1, x + 0.9 * dx, hDN[p]->GetBinContent(b));
            gUnf->SetPointError(b - 1, 0, hDN[p]->GetBinError(b));

            gAlt->SetPoint(b - 1, x + 1.9 * dx, hDNAlt[p]->GetBinContent(b));
            gAlt->SetPointError(b - 1, 0, 0);

            gRat->SetPoint(b - 1, x, hRatioBBB[p]->GetBinContent(b));
            gRat->SetPointError(b - 1, 0.5 * w, 0);

            gRat2->SetPoint(b - 1, x, hRatioBBB2[p]->GetBinContent(b));
            gRat2->SetPointError(b - 1, 0, 0);
        }

        TCanvas *c = new TCanvas(Form("c_%s", tags[p]), Form("Incoherent Unfolding %s", tags[p]), 1360, 640);
        TPad *pLT = new TPad(Form("pLT_%s", tags[p]), "", 0.0, 0.32, 0.50, 1.0);
        pLT->SetLeftMargin(0.16); pLT->SetRightMargin(0.04); pLT->SetTopMargin(0.10); pLT->SetBottomMargin(0.02); pLT->Draw();
        TPad *pLB = new TPad(Form("pLB_%s", tags[p]), "", 0.0, 0.0, 0.50, 0.32);
        pLB->SetLeftMargin(0.16); pLB->SetRightMargin(0.04); pLB->SetTopMargin(0.03); pLB->SetBottomMargin(0.30); pLB->Draw();
        TPad *pR  = new TPad(Form("pR_%s", tags[p]),  "", 0.50, 0.0, 1.0, 1.0);
        pR->SetLeftMargin(0.22); pR->SetRightMargin(0.15); pR->SetTopMargin(0.10); pR->SetBottomMargin(0.18); pR->Draw();

        pLT->cd();
        TH1D *fTop = new TH1D(Form("fTop_%s", tags[p]), Form("%s;%s;%s", dNTitle[p], obsLabel[p], dNYAxis[p]), 10, xMin, xMax);
        fTop->SetMinimum(0);
        fTop->SetMaximum(dNMax[p]);
        fTop->GetXaxis()->SetLabelSize(0);
        fTop->GetYaxis()->SetTitleSize(0.055);
        fTop->GetYaxis()->SetTitleOffset(1.35);
        fTop->GetYaxis()->SetLabelSize(0.046);
        fTop->Draw();

        for (int b = 1; b < nb; b++) {
            double edge = hData[p]->GetBinLowEdge(b + 1);
            TLine *l = new TLine(edge, 0, edge, dNMax[p]);
            l->SetLineStyle(3);
            l->SetLineColor(kGray + 1);
            l->Draw();
        }

        gBBB->SetMarkerStyle(20);  gBBB->SetMarkerSize(1.10);  gBBB->SetMarkerColor(kBlack);     gBBB->SetLineColor(kBlack);     gBBB->SetLineWidth(2);  gBBB->Draw("P SAME");
        gBBB2->SetMarkerStyle(22); gBBB2->SetMarkerSize(1.15); gBBB2->SetMarkerColor(kGreen + 2); gBBB2->SetLineColor(kGreen + 2); gBBB2->SetLineWidth(2); gBBB2->Draw("P SAME");
        gUnf->SetMarkerStyle(21);  gUnf->SetMarkerSize(1.05);  gUnf->SetMarkerColor(kRed + 1);   gUnf->SetLineColor(kRed + 1);   gUnf->SetLineWidth(2);  gUnf->Draw("P SAME");
        gAlt->SetMarkerStyle(26);  gAlt->SetMarkerSize(1.00);  gAlt->SetMarkerColor(kBlue + 1);  gAlt->Draw("P SAME");

        TLegend *leg = (p == 0)
            ? new TLegend(0.38, 0.63, 0.94, 0.88)
            : new TLegend(0.20, 0.65, 0.80, 0.88);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.036);
        leg->AddEntry(gBBB, "1-D bin-by-bin (rc/mc, #phi b=3.43)", "pe");
        leg->AddEntry(gBBB2, "2-D bin-by-bin (rc/mc, projected)", "pe");
        leg->AddEntry(gUnf, Form("1-D unfolding Iter %d (#phi b=3.43, Jacobian err)", nIter), "pe");
        leg->AddEntry(gAlt, Form("1-D unfolding Iter %d (#rho b=4.26, center)", nIter), "p");
        leg->Draw();

        pLB->cd();
        TH1D *fBot = new TH1D(Form("fBot_%s", tags[p]), Form(";%s;Ratio to 1-D BBB", obsLabel[p]), 10, xMin, xMax);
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
        gRat2->SetMarkerStyle(22); gRat2->SetMarkerSize(1.15); gRat2->SetMarkerColor(kGreen + 2); gRat2->Draw("P SAME");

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

        c->Print(Form("unfolding_%s.pdf", tags[p]));
        c->Print(Form("unfolding_%s.png", tags[p]));
    }

    // ---------------------------------------------------------------------------------
    // 4. Plot diagnostics: refolding check (left) + relative error vs nIter (right)
    // ---------------------------------------------------------------------------------
    TCanvas *cDiag = new TCanvas("cDiag", "Incoherent unfolding diagnostics", 1260, 860);
    cDiag->Divide(2, 2);
    const int binCols[7] = { kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2 };
    const int binMrk[7]  = { 20, 21, 22, 23, 24, 25, 26 };

    for (int p = 0; p < 2; p++) {
        cDiag->cd(2 * p + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);

        TH1D *hD = (TH1D *)hDataCopy[p]->Clone(Form("hDataDiag_%s", tags[p]));
        hD->SetTitle(Form("Refolding check (%s, Iter %d);%s;pairs per bin", tags[p], nIter, obsLabel[p]));
        hD->SetMinimum(0.0);
        hD->SetMaximum(p == 0 ? 54.0 : 66.0);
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

        cDiag->cd(2 * p + 2);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);

        double errMax = (p == 0) ? 34.0 : 28.0;
        TH1D *fErr = new TH1D(Form("fErr_%s", tags[p]),
            Form("Statistical error vs nIter (%s);Number of iterations;Relative error [%%]", tags[p]),
            nScanIter, 0.5, nScanIter + 0.5);
        fErr->SetMinimum(10.0);
        fErr->SetMaximum(errMax);
        fErr->Draw();

        TLegend *legE = new TLegend(0.55, 0.56, 0.94, 0.88);
        legE->SetNColumns(p == 0 ? 2 : 1);
        legE->SetBorderSize(0); legE->SetFillStyle(0); legE->SetTextSize(0.032);
        for (int b = 0; b < nBins[p]; b++) {
            hRelErrVsIter[p][b]->SetLineColor(binCols[b]);
            hRelErrVsIter[p][b]->SetMarkerColor(binCols[b]);
            hRelErrVsIter[p][b]->SetMarkerStyle(binMrk[b]);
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

    cDiag->Print("unfolding_diagnostics.pdf");
    cDiag->Print("unfolding_diagnostics.png");

    // ---------------------------------------------------------------------------------
    // 4B. 2x2 slope-vs-method comparison plots (for both pT and y):
    //       (1) rho b-slope unfolding vs 1-D bin-by-bin (rho)
    //       (2) phi b-slope unfolding vs 1-D bin-by-bin (phi)
    //       (3) rho b-slope unfolding vs 2-D bin-by-bin (rho)
    //       (4) phi b-slope unfolding vs 2-D bin-by-bin (phi)
    // ---------------------------------------------------------------------------------
    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        double xMin = (p == 0) ? 0.28 : -0.54;
        double xMax = (p == 0) ? 0.92 : 0.54;
        double dx   = (p == 0) ? 0.008 : 0.014;

        TH1D *unfHists[4] = { hDNAlt[p],       hDN[p],       hDNAlt[p],        hDN[p] };
        TH1D *bbbHists[4] = { hBBBRho_dN[p],   hBBB_dN[p],   hBBB2Rho_dN[p],   hBBB2_dN[p] };
        const char *panelTitles[4] = {
            Form("#rho slope (b=4.26): Unfolding vs 1-D BBB (%s)", tags[p]),
            Form("#phi slope (b=3.43): Unfolding vs 1-D BBB (%s)", tags[p]),
            Form("#rho slope (b=4.26): Unfolding vs 2-D BBB (%s)", tags[p]),
            Form("#phi slope (b=3.43): Unfolding vs 2-D BBB (%s)", tags[p])
        };
        const char *bbbLegLabels[4] = {
            "1-D bin-by-bin (#rho b=4.26)",
            "1-D bin-by-bin (#phi b=3.43)",
            "2-D bin-by-bin (#rho b=4.26)",
            "2-D bin-by-bin (#phi b=3.43)"
        };
        const char *unfLegLabels[4] = {
            "Unfolding Iter 3 (#rho b=4.26)",
            "Unfolding Iter 3 (#phi b=3.43)",
            "Unfolding Iter 3 (#rho b=4.26)",
            "Unfolding Iter 3 (#phi b=3.43)"
        };

        TCanvas *cCmp = new TCanvas(Form("cSlopeCmp_%s", tags[p]), Form("Incoherent slope comparisons %s", tags[p]), 1360, 960);

        for (int q = 0; q < 4; q++) {
            double x0 = (q % 2 == 0) ? 0.0 : 0.5;
            double x1 = x0 + 0.5;
            double y0 = (q < 2) ? 0.5 : 0.0;
            double y1 = y0 + 0.5;
            double ySplit = y0 + 0.32 * (y1 - y0);

            TPad *ptop = new TPad(Form("ptop_%s_%d", tags[p], q), "", x0, ySplit, x1, y1);
            ptop->SetLeftMargin(0.16); ptop->SetRightMargin(0.04); ptop->SetTopMargin(0.10); ptop->SetBottomMargin(0.02);
            cCmp->cd(); ptop->Draw();

            TPad *pbot = new TPad(Form("pbot_%s_%d", tags[p], q), "", x0, y0, x1, ySplit);
            pbot->SetLeftMargin(0.16); pbot->SetRightMargin(0.04); pbot->SetTopMargin(0.03); pbot->SetBottomMargin(0.32);
            cCmp->cd(); pbot->Draw();

            TGraphErrors *gB = new TGraphErrors(nb);
            TGraphErrors *gU = new TGraphErrors(nb);
            TGraphErrors *gR = new TGraphErrors(nb);
            for (int b = 1; b <= nb; b++) {
                double xc = unfHists[q]->GetBinCenter(b);
                double bw = unfHists[q]->GetBinWidth(b);
                double vb = bbbHists[q]->GetBinContent(b);
                double eb = bbbHists[q]->GetBinError(b);
                double vu = unfHists[q]->GetBinContent(b);
                double eu = unfHists[q]->GetBinError(b);

                gB->SetPoint(b - 1, xc - dx, vb);
                gB->SetPointError(b - 1, 0, eb);
                gU->SetPoint(b - 1, xc + dx, vu);
                gU->SetPointError(b - 1, 0, eu);
                gR->SetPoint(b - 1, xc, (vb != 0) ? vu / vb : 0.0);
                gR->SetPointError(b - 1, 0.5 * bw, 0);
            }

            ptop->cd();
            TH1D *fT = new TH1D(Form("fCmpT_%s_%d", tags[p], q), Form("%s;%s;%s", panelTitles[q], obsLabel[p], dNYAxis[p]), 10, xMin, xMax);
            fT->SetMinimum(0);
            fT->SetMaximum(dNMax[p]);
            fT->GetXaxis()->SetLabelSize(0);
            fT->GetYaxis()->SetTitleSize(0.058);
            fT->GetYaxis()->SetTitleOffset(1.30);
            fT->GetYaxis()->SetLabelSize(0.050);
            fT->Draw();

            int bCol = (q >= 2) ? (kGreen + 2) : kBlack;
            int bMrk = (q >= 2) ? 22 : 20;
            gB->SetMarkerStyle(bMrk); gB->SetMarkerSize(1.15); gB->SetMarkerColor(bCol);     gB->SetLineColor(bCol);     gB->SetLineWidth(2); gB->Draw("P SAME");
            gU->SetMarkerStyle(21);   gU->SetMarkerSize(1.10); gU->SetMarkerColor(kRed + 1); gU->SetLineColor(kRed + 1); gU->SetLineWidth(2); gU->Draw("P SAME");

            TLegend *lg = (p == 0)
                ? new TLegend(0.45, 0.70, 0.94, 0.88)
                : new TLegend(0.20, 0.70, 0.76, 0.88);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.044);
            lg->AddEntry(gB, bbbLegLabels[q], "pe");
            lg->AddEntry(gU, unfLegLabels[q], "pe");
            lg->Draw();

            pbot->cd();
            TH1D *fB = new TH1D(Form("fCmpB_%s_%d", tags[p], q), Form(";%s;Unf / BBB", obsLabel[p]), 10, xMin, xMax);
            fB->SetMinimum(0.85);
            fB->SetMaximum(1.15);
            fB->GetXaxis()->SetTitleSize(0.115);
            fB->GetXaxis()->SetLabelSize(0.105);
            fB->GetYaxis()->SetTitleSize(0.105);
            fB->GetYaxis()->SetTitleOffset(0.65);
            fB->GetYaxis()->SetLabelSize(0.095);
            fB->GetYaxis()->SetNdivisions(505);
            fB->Draw();

            TLine *uLine = new TLine(xMin, 1.0, xMax, 1.0);
            uLine->SetLineStyle(2); uLine->SetLineColor(kGray + 2); uLine->Draw();

            gR->SetMarkerStyle(21); gR->SetMarkerSize(1.05); gR->SetMarkerColor(kRed + 1); gR->SetLineColor(kRed + 1); gR->SetLineWidth(2); gR->Draw("P SAME");
        }

        cCmp->Print(Form("unfolding_slope_compare_%s.pdf", tags[p]));
        cCmp->Print(Form("unfolding_slope_compare_%s.png", tags[p]));
    }

    // ---------------------------------------------------------------------------------
    // 5. Save everything to unfolding.root
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile("unfolding.root", "RECREATE");
    TParameter<int>("applyFeedIn", applyFeedIn).Write();
    for (int p = 0; p < 2; p++) {
        hCorr[p]->Write();
        hDN[p]->Write();
        hDNAlt[p]->Write();
        hCov[p]->Write();
        hCorrMat[p]->Write();
        hFolded[p]->Write();
        hRatioBBB[p]->Write();
        hRatioBBB2[p]->Write();
        hDataCopy[p]->Write();
        hBBBCorrCopy[p]->Write();
        hBBBDNCopy[p]->Write();
        hBBB2CorrCopy[p]->Write();
        hBBB2DNCopy[p]->Write();
        hBBBRho_dN[p]->Write(Form("bbb_rho_dN_d%s", tags[p]));
        hBBB2Rho_dN[p]->Write(Form("bbb2d_rho_dN_d%s", tags[p]));
        for (int b = 0; b < nBins[p]; b++) {
            hRelErrVsIter[p][b]->Write();
        }
    }
    out->Close();
    printf("\nWrote unfolding.root, unfolding_pt.{pdf,png}, unfolding_y.{pdf,png}, unfolding_diagnostics.{pdf,png}\n");
}
