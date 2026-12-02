// Run from mc_analysis/step1_coherent/unfolding/:
//     root -l -b -q unfolding.C
// Pass false to disable the bin-wise feed-in correction on real data.
//
// 1-D Iterative D'Agostini unfolding with exact 3-term Jacobian covariance propagation
// for coherent phi -> K+K- yields in pair pT and pair rapidity y.
//
// Inputs:
//     ../folding/folding.root   (hDataPt, hDataY, full-statistics hResponseNorm, hPtGen, hYGen)
//     ../bin_by_bin.root        (1-D bin-by-bin, copied in for comparison)
//     ../bin_by_bin_2d.root     (2-D bin-by-bin projected to 1-D, copied in for comparison)
//
// Outputs (written beside this macro):
//     unfolding.root            (corrected_pt/y, dN_dpt/dy, cov/corr TH2Ds, folded checks, bin-by-bin copies)
//     unfolding_pt.pdf/png      (dN/dpT vs bin-by-bin + ratio + Iter 3 correlation matrix)
//     unfolding_y.pdf/png       (dN/dy  vs bin-by-bin + ratio + Iter 3 correlation matrix)
//     unfolding_diagnostics.pdf/png  (refolding check + statistical error vs nIter for pT and y)
//
// Bin edges (same as ../folding/folding.C):
//     pT reco  (4 bins): {0.000, 0.030, 0.050, 0.065, 0.100}         GeV/c
//     pT truth (5 bins): {0.000, 0.030, 0.050, 0.065, 0.100, 0.150}  GeV/c  (fiducial j = 1..4; outer j = 5)
//     y  reco  (3 bins): {-0.50, -0.25, 0.25, 0.50}
//     y  truth (5 bins): {-0.55, -0.50, -0.25, 0.25, 0.50, 0.55}            (fiducial j = 2..4; outer j = 1, 5)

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
#include <TSystem.h>

// Run nIter iterations of D'Agostini unfolding and exact 3-term Jacobian propagation.
// Fills fiducial truth yields Tfid[1..nReco], folded prediction mHatFinal[1..nReco],
// and fiducial covariance cov[1..nReco][1..nReco] (using 1-based ROOT bin indexing).
void unfoldWithJacobian(const TH1D *hData, const TH2D *hResp, const TH1D *hPrior,
                        int fidStart, int nIter,
                        double Tfid[], double mHatFinal[], double cov[][10],
                        bool printIter = false)
{
    const int nReco  = hResp->GetNbinsX();
    const int nTruth = hResp->GetNbinsY();

    double M[10]    = {};
    double Merr[10] = {};
    double eps[10]  = {};
    double T[10]    = {};
    double Tnew[10] = {};
    double mHat[10] = {};

    double U[10][10]    = {};
    double J[10][10]    = {};
    double Jnew[10][10] = {};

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
            Tnew[j] = (T[j] / eps[j]) * sum;
        }

        // (c) Compute U[j][i] and update Jacobian Jnew[j][m] = term1 + term2 - term3
        for (int j = 1; j <= nTruth; j++) {
            for (int i = 1; i <= nReco; i++) {
                U[j][i] = (mHat[i] > 0.0) ? hResp->GetBinContent(i, j) * T[j] / (eps[j] * mHat[i]) : 0.0;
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
                printf("  %7.1f", val);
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
    // 1. Open folding.root (nominal rho + phi cross-check) and bin_by_bin.root
    // ---------------------------------------------------------------------------------
    TFile *fFold = TFile::Open("../folding/folding.root");
    TFile *fBBB  = TFile::Open("../bin_by_bin.root");
    TFile *fBBB2 = TFile::Open("../bin_by_bin_2d.root");
    if (!fFold || fFold->IsZombie() || !fBBB || fBBB->IsZombie() || !fBBB2 || fBBB2->IsZombie()) {
        printf("Could not open ../folding/folding.root, ../bin_by_bin.root, or ../bin_by_bin_2d.root\n");
        return;
    }

    TDirectory *dPhi    = (TDirectory *)fFold->Get("phi_response");
    TDirectory *dY      = (TDirectory *)fFold->Get("rapidity");
    TDirectory *dPhiY   = (TDirectory *)fFold->Get("phi_response/rapidity");

    TH1D *hData[2]      = { (TH1D *)fFold->Get("hDataPt"),          (TH1D *)fFold->Get("hDataY") };
    TH2D *hResp[2]      = { (TH2D *)fFold->Get("hResponseNorm"),    (TH2D *)dY->Get("hResponseNorm") };
    TH1D *hPrior[2]     = { (TH1D *)fFold->Get("hPtGen"),           (TH1D *)dY->Get("hYGen") };
    TH2D *hRespPhi[2]   = { (TH2D *)dPhi->Get("hResponseNorm"),     (TH2D *)dPhiY->Get("hResponseNorm") };
    TH1D *hPriorPhi[2]  = { (TH1D *)dPhi->Get("hPtGen"),            (TH1D *)dPhiY->Get("hYGen") };
    TH1D *hBBB_corr[2]  = { (TH1D *)fBBB->Get("corrected_pt"),      (TH1D *)fBBB->Get("corrected_y") };
    TH1D *hBBB_dN[2]    = { (TH1D *)fBBB->Get("dN_dpt"),            (TH1D *)fBBB->Get("dN_dy") };
    TH1D *hBBB2_corr[2] = { (TH1D *)fBBB2->Get("corrected_pt"),     (TH1D *)fBBB2->Get("corrected_y") };
    TH1D *hBBB2_dN[2]   = { (TH1D *)fBBB2->Get("dN_dpt"),           (TH1D *)fBBB2->Get("dN_dy") };

    // Configuration per projection: 0 = pair pT, 1 = pair rapidity y
    const int nBins[2]          = { 4, 3 };
    const int fidStart[2]       = { 1, 2 }; // pT truth fiducial = 1..4; y truth fiducial = 2..4
    const char *tags[2]         = { "pt", "y" };
    const char *obsLabel[2]     = { "pair p_{T} [GeV/c]", "pair y" };
    const char *dNTitle[2]      = { "Coherent #phi: dN/dp_{T} (|y| < 0.5)", "Coherent #phi: dN/dy (p_{T} #leq 0.1 GeV/c)" };
    const char *dNYAxis[2]      = { "dN / dp_{T} [10^{3} (GeV/c)^{-1}]", "dN / dy [10^{3}]" };
    const double dNMax[2]       = { 175.0, 12.5 };
    const double xShift[2]      = { 0.0018, 0.020 };
    const char *binLabelsPt[4]  = { "0-0.03", "0.03-0.05", "0.05-0.065", "0.065-0.10" };
    const char *binLabelsY[3]   = { "-0.50 to -0.25", "-0.25 to 0.25", "0.25 to 0.50" };

    // Output histograms
    gROOT->cd();
    TH1D *hCorr[2], *hDN[2], *hDNPhi[2], *hFolded[2], *hRatioBBB[2], *hRatioBBB2[2];
    TH2D *hCov[2], *hCorrMat[2];
    TH1D *hDataCopy[2], *hBBBCorrCopy[2], *hBBBDNCopy[2], *hBBB2CorrCopy[2], *hBBB2DNCopy[2];
    double foldChi2[2] = {0.0, 0.0};

    // Relative error vs iteration (1..10) for diagnostics
    const int nScanIter = 10;
    TH1D *hRelErrVsIter[2][4];

    // ---------------------------------------------------------------------------------
    // 2. Run unfolding for pT (proj = 0) and rapidity y (proj = 1)
    // ---------------------------------------------------------------------------------
    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        printf("\n======================================================================\n");
        printf("Coherent %s unfolding (Iter %d, nominal rho response)\n", tags[p], nIter);
        printf("======================================================================\n");

        // Each response models truth-accepted pairs. Match the real data to that population.
        TH1D nominalInput(*hData[p]), alternativeInput(*hData[p]);
        nominalInput.SetDirectory(nullptr);
        alternativeInput.SetDirectory(nullptr);
        if (applyFeedIn) {
            TDirectory *nominalDir = (p == 0) ? static_cast<TDirectory *>(fFold) : dY;
            TDirectory *alternativeDir = (p == 0) ? dPhi : dPhiY;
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

        double Tfid[10] = {}, mHat[10] = {}, cov[10][10] = {};
        unfoldWithJacobian(&nominalInput, hResp[p], hPrior[p], fidStart[p], nIter, Tfid, mHat, cov, true);

        // Cross-check with phi response/prior
        double Tphi[10] = {}, mHatPhi[10] = {}, covPhi[10][10] = {};
        unfoldWithJacobian(&alternativeInput, hRespPhi[p], hPriorPhi[p], fidStart[p], nIter, Tphi, mHatPhi, covPhi, false);

        // Book 1-D histograms with exact data bin edges
        hDataCopy[p]     = (TH1D *)nominalInput.Clone(Form("data_%s", tags[p]));
        hBBBCorrCopy[p]  = (TH1D *)hBBB_corr[p]->Clone(Form("bbb_corrected_%s", tags[p]));
        hBBBDNCopy[p]    = (TH1D *)hBBB_dN[p]->Clone(Form("bbb_dN_d%s", tags[p]));
        hBBB2CorrCopy[p] = (TH1D *)hBBB2_corr[p]->Clone(Form("bbb2d_corrected_%s", tags[p]));
        hBBB2DNCopy[p]   = (TH1D *)hBBB2_dN[p]->Clone(Form("bbb2d_dN_d%s", tags[p]));

        hCorr[p] = (TH1D *)hData[p]->Clone(Form("corrected_%s", tags[p]));
        hCorr[p]->SetTitle(Form("Unfolded yield (Iter %d);%s;#phi per bin", nIter, obsLabel[p]));
        hCorr[p]->Reset();

        hDN[p] = (TH1D *)hData[p]->Clone(Form("dN_d%s", tags[p]));
        hDN[p]->SetTitle(Form("%s;%s;%s", dNTitle[p], obsLabel[p], p == 0 ? "dN/dp_{T} [(GeV/c)^{-1}]" : "dN/dy"));
        hDN[p]->Reset();

        hDNPhi[p] = (TH1D *)hData[p]->Clone(Form("phi_prior_dN_d%s", tags[p]));
        hDNPhi[p]->Reset();

        hFolded[p] = (TH1D *)hData[p]->Clone(Form("folded_%s", tags[p]));
        hFolded[p]->SetTitle(Form("Refolding check (%s, Iter %d);%s;pairs per bin", tags[p], nIter, obsLabel[p]));
        hFolded[p]->Reset();

        hRatioBBB[p] = (TH1D *)hData[p]->Clone(Form("ratio_to_bbb_%s", tags[p]));
        hRatioBBB[p]->SetTitle(Form("Unfolded Iter %d / 1-D Bin-by-bin;%s;Ratio to 1-D BBB", nIter, obsLabel[p]));
        hRatioBBB[p]->Reset();

        hRatioBBB2[p] = (TH1D *)hData[p]->Clone(Form("ratio_bbb2d_to_bbb1d_%s", tags[p]));
        hRatioBBB2[p]->SetTitle(Form("2-D Bin-by-bin / 1-D Bin-by-bin;%s;Ratio to 1-D BBB", obsLabel[p]));
        hRatioBBB2[p]->Reset();

        // Book 2-D covariance and correlation histograms
        hCov[p] = new TH2D(Form("cov_%s", tags[p]),
            Form("Covariance matrix (%s, Iter %d);Truth %s bin;Truth %s bin", tags[p], nIter, tags[p], tags[p]),
            nb, 0.5, nb + 0.5, nb, 0.5, nb + 0.5);
        hCorrMat[p] = new TH2D(Form("corr_%s", tags[p]),
            Form("Correlation matrix (%s, Iter %d);Truth %s bin;Truth %s bin", tags[p], nIter, tags[p], tags[p]),
            nb, 0.5, nb + 0.5, nb, 0.5, nb + 0.5);

        // Fill histograms and print full table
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
            hDNPhi[p]->SetBinContent(b, Tphi[b] / width);
            hDNPhi[p]->SetBinError(b, 0.0);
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

            printf("%2d  [%6.3f, %6.3f]  %7.1f +- %5.1f (%4.1f%%)  %7.1f +- %5.1f    %.3f     %8.0f +- %6.0f\n",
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

        // Scan relative statistical error vs iteration 1..10 for diagnostics
        for (int b = 1; b <= nb; b++) {
            const char *lbl = (p == 0) ? binLabelsPt[b - 1] : binLabelsY[b - 1];
            hRelErrVsIter[p][b - 1] = new TH1D(Form("relErr_%s_bin%d", tags[p], b),
                Form("Relative statistical error vs nIter (%s);Number of iterations;Relative error [%%]", tags[p]),
                nScanIter, 0.5, nScanIter + 0.5);
            hRelErrVsIter[p][b - 1]->SetTitle(lbl);
        }
        for (int it = 1; it <= nScanIter; it++) {
            double Tscan[10] = {}, mScan[10] = {}, covScan[10][10] = {};
            unfoldWithJacobian(&nominalInput, hResp[p], hPrior[p], fidStart[p], it, Tscan, mScan, covScan, false);
            for (int b = 1; b <= nb; b++) {
                double relPct = 100.0 * std::sqrt(covScan[b][b]) / Tscan[b];
                hRelErrVsIter[p][b - 1]->SetBinContent(it, relPct);
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // 3. Plot unfolding_pt.pdf/png and unfolding_y.pdf/png
    //    Left: dN/dx (Unfolding Iter 3 vs Bin-by-bin + phi prior) + ratio; Right: Corr TH2
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");
    gStyle->SetPalette(kCool);

    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];
        double xMin = (p == 0) ? 0.0 : -0.55;
        double xMax = (p == 0) ? 0.105 : 0.55;

        TGraphErrors *gBBB  = new TGraphErrors(nb);
        TGraphErrors *gBBB2 = new TGraphErrors(nb);
        TGraphErrors *gUnf  = new TGraphErrors(nb);
        TGraphErrors *gPhi  = new TGraphErrors(nb);
        TGraphErrors *gRat  = new TGraphErrors(nb);
        TGraphErrors *gRat2 = new TGraphErrors(nb);

        for (int b = 1; b <= nb; b++) {
            double x = hDN[p]->GetBinCenter(b);
            double w = hDN[p]->GetBinWidth(b);
            double dx = xShift[p];

            gBBB->SetPoint(b - 1, x - 1.5 * dx, hBBB_dN[p]->GetBinContent(b) / 1000.0);
            gBBB->SetPointError(b - 1, 0, hBBB_dN[p]->GetBinError(b) / 1000.0);

            gBBB2->SetPoint(b - 1, x - 0.3 * dx, hBBB2_dN[p]->GetBinContent(b) / 1000.0);
            gBBB2->SetPointError(b - 1, 0, hBBB2_dN[p]->GetBinError(b) / 1000.0);

            gUnf->SetPoint(b - 1, x + 0.9 * dx, hDN[p]->GetBinContent(b) / 1000.0);
            gUnf->SetPointError(b - 1, 0, hDN[p]->GetBinError(b) / 1000.0);

            gPhi->SetPoint(b - 1, x + 1.9 * dx, hDNPhi[p]->GetBinContent(b) / 1000.0);
            gPhi->SetPointError(b - 1, 0, 0);

            gRat->SetPoint(b - 1, x, hRatioBBB[p]->GetBinContent(b));
            gRat->SetPointError(b - 1, 0.5 * w, 0);

            gRat2->SetPoint(b - 1, x, hRatioBBB2[p]->GetBinContent(b));
            gRat2->SetPointError(b - 1, 0, 0);
        }

        TCanvas *c = new TCanvas(Form("c_%s", tags[p]), Form("Unfolding %s", tags[p]), 1300, 620);
        TPad *pLT = new TPad(Form("pLT_%s", tags[p]), "", 0.0, 0.32, 0.52, 1.0);
        pLT->SetLeftMargin(0.15); pLT->SetRightMargin(0.04); pLT->SetTopMargin(0.10); pLT->SetBottomMargin(0.02); pLT->Draw();
        TPad *pLB = new TPad(Form("pLB_%s", tags[p]), "", 0.0, 0.0, 0.52, 0.32);
        pLB->SetLeftMargin(0.15); pLB->SetRightMargin(0.04); pLB->SetTopMargin(0.03); pLB->SetBottomMargin(0.30); pLB->Draw();
        TPad *pR  = new TPad(Form("pR_%s", tags[p]),  "", 0.52, 0.0, 1.0, 1.0);
        pR->SetLeftMargin(0.24); pR->SetRightMargin(0.15); pR->SetTopMargin(0.10); pR->SetBottomMargin(0.14); pR->Draw();

        // Top-left: dN/dx
        pLT->cd();
        TH1D *fTop = new TH1D(Form("fTop_%s", tags[p]), Form("%s;%s;%s", dNTitle[p], obsLabel[p], dNYAxis[p]), 10, xMin, xMax);
        fTop->SetMinimum(0);
        fTop->SetMaximum(dNMax[p]);
        fTop->GetXaxis()->SetLabelSize(0);
        fTop->GetYaxis()->SetTitleSize(0.055);
        fTop->GetYaxis()->SetTitleOffset(1.25);
        fTop->GetYaxis()->SetLabelSize(0.048);
        fTop->Draw();

        // Vertical bin boundaries
        for (int b = 1; b < nb; b++) {
            double edge = hData[p]->GetBinLowEdge(b + 1);
            TLine *l = new TLine(edge, 0, edge, dNMax[p]);
            l->SetLineStyle(3);
            l->SetLineColor(kGray + 1);
            l->Draw();
        }

        gBBB->SetMarkerStyle(20);  gBBB->SetMarkerSize(1.15);  gBBB->SetMarkerColor(kBlack);     gBBB->SetLineColor(kBlack);     gBBB->SetLineWidth(2);  gBBB->Draw("P SAME");
        gBBB2->SetMarkerStyle(22); gBBB2->SetMarkerSize(1.20); gBBB2->SetMarkerColor(kGreen + 2); gBBB2->SetLineColor(kGreen + 2); gBBB2->SetLineWidth(2); gBBB2->Draw("P SAME");
        gUnf->SetMarkerStyle(21);  gUnf->SetMarkerSize(1.10);  gUnf->SetMarkerColor(kRed + 1);   gUnf->SetLineColor(kRed + 1);   gUnf->SetLineWidth(2);  gUnf->Draw("P SAME");
        gPhi->SetMarkerStyle(26);  gPhi->SetMarkerSize(1.05);  gPhi->SetMarkerColor(kBlue + 1);  gPhi->Draw("P SAME");

        TLegend *leg = new TLegend(0.18, 0.63, 0.72, 0.88);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.037);
        leg->AddEntry(gBBB, "1-D bin-by-bin (rc/mc, #rho MC)", "pe");
        leg->AddEntry(gBBB2, "2-D bin-by-bin (rc/mc, projected)", "pe");
        leg->AddEntry(gUnf, Form("1-D unfolding Iter %d (#rho prior, Jacobian err)", nIter), "pe");
        leg->AddEntry(gPhi, Form("1-D unfolding Iter %d (#phi prior, center)", nIter), "p");
        leg->Draw();

        // Bottom-left: ratio to 1-D bin-by-bin
        pLB->cd();
        TH1D *fBot = new TH1D(Form("fBot_%s", tags[p]), Form(";%s;Ratio to 1-D BBB", obsLabel[p]), 10, xMin, xMax);
        fBot->SetMinimum(0.85);
        fBot->SetMaximum(1.15);
        fBot->GetXaxis()->SetTitleSize(0.11);
        fBot->GetXaxis()->SetLabelSize(0.10);
        fBot->GetYaxis()->SetTitleSize(0.10);
        fBot->GetYaxis()->SetTitleOffset(0.65);
        fBot->GetYaxis()->SetLabelSize(0.09);
        fBot->GetYaxis()->SetNdivisions(505);
        fBot->Draw();

        TLine *unity = new TLine(xMin, 1.0, xMax, 1.0);
        unity->SetLineStyle(2);
        unity->SetLineColor(kGray + 2);
        unity->Draw();

        gRat->SetMarkerStyle(21);  gRat->SetMarkerSize(1.05);  gRat->SetMarkerColor(kRed + 1);   gRat->SetLineColor(kRed + 1);   gRat->SetLineWidth(2); gRat->Draw("P SAME");
        gRat2->SetMarkerStyle(22); gRat2->SetMarkerSize(1.15); gRat2->SetMarkerColor(kGreen + 2); gRat2->Draw("P SAME");

        // Right: correlation matrix TH2D
        pR->cd();
        hCorrMat[p]->SetMinimum(-0.5);
        hCorrMat[p]->SetMaximum(1.0);
        hCorrMat[p]->GetXaxis()->SetLabelSize(0.036);
        hCorrMat[p]->GetYaxis()->SetLabelSize(0.036);
        hCorrMat[p]->GetXaxis()->SetTitleOffset(1.3);
        hCorrMat[p]->GetYaxis()->SetTitleOffset(2.7);
        hCorrMat[p]->SetMarkerSize(2.0);
        hCorrMat[p]->Draw("COLZ TEXT");

        c->Print(Form("unfolding_%s.pdf", tags[p]));
        c->Print(Form("unfolding_%s.png", tags[p]));
    }

    // ---------------------------------------------------------------------------------
    // 4. Plot diagnostics: refolding check (left) + relative error vs nIter (right)
    // ---------------------------------------------------------------------------------
    TCanvas *cDiag = new TCanvas("cDiag", "Unfolding diagnostics", 1200, 860);
    cDiag->Divide(2, 2);
    const int binCols[4] = { kBlack, kBlue + 1, kRed + 1, kGreen + 2 };
    const int binMrk[4]  = { 20, 21, 22, 23 };

    for (int p = 0; p < 2; p++) {
        // Left: measured data vs forward-folded Iter 3 prediction
        cDiag->cd(2 * p + 1);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);

        TH1D *hD = (TH1D *)hDataCopy[p]->Clone(Form("hDataDiag_%s", tags[p]));
        hD->SetTitle(Form("Refolding check (%s, Iter %d);%s;pairs per bin", tags[p], nIter, obsLabel[p]));
        hD->SetMinimum(0.0);
        hD->SetMaximum(p == 0 ? 19.0 : 26.0);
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
        lat.DrawLatex(0.65, 0.82, Form("#chi^{2} = %.3f (%d bins)", foldChi2[p], nBins[p]));

        // Right: relative statistical error vs nIter
        cDiag->cd(2 * p + 2);
        gPad->SetLeftMargin(0.14);
        gPad->SetRightMargin(0.04);

        TH1D *fErr = new TH1D(Form("fErr_%s", tags[p]),
            Form("Statistical error vs nIter (%s);Number of iterations;Relative error [%%]", tags[p]),
            nScanIter, 0.5, nScanIter + 0.5);
        double errMax = (p == 0) ? 72.0 : 54.0;
        fErr->SetMinimum(10.0);
        fErr->SetMaximum(errMax);
        fErr->Draw();

        TLegend *legE = (p == 0)
            ? new TLegend(0.18, 0.65, 0.50, 0.88)
            : new TLegend(0.54, 0.67, 0.92, 0.88);
        legE->SetBorderSize(0); legE->SetFillStyle(0); legE->SetTextSize(0.038);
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
    // 5. Save everything to unfolding.root
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile("unfolding.root", "RECREATE");
    TParameter<int>("applyFeedIn", applyFeedIn).Write();
    for (int p = 0; p < 2; p++) {
        hCorr[p]->Write();
        hDN[p]->Write();
        hDNPhi[p]->Write();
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
        for (int b = 0; b < nBins[p]; b++) {
            hRelErrVsIter[p][b]->Write();
        }
    }
    out->Close();
    printf("\nWrote unfolding.root, unfolding_pt.{pdf,png}, unfolding_y.{pdf,png}, unfolding_diagnostics.{pdf,png}\n");
}
