// Run from mc_analysis/step2_incoherent/unfolding/:
//     root -l -b -q unfolding_closure.C
// Pass false to disable the bin-wise feed-in correction on real data.
//
// Exact mirror of step1_coherent/unfolding/unfolding_closure.C for incoherent pair pT and y.
//   3A. Same-slope MC closure   : unfold B (b=3.43) using A (b=3.43) -> compare to true B
//   3B. Reweighted MC stress    : unfold B (b=4.23) using A (b=3.43) -> bias vs nIter
//   3C. Real-data prior check   : unfold real data with b=4.23 vs b=3.43 -> % diff vs nIter
//
// Writes unfolding_closure.root, unfolding_closure.pdf, and unfolding_closure.png beside this macro.

#include "TFile.h"
#include "TParameter.h"
#include "TDirectory.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void runUnfold(const TH1D *hMeasured, const TH2D *hResp, const TH1D *hPrior,
               int nIter, double T[])
{
    const int nReco  = hResp->GetNbinsX();
    const int nTruth = hResp->GetNbinsY();

    double M[12]    = {};
    double eps[12]  = {};
    double mHat[12] = {};
    double Tnew[12] = {};

    for (int i = 1; i <= nReco; i++) {
        M[i] = hMeasured->GetBinContent(i);
    }
    for (int j = 1; j <= nTruth; j++) {
        T[j] = hPrior->GetBinContent(j);
        eps[j] = 0.0;
        for (int i = 1; i <= nReco; i++) {
            eps[j] += hResp->GetBinContent(i, j);
        }
    }

    for (int iter = 1; iter <= nIter; iter++) {
        for (int i = 1; i <= nReco; i++) {
            mHat[i] = 0.0;
            for (int j = 1; j <= nTruth; j++) {
                mHat[i] += hResp->GetBinContent(i, j) * T[j];
            }
        }
        for (int j = 1; j <= nTruth; j++) {
            double sum = 0.0;
            for (int i = 1; i <= nReco; i++) {
                if (mHat[i] > 0.0) {
                    sum += hResp->GetBinContent(i, j) * M[i] / mHat[i];
                }
            }
            Tnew[j] = (eps[j] > 0.0) ? (T[j] / eps[j]) * sum : 0.0;
        }
        for (int j = 1; j <= nTruth; j++) {
            T[j] = Tnew[j];
        }
    }
}

void unfolding_closure(bool applyFeedIn = true)
{
    TFile *fSamples = TFile::Open("../folding/folding_samples.root");
    TFile *fFull    = TFile::Open("../folding/folding.root");
    if (!fSamples || fSamples->IsZombie() || !fFull || fFull->IsZombie()) {
        printf("Could not open folding_samples.root or folding.root\n");
        return;
    }

    TDirectory *dSamp[2]    = { (TDirectory *)fSamples, (TDirectory *)fSamples->Get("rapidity") };
    TDirectory *dFullNom[2] = { (TDirectory *)fFull,    (TDirectory *)fFull->Get("rapidity") };
    TDirectory *dFullAlt[2] = { (TDirectory *)fFull->Get("rho_response"), (TDirectory *)fFull->Get("rho_response/rapidity") };

    const int nBins[2]          = { 7, 5 };
    const int fidStart[2]       = { 2, 2 }; // both pT and y have lower outer bin j = 1
    const char *tags[2]         = { "pt", "y" };
    const char *obsAxis[2]      = { "pair p_{T} [GeV/c]", "pair y" };
    const char *dataKey[2]      = { "hDataPt", "hDataY" };
    const char *priorKey[2]     = { "hPtGen",  "hYGen" };
    const double ptEdges[8]     = { 0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900 };
    const double yEdges[6]      = { -0.50, -0.30, -0.10, 0.10, 0.30, 0.50 };
    const double *edges[2]      = { ptEdges, yEdges };

    const int nScan = 4;
    const int scanIters[nScan] = { 1, 2, 3, 5 };
    const int colors[nScan]    = { kGray + 2, kBlue + 1, kRed + 1, kGreen + 2 };
    const int markers[nScan]   = { 24, 22, 20, 21 };

    gROOT->cd();
    TH1D *hSameBias[2][nScan];
    TH1D *hRewBias[2][nScan];
    TH1D *hDataPriorDiff[2][nScan];

    for (int p = 0; p < 2; p++) {
        const int nb = nBins[p];

        TH2D *hRespA    = (TH2D *)dSamp[p]->Get("hResponseA");
        TH1D *hGenA     = (TH1D *)dSamp[p]->Get("hGenA");
        TH1D *hRecB_nom = (TH1D *)dSamp[p]->Get("hRecB_phi_best");
        TH1D *hGenB_nom = (TH1D *)dSamp[p]->Get("hGenB_phi_best");
        TH1D *hRecB_alt = (TH1D *)dSamp[p]->Get("hRecB_rho_best");
        TH1D *hGenB_alt = (TH1D *)dSamp[p]->Get("hGenB_rho_best");

        TH1D *hData     = (TH1D *)fFull->Get(dataKey[p]);
        TH2D *hRespNom  = (TH2D *)dFullNom[p]->Get("hResponseNorm");
        TH1D *hPriorNom = (TH1D *)dFullNom[p]->Get(priorKey[p]);
        TH2D *hRespAlt  = (TH2D *)dFullAlt[p]->Get("hResponseNorm");
        TH1D *hPriorAlt = (TH1D *)dFullAlt[p]->Get(priorKey[p]);

        for (int k = 0; k < nScan; k++) {
            int it = scanIters[k];
            hSameBias[p][k] = new TH1D(Form("hSameBias_%s_iter%d", tags[p], it),
                Form("3A. Same-slope closure (%s, #phi A #rightarrow #phi B);%s;(Unfolded / True - 1) [%%]", tags[p], obsAxis[p]),
                nb, edges[p]);
            hRewBias[p][k] = new TH1D(Form("hRewBias_%s_iter%d", tags[p], it),
                Form("3B. Reweighted stress (%s, #phi A #rightarrow #rho B);%s;(Unfolded / True - 1) [%%]", tags[p], obsAxis[p]),
                nb, edges[p]);
            hDataPriorDiff[p][k] = new TH1D(Form("hDataPriorDiff_%s_iter%d", tags[p], it),
                Form("3C. Real data prior check (%s, #rho vs #phi);%s;(T_{#rho} / T_{#phi} - 1) [%%]", tags[p], obsAxis[p]),
                nb, edges[p]);
        }

        // 3A. Same-slope MC closure
        printf("\n=== 3A. Same-slope MC closure (%s): b=3.43 A -> B ((Unfolded / True - 1) %%) ===\n", tags[p]);
        printf("Iter |");
        for (int b = 1; b <= nb; b++) printf("   Bin %d ", b);
        printf("\n");
        for (int it = 1; it <= 5; it++) {
            double T[12] = {};
            runUnfold(hRecB_nom, hRespA, hGenA, it, T);
            printf("%4d |", it);
            for (int b = 1; b <= nb; b++) {
                int j = fidStart[p] + b - 1;
                double pct = 100.0 * (T[j] / hGenB_nom->GetBinContent(j) - 1.0);
                printf("  %+6.2f%%", pct);
                for (int k = 0; k < nScan; k++) {
                    if (scanIters[k] == it) hSameBias[p][k]->SetBinContent(b, pct);
                }
            }
            printf("\n");
        }

        // 3B. Reweighted-slope MC stress test
        printf("\n=== 3B. Reweighted MC stress test (%s): b=3.43 A -> b=4.23 B ((Unfolded / True - 1) %%) ===\n", tags[p]);
        printf("Iter |");
        for (int b = 1; b <= nb; b++) printf("   Bin %d ", b);
        printf("\n");
        for (int it = 1; it <= 5; it++) {
            double T[12] = {};
            runUnfold(hRecB_alt, hRespA, hGenA, it, T);
            printf("%4d |", it);
            for (int b = 1; b <= nb; b++) {
                int j = fidStart[p] + b - 1;
                double pct = 100.0 * (T[j] / hGenB_alt->GetBinContent(j) - 1.0);
                printf("  %+6.2f%%", pct);
                for (int k = 0; k < nScan; k++) {
                    if (scanIters[k] == it) hRewBias[p][k]->SetBinContent(b, pct);
                }
            }
            printf("\n");
        }

        // Each response models truth-accepted pairs. Match the real data to that population.
        TH1D nominalInput(*hData), alternativeInput(*hData);
        nominalInput.SetDirectory(nullptr);
        alternativeInput.SetDirectory(nullptr);
        if (applyFeedIn) {
            TDirectory *nominalDir = dFullNom[p];
            TDirectory *alternativeDir = dFullAlt[p];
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
                nominalInput.SetBinContent(b, keep * hData->GetBinContent(b));
                nominalInput.SetBinError(b, keep * hData->GetBinError(b));
                alternativeInput.SetBinContent(b, keepAlt * hData->GetBinContent(b));
                alternativeInput.SetBinError(b, keepAlt * hData->GetBinError(b));
            }
        }

        // 3C. Real-data prior cross-check
        printf("\n=== 3C. Real-data prior cross-check (%s): b=4.23 vs b=3.43 ((T_alt / T_nom - 1) %%) ===\n", tags[p]);
        printf("Iter |");
        for (int b = 1; b <= nb; b++) printf("   Bin %d ", b);
        printf("\n");
        for (int it = 1; it <= 5; it++) {
            double Tnom[12] = {}, Talt[12] = {};
            runUnfold(&nominalInput, hRespNom, hPriorNom, it, Tnom);
            runUnfold(&alternativeInput, hRespAlt, hPriorAlt, it, Talt);
            printf("%4d |", it);
            for (int b = 1; b <= nb; b++) {
                int j = fidStart[p] + b - 1;
                double pct = 100.0 * (Talt[j] / Tnom[j] - 1.0);
                printf("  %+6.2f%%", pct);
                for (int k = 0; k < nScan; k++) {
                    if (scanIters[k] == it) hDataPriorDiff[p][k]->SetBinContent(b, pct);
                }
            }
            printf("\n");
        }
    }

    // Plot 2x3 canvas: top row = pT, bottom row = rapidity y
    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("cClosure", "Incoherent unfolding closure and prior check (pT and y)", 1500, 920);
    c->Divide(3, 2);

    for (int p = 0; p < 2; p++) {
        TH1D **rowPanels[3] = { hSameBias[p], hRewBias[p], hDataPriorDiff[p] };
        double xMin = edges[p][0];
        double xMax = edges[p][nBins[p]];

        for (int col = 0; col < 3; col++) {
            c->cd(3 * p + col + 1);
            gPad->SetLeftMargin(0.14);
            gPad->SetRightMargin(0.04);

            for (int k = 0; k < nScan; k++) {
                TH1D *h = rowPanels[col][k];
                h->SetMinimum(-10.0);
                h->SetMaximum(10.0);
                h->SetLineColor(colors[k]);
                h->SetMarkerColor(colors[k]);
                h->SetMarkerStyle(markers[k]);
                h->SetMarkerSize(1.2);
                h->SetLineWidth(2);
                h->Draw(k == 0 ? "LP" : "LP SAME");
            }

            TLine *zero = new TLine(xMin, 0.0, xMax, 0.0);
            zero->SetLineStyle(2);
            zero->SetLineColor(kBlack);
            zero->Draw();

            TLegend *leg = (p == 1 && col == 2)
                ? new TLegend(0.18, 0.16, 0.45, 0.38)
                : new TLegend(0.18, 0.68, 0.45, 0.88);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextSize(0.04);
            for (int k = 0; k < nScan; k++) {
                leg->AddEntry(rowPanels[col][k], Form("Iter %d", scanIters[k]), "lp");
            }
            leg->Draw();
        }
    }

    c->Print("unfolding_closure.pdf");
    c->Print("unfolding_closure.png");

    TFile *out = new TFile("unfolding_closure.root", "RECREATE");
    TParameter<int>("applyFeedIn", applyFeedIn).Write();
    for (int p = 0; p < 2; p++) {
        for (int k = 0; k < nScan; k++) {
            hSameBias[p][k]->Write();
            hRewBias[p][k]->Write();
            hDataPriorDiff[p][k]->Write();
        }
    }
    out->Close();
}
