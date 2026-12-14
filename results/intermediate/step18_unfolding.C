// root -l -b -q 'step18_unfolding.C("nominal")'
// Step 18. D'Agostini unfolding in pair pT with matched response and hPtGen.
// Each response includes both outer truth bins. Only bins 2 and 3 are reported.
// Statistical errors propagate the data at fixed response, prior and slope.
// The sideband errors in step 5 already include the diagonal R contribution.
// Step 6 bin fits have no R subtraction. BBB errors also include MC statistics.
// As in step 17, the top level is Combined. alt_response/ is flat and
// best_b_response/ uses the scan minimum. No cross section factors yet.
#include "CombinedPt.h"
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

// Run nIter iterations of D'Agostini unfolding and exact 3-term Jacobian propagation.
// Fills fiducial truth yields Tfid[1..nReco], folded prediction mHatFinal[1..nReco],
// and fiducial covariance cov[1..nReco][1..nReco] (using 1-based ROOT bin indexing).
void unfoldWithJacobian(const TH1D *hData, const TH2D *hResp, const TH1D *hPrior, int fidStart, int nIter, double Tfid[],
                        double mHatFinal[], double cov[][12], double cov12 = 0.0, bool printIter = false)
{
    const int nReco = hResp->GetNbinsX();
    const int nTruth = hResp->GetNbinsY();

    double M[12] = {};
    double Merr[12] = {};
    double eps[12] = {};
    double T[12] = {};
    double Tnew[12] = {};
    double mHat[12] = {};

    double U[12][12] = {};
    double J[12][12] = {};
    double Jnew[12][12] = {};

    for (int i = 1; i <= nReco; i++) {
        M[i] = hData->GetBinContent(i);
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
                U[j][i] = (eps[j] > 0.0 && mHat[i] > 0.0) ? hResp->GetBinContent(i, j) * T[j] / (eps[j] * mHat[i]) : 0.0;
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
            // Diagonal errors already contain the common R term once.
            cov[b1][b2] = cov12 * (J[j1][1] * J[j2][2] + J[j1][2] * J[j2][1]);
            for (int m = 1; m <= nReco; m++) {
                cov[b1][b2] += J[j1][m] * J[j2][m] * Merr[m] * Merr[m];
            }
        }
    }
}

void step18_unfolding(TString variation = "nominal", bool applyFeedIn = true)
{
    setCuts(variation);
    static_assert(nPtBins == 2, "The shared-R term here is for two bins");
    const int nIter = unfoldIterations, nScanIter = 10, nb = nPtBins;
    TString base = "output/" + variation + "/";
    TString outDir = outputDir(variation, applyFeedIn ? "unfolding" : "unfolding_no_feed_in");
    TFile fold(base + "response/response.root");
    TFile data(base + "yield_2d/yield_2d.root");
    TFile fits(base + "yield_1d/yield_1d.root");
    auto wout = data.Get<TH1D>("proj_pt_wout");
    auto sigma = data.Get<TParameter<double>>("R_sigma");
    if (!wout || !sigma) throw std::runtime_error("Missing step 5 covariance inputs");
    const double shared = wout->GetBinContent(1) * wout->GetBinContent(2) * std::pow(sigma->GetVal(), 2);

    const char *sourceName[] = {"sideband", "binfit"};
    const char *sourceTitle[] = {"2-D sideband yields", "1-D bin fits"};
    const char *plotTag[] = {"", "_binfit"};
    const char *obsLabel = "pair p_{T} [GeV/c]";
    TString dNTitle = Form("Intermediate #phi: dN/dp_{T} (|y| < %g)", cutPairYMax);
    const char *dNYAxis = "dN / dp_{T} [(GeV/c)^{-1}]";
    TString binLabel[nb];
    for (int i = 0; i < nb; i++) binLabel[i] = Form("%.4g-%.4g", ptEdges[i], ptEdges[i + 1]);
    auto checkBins = [](const TH1D *h) {
        if (!h || h->GetNbinsX() != nPtBins) throw std::runtime_error("Missing or incompatible pT histogram");
        for (int i = 0; i <= nPtBins; ++i)
            if (std::abs(h->GetBinLowEdge(i + 1) - ptEdges[i]) > 1e-12) throw std::runtime_error("Mismatched pT edges");
    };
    checkBins(wout);
    TFile output(outDir + "unfolding.root", "RECREATE");
    TDirectory *dest[] = {&output, output.mkdir(PhiPt::folder[1]), output.mkdir(PhiPt::folder[2])};
    FILE *summary = fopen(outDir + "unfolding.txt", "w");
    FILE *streams[] = {stdout, summary};
    for (FILE *o : streams) {
        fprintf(o, "# Unfolding, %s, variation %s. D'Agostini, %d iteration, feed-in correction %s.\n", sampleName, variation.Data(), nIter,
                applyFeedIn ? "applied" : "off");
        fprintf(o,
                "# MC correction only. Unfolded errors use data covariance at fixed response. BBB also includes efficiency statistics.\n");
        fprintf(o, "# Sideband covariance from shared R before feed-in correction = %.9g\n", shared);
    }
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".2f");
    gStyle->SetPalette(kCool);

    for (int s = 0; s < 2; ++s) {
        auto hData = s ? fits.Get<TH1D>("yield_pt_fit") : data.Get<TH1D>("proj_pt_sub");
        checkBins(hData);
        // Compute both comparisons before drawing the nominal canvas.
        TH1D *spectra[PhiPt::models] = {};
        for (int model = PhiPt::models - 1; model >= 0; --model) {
            TDirectory *src = model ? fold.GetDirectory(PhiPt::folder[model]) : &fold;
            if (!src) throw std::runtime_error("Missing response");
            auto hResp = src->Get<TH2D>("hResponseNorm");
            auto hPrior = src->Get<TH1D>("hPtGen");
            auto inside = src->Get<TH1D>("hPtRec");
            auto all = src->Get<TH1D>("hRecoAll");
            TFile efficiency(base + "mc_efficiency/mc_efficiency" + PhiPt::tag[model] + ".root");
            auto hEff = efficiency.Get<TH1D>("eff_pt");
            checkBins(hEff);
            checkBins(inside);
            checkBins(all);
            if (!hResp || !hPrior || hResp->GetNbinsX() != nb || hResp->GetNbinsY() != nb + 2 || hPrior->GetNbinsX() != nb + 2)
                throw std::runtime_error("Incompatible response and prior");
            for (FILE *o : streams)
                fprintf(o, "\nIntermediate pT unfolding (Iter %d, %s response and prior), yields: %s\n", nIter, PhiPt::label(model),
                        sourceName[s]);
            auto out = dest[model];
            out->cd();
            if (!s) {
                TParameter<int>("applyFeedIn", applyFeedIn).Write();
                TParameter<int>("nIter", nIter).Write();
                src->Get("ptShape")->Write();
                if (model != 1) src->Get(model == 0 && useDipole ? "Q0Squared" : "slopeB")->Write();
            }
            TH1D input(*hData);
            input.SetDirectory(nullptr);
            double off = s ? 0. : shared;
            for (int i = 1; i <= nb; ++i) {
                double count = all->GetBinContent(i);
                if (!(count > 0 && hEff->GetBinContent(i) > 0) ||
                    std::abs(hPrior->GetBinContent(i + 1) * hEff->GetBinContent(i) - count) > 1.e-6)
                    throw std::runtime_error("Steps 16 and 17 disagree");
                double keep = applyFeedIn ? inside->GetBinContent(i) / count : 1.;
                input.SetBinContent(i, keep * hData->GetBinContent(i));
                input.SetBinError(i, keep * hData->GetBinError(i));
                off *= keep;
                for (FILE *o : streams) fprintf(o, "  pt bin %d feed-in removed: %.3f%%\n", i, 100 * (1 - keep));
            }
            TParameter<double>(Form("input_cov12_%s", sourceName[s]), off).Write();
            double Tfid[12] = {}, mHat[12] = {}, cov[12][12] = {};
            unfoldWithJacobian(&input, hResp, hPrior, 2, nIter, Tfid, mHat, cov, off);
            TH1D *hCorr, *hDN, *hFolded, *hRatioBBB, *hDataCopy, *hBBBCorr, *hBBBDN, *hRelErrVsIter[nb];
            TH2D *hCov, *hCorrMat;
            double foldChi2;
            // Book 1-D histograms with exact data bin edges
            hDataCopy = (TH1D *)input.Clone(Form("data_pt_%s", sourceName[s]));

            hCorr = (TH1D *)hData->Clone(Form("corrected_pt_%s", sourceName[s]));
            hCorr->SetTitle(Form("Unfolded yield (Iter %d, %s);%s;#phi #rightarrow K^{+}K^{-} per bin", nIter, sourceName[s], obsLabel));
            hCorr->Reset();

            hDN = (TH1D *)hData->Clone(Form("dN_dpt_%s", sourceName[s]));
            hDN->SetTitle(Form("%s;%s;%s", dNTitle.Data(), obsLabel, dNYAxis));
            hDN->Reset();

            hFolded = (TH1D *)hData->Clone(Form("folded_pt_%s", sourceName[s]));
            hFolded->SetTitle(Form("Refolding check (pt, Iter %d);%s;pairs per bin", nIter, obsLabel));
            hFolded->Reset();

            hRatioBBB = (TH1D *)hData->Clone(Form("ratio_to_bbb_pt_%s", sourceName[s]));
            hRatioBBB->SetTitle(Form("Unfolded Iter %d / 1-D Bin-by-bin;%s;Ratio to 1-D BBB", nIter, obsLabel));
            hRatioBBB->Reset();

            // Bin by bin, for the comparison: S / (rc/mc), as in step 19
            hBBBCorr = (TH1D *)hData->Clone(Form("bbb_corrected_pt_%s", sourceName[s]));
            hBBBCorr->SetTitle(Form("corrected yield, bin by bin;%s;#phi #rightarrow K^{+}K^{-} per bin", obsLabel));
            hBBBCorr->Reset();
            hBBBDN = (TH1D *)hData->Clone(Form("bbb_dN_dpt_%s", sourceName[s]));
            hBBBDN->SetTitle(Form("corrected yield, bin by bin;%s;%s", obsLabel, dNYAxis));
            hBBBDN->Reset();
            for (int b = 1; b <= nb; b++) {
                double signal = hData->GetBinContent(b), signalError = hData->GetBinError(b);
                double eff = hEff->GetBinContent(b), effError = hEff->GetBinError(b);
                double width = hData->GetBinWidth(b);
                double corrected = signal / eff;
                double errorFromData = signalError / eff;
                double errorFromMC = corrected * effError / eff;
                double correctedError = std::sqrt(errorFromData * errorFromData + errorFromMC * errorFromMC);
                hBBBCorr->SetBinContent(b, corrected);
                hBBBCorr->SetBinError(b, correctedError);
                hBBBDN->SetBinContent(b, corrected / width);
                hBBBDN->SetBinError(b, correctedError / width);
            }

            // Book 2-D covariance and correlation histograms
            hCov = new TH2D(Form("cov_pt_%s", sourceName[s]),
                            Form("Covariance matrix (pt, Iter %d);Truth pt bin;Truth pt bin", nIter), nb, 0.5, nb + 0.5,
                            nb, 0.5, nb + 0.5);
            hCorrMat = new TH2D(Form("corr_pt_%s", sourceName[s]),
                                Form("Correlation matrix (pt, Iter %d);Truth pt bin;Truth pt bin", nIter), nb, 0.5,
                                nb + 0.5, nb, 0.5, nb + 0.5);

            // Fill histograms and print full table
            double total = 0.0, totalVar = 0.0, bbbTotal = 0.0;
            // Refolding diagnostic with the feed-in scaled data covariance.
            const double v1 = std::pow(input.GetBinError(1), 2), v2 = std::pow(input.GetBinError(2), 2);
            const double d1 = input.GetBinContent(1) - mHat[1], d2 = input.GetBinContent(2) - mHat[2];
            if (!(v1 * v2 > off * off)) throw std::runtime_error("Singular data covariance");
            foldChi2 = (v2 * d1 * d1 + v1 * d2 * d2 - 2 * off * d1 * d2) / (v1 * v2 - off * off);
            for (FILE *o : streams)
                fprintf(o, "\nBin   edges            Unfolded (Iter %d)           Bin-by-bin           Iter%d/BBB   dN/dpt\n",
                        nIter, nIter);
            for (int b = 1; b <= nb; b++) {
                double err = std::sqrt(cov[b][b]);
                double width = hData->GetBinWidth(b);
                double bbbN = hBBBCorr->GetBinContent(b);
                double bbbE = hBBBCorr->GetBinError(b);
                double ratio = Tfid[b] / bbbN;

                hCorr->SetBinContent(b, Tfid[b]);
                hCorr->SetBinError(b, err);
                hDN->SetBinContent(b, Tfid[b] / width);
                hDN->SetBinError(b, err / width);
                hFolded->SetBinContent(b, mHat[b]);
                hFolded->SetBinError(b, 0.0);
                hRatioBBB->SetBinContent(b, ratio);
                hRatioBBB->SetBinError(b, 0.0);

                total += Tfid[b];
                bbbTotal += bbbN;
                for (int b2 = 1; b2 <= nb; b2++) {
                    totalVar += cov[b][b2];
                    hCov->SetBinContent(b, b2, cov[b][b2]);
                    double err2 = std::sqrt(cov[b2][b2]);
                    double corr = (err > 0 && err2 > 0) ? cov[b][b2] / (err * err2) : 0.0;
                    hCorrMat->SetBinContent(b, b2, corr);
                }

                const char *lbl = binLabel[b - 1].Data();
                hCov->GetXaxis()->SetBinLabel(b, lbl);
                hCov->GetYaxis()->SetBinLabel(b, lbl);
                hCorrMat->GetXaxis()->SetBinLabel(b, lbl);
                hCorrMat->GetYaxis()->SetBinLabel(b, lbl);

                for (FILE *o : streams)
                    fprintf(o, "%2d  (%9.7f, %9.7f]  %8.3f +- %6.3f (%4.1f%%)  %8.3f +- %6.3f    %.4f     %7.1f +- %5.1f\n", b,
                            hData->GetBinLowEdge(b), hData->GetBinLowEdge(b + 1), Tfid[b], err, 100.0 * err / Tfid[b], bbbN, bbbE, ratio,
                            Tfid[b] / width, err / width);
            }
            for (FILE *o : streams) {
                fprintf(o, "Sum                  %8.3f +- %6.3f (%4.1f%%)  %8.3f              %.4f\n", total, std::sqrt(totalVar),
                        100.0 * std::sqrt(totalVar) / total, bbbTotal, total / bbbTotal);
                fprintf(o, "Refolding chi2 (%d bins) = %.4f\n", nb, foldChi2);

                fprintf(o, "\nCorrelation matrix (pt, Iter %d):\n", nIter);
                for (int b = 1; b <= nb; b++) {
                    fprintf(o, "  Bin %d:", b);
                    for (int b2 = 1; b2 <= nb; b2++) {
                        fprintf(o, "  %+.2f", hCorrMat->GetBinContent(b, b2));
                    }
                    fprintf(o, "\n");
                }
            }

            // Scan relative statistical error vs iteration 1..10
            for (int b = 1; b <= nb; b++) {
                hRelErrVsIter[b - 1] =
                    new TH1D(Form("relErr_pt_bin%d_%s", b, sourceName[s]), binLabel[b - 1], nScanIter, 0.5, nScanIter + 0.5);
            }
            for (int it = 1; it <= nScanIter; it++) {
                double Tscan[12] = {}, mScan[12] = {}, covScan[12][12] = {};
                unfoldWithJacobian(&input, hResp, hPrior, 2, it, Tscan, mScan, covScan, off);
                for (int b = 1; b <= nb; b++) {
                    double relPct = 100.0 * std::sqrt(covScan[b][b]) / Tscan[b];
                    hRelErrVsIter[b - 1]->SetBinContent(it, relPct);
                }
            }
            spectra[model] = hDN;
            hCorr->Write();
            hDN->Write();

            hCov->Write();
            hCorrMat->Write();
            hFolded->Write();
            hRatioBBB->Write();
            hDataCopy->Write();
            hBBBCorr->Write();
            hBBBDN->Write();
            for (int b = 0; b < nb; b++) {
                hRelErrVsIter[b]->Write();
            }

            if (model != 0) continue;
            // Use distinct internal names as well as keys for ROOT's object cache.
            auto flat = (TH1D *)spectra[1]->Clone(Form("alt_prior_dN_dpt_%s", sourceName[s]));
            auto best = (TH1D *)spectra[2]->Clone(Form("best_b_dN_dpt_%s", sourceName[s]));
            flat->Write();
            best->Write();
            gROOT->cd();
            // Same canvas and diagnostics as incoherent step 18, pT only.
            double xMin = ptEdges[0] - 0.01, xMax = ptEdges[nb] + 0.01;
            TGraphErrors *gBBB = new TGraphErrors(nb);
            TGraphErrors *gUnf = new TGraphErrors(nb);
            TGraphErrors *gBest = new TGraphErrors(nb);
            TGraphErrors *gAlt = new TGraphErrors(nb);
            TGraphErrors *gRat = new TGraphErrors(nb);

            // Upper end of the dN/dx axis: above the highest point with its error, room for the legend
            double dNMax = 0;
            for (int b = 1; b <= nb; b++) {
                double x = hDN->GetBinCenter(b);
                double w = hDN->GetBinWidth(b);
                double dx = 0.007;

                gBBB->SetPoint(b - 1, x - 1.5 * dx, hBBBDN->GetBinContent(b));
                gBBB->SetPointError(b - 1, 0, hBBBDN->GetBinError(b));

                gUnf->SetPoint(b - 1, x + 0.9 * dx, hDN->GetBinContent(b));
                gUnf->SetPointError(b - 1, 0, hDN->GetBinError(b));

                gBest->SetPoint(b - 1, x - 0.4 * dx, spectra[2]->GetBinContent(b));
                gAlt->SetPoint(b - 1, x + 1.9 * dx, spectra[1]->GetBinContent(b));
                gAlt->SetPointError(b - 1, 0, 0);

                gRat->SetPoint(b - 1, x, hRatioBBB->GetBinContent(b));
                gRat->SetPointError(b - 1, 0.5 * w, 0);

                double top = 1.55 * (hDN->GetBinContent(b) + hDN->GetBinError(b));
                if (top > dNMax) dNMax = top;
                top = 1.55 * (hBBBDN->GetBinContent(b) + hBBBDN->GetBinError(b));
                if (top > dNMax) dNMax = top;
            }

            TCanvas *c = new TCanvas(Form("c_pt_%s", sourceName[s]), "Intermediate Unfolding pt", 1360, 640);
            TPad *pLT = new TPad(Form("pLT_pt_%s", sourceName[s]), "", 0.0, 0.32, 0.50, 1.0);
            pLT->SetLeftMargin(0.16);
            pLT->SetRightMargin(0.04);
            pLT->SetTopMargin(0.10);
            pLT->SetBottomMargin(0.02);
            pLT->Draw();
            TPad *pLB = new TPad(Form("pLB_pt_%s", sourceName[s]), "", 0.0, 0.0, 0.50, 0.32);
            pLB->SetLeftMargin(0.16);
            pLB->SetRightMargin(0.04);
            pLB->SetTopMargin(0.03);
            pLB->SetBottomMargin(0.30);
            pLB->Draw();
            TPad *pR = new TPad(Form("pR_pt_%s", sourceName[s]), "", 0.50, 0.0, 1.0, 1.0);
            pR->SetLeftMargin(0.22);
            pR->SetRightMargin(0.15);
            pR->SetTopMargin(0.10);
            pR->SetBottomMargin(0.18);
            pR->Draw();

            // Top-left: dN/dx
            pLT->cd();
            TH1D *fTop = new TH1D(Form("fTop_pt_%s", sourceName[s]),
                                  Form("%s, %s;%s;%s", dNTitle.Data(), sourceTitle[s], obsLabel, dNYAxis), 10, xMin, xMax);
            fTop->SetMinimum(0);
            fTop->SetMaximum(dNMax);
            fTop->GetXaxis()->SetLabelSize(0);
            fTop->GetYaxis()->SetTitleSize(0.055);
            fTop->GetYaxis()->SetTitleOffset(1.35);
            fTop->GetYaxis()->SetLabelSize(0.046);
            fTop->Draw();

            // Vertical bin boundaries
            for (int b = 1; b < nb; b++) {
                double edge = hData->GetBinLowEdge(b + 1);
                TLine *l = new TLine(edge, 0, edge, dNMax);
                l->SetLineStyle(3);
                l->SetLineColor(kGray + 1);
                l->Draw();
            }

            gBBB->SetMarkerStyle(20);
            gBBB->SetMarkerSize(1.10);
            gBBB->SetMarkerColor(kBlack);
            gBBB->SetLineColor(kBlack);
            gBBB->SetLineWidth(2);
            gBBB->Draw("P SAME");
            gUnf->SetMarkerStyle(21);
            gUnf->SetMarkerSize(1.05);
            gUnf->SetMarkerColor(kRed + 1);
            gUnf->SetLineColor(kRed + 1);
            gUnf->SetLineWidth(2);
            gUnf->Draw("P SAME");
            gBest->SetMarkerStyle(32);
            gBest->SetMarkerColor(kGreen + 2);
            gBest->Draw("P SAME");
            gAlt->SetMarkerStyle(26);
            gAlt->SetMarkerSize(1.00);
            gAlt->SetMarkerColor(kBlue + 1);
            gAlt->Draw("P SAME");

            TLegend *leg = new TLegend(0.43, 0.65, 0.94, 0.885);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextSize(0.036);
            leg->AddEntry(gBBB, Form("Bin-by-bin (%s)", PhiPt::label(0)), "pe");
            leg->AddEntry(gUnf, Form("Unfolding Iter %d (%s)", nIter, PhiPt::label(0)), "pe");
            leg->AddEntry(gAlt, "Unfolding (flat p_{T})", "p");
            leg->AddEntry(gBest, "Unfolding (scan minimum)", "p");
            leg->Draw();

            // Bottom-left: ratio to 1-D bin-by-bin
            pLB->cd();
            TH1D *fBot = new TH1D(Form("fBot_pt_%s", sourceName[s]), Form(";%s;Ratio to 1-D BBB", obsLabel), 10, xMin, xMax);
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

            gRat->SetMarkerStyle(21);
            gRat->SetMarkerSize(1.05);
            gRat->SetMarkerColor(kRed + 1);
            gRat->SetLineColor(kRed + 1);
            gRat->SetLineWidth(2);
            gRat->Draw("P SAME");

            // Right: correlation matrix TH2D
            pR->cd();
            hCorrMat->SetMinimum(-0.5);
            hCorrMat->SetMaximum(1.0);
            hCorrMat->GetXaxis()->SetLabelSize(0.032);
            hCorrMat->GetYaxis()->SetLabelSize(0.032);
            hCorrMat->GetXaxis()->LabelsOption("v");
            hCorrMat->GetXaxis()->SetTitleOffset(2.1);
            hCorrMat->GetYaxis()->SetTitleOffset(2.5);
            hCorrMat->SetMarkerSize(1.45);
            hCorrMat->Draw("COLZ TEXT");

            c->Print(outDir + Form("unfolding_pt%s.pdf", plotTag[s]));
            c->Print(outDir + Form("unfolding_pt%s.png", plotTag[s]));

            // ---------------------------------------------------------------------------------
            // 4. Plot diagnostics: refolding check (left) + relative error vs nIter (right)
            // ---------------------------------------------------------------------------------
            TCanvas *cDiag = new TCanvas(Form("cDiag_%s", sourceName[s]), "Intermediate unfolding diagnostics", 1260, 450);
            cDiag->Divide(2, 1);
            const int binCols[7] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1, kOrange + 7, kCyan + 2};
            const int binMrk[7] = {20, 21, 22, 23, 24, 25, 26};

            {
                // Left: measured data vs forward-folded Iter 1 prediction
                cDiag->cd(1);
                gPad->SetLeftMargin(0.14);
                gPad->SetRightMargin(0.04);

                // Upper end of the axis: above the highest data point with its error, room for the legend
                double dataMax = 0;
                for (int b = 1; b <= nb; b++) {
                    double top = 1.5 * (hDataCopy->GetBinContent(b) + hDataCopy->GetBinError(b));
                    if (top > dataMax) dataMax = top;
                }

                TH1D *hD = (TH1D *)hDataCopy->Clone(Form("hDataDiag_pt_%s", sourceName[s]));
                hD->SetTitle(Form("Refolding check (pt, Iter %d), %s;%s;pairs per bin", nIter, sourceTitle[s], obsLabel));
                hD->SetMinimum(0.0);
                hD->SetMaximum(dataMax);
                hD->SetMarkerStyle(20);
                hD->SetMarkerColor(kBlack);
                hD->SetLineColor(kBlack);
                hD->SetLineWidth(2);
                hD->Draw("E");

                hFolded->SetLineColor(kRed + 1);
                hFolded->SetLineWidth(2);
                hFolded->SetMarkerStyle(24);
                hFolded->SetMarkerColor(kRed + 1);
                hFolded->Draw("HIST SAME");
                hFolded->Draw("P SAME");

                TLegend *legR = new TLegend(0.18, 0.72, 0.62, 0.87);
                legR->SetBorderSize(0);
                legR->SetFillStyle(0);
                legR->SetTextSize(0.042);
                legR->AddEntry(hD, applyFeedIn ? "Data (feed-in corrected)" : "Measured data (M_{i})", "pe");
                legR->AddEntry(hFolded, Form("Refolded Iter %d (#hat{M}_{i})", nIter), "lp");
                legR->Draw();

                TLatex lat;
                lat.SetNDC();
                lat.SetTextSize(0.042);
                lat.DrawLatex(0.65, 0.82, Form("#chi^{2} = %.4f (%d bins)", foldChi2, nb));

                // Right: relative statistical error vs nIter
                cDiag->cd(2);
                gPad->SetLeftMargin(0.14);
                gPad->SetRightMargin(0.04);

                // Upper end of the axis: above the largest relative error of the scan, room for the legend
                double errMax = 0;
                for (int b = 0; b < nb; b++) {
                    double top = 1.55 * hRelErrVsIter[b]->GetMaximum();
                    if (top > errMax) errMax = top;
                }

                TH1D *fErr = new TH1D(Form("fErr_pt_%s", sourceName[s]),
                                      "Statistical error vs nIter (pt);Number of iterations;Relative error [%]", nScanIter,
                                      0.5, nScanIter + 0.5);
                fErr->SetMinimum(10.0);
                fErr->SetMaximum(errMax);
                fErr->Draw();

                TLegend *legE = new TLegend(0.45, 0.72, 0.94, 0.88);
                legE->SetNColumns(2);
                legE->SetBorderSize(0);
                legE->SetFillStyle(0);
                legE->SetTextSize(0.032);
                for (int b = 0; b < nb; b++) {
                    hRelErrVsIter[b]->SetLineColor(binCols[b % 7]);
                    hRelErrVsIter[b]->SetMarkerColor(binCols[b % 7]);
                    hRelErrVsIter[b]->SetMarkerStyle(binMrk[b % 7]);
                    hRelErrVsIter[b]->SetLineWidth(2);
                    hRelErrVsIter[b]->Draw("LP SAME");
                    legE->AddEntry(hRelErrVsIter[b], hRelErrVsIter[b]->GetTitle(), "lp");
                }
                legE->Draw();

                TLine *lIter = new TLine(nIter, 10.0, nIter, errMax);
                lIter->SetLineStyle(2);
                lIter->SetLineColor(kRed + 1);
                lIter->Draw();
            }

            cDiag->Print(outDir + Form("unfolding_diagnostics%s.pdf", plotTag[s]));
            cDiag->Print(outDir + Form("unfolding_diagnostics%s.png", plotTag[s]));
        }
    }
    fclose(summary);
    output.Close();
}
