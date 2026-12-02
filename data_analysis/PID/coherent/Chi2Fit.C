// Run from data_analysis/PID/coherent/:
//     root -l -b -q Chi2Fit.C                 pair pT <= 0.5 GeV/c (loosened; default)
//     root -l -b -q 'Chi2Fit.C(0.10)'         the nominal coherent pT cut
//     root -l -b -q 'Chi2Fit.C(0.15)'         any other cut
//
// Coherent PID efficiency, method 3: fit the chi2_KK distribution with a kaon shape plus a
// rising background, and take the fraction of the kaon shape below the cut.
//
// Selection: the coherent selection WITHOUT the PID cut, with the pair-pT cut loosened to
// pairPtMax. Two samples:
//     window    1.00 < M_KK < 1.04 GeV/c^2             the phi
//     sideband  the rest of the mass range, up to 1.2   K+K- continuum (real kaons) + background
// chi2_KK is the corrected one, fitted in 0 - 60 (complete there, see GapCount.C).
//
// Shapes, as pairs per bin:
//     kaon pairs   N * 1/(2s) * exp(-x / (2s))
//                  the chi2 distribution of two tracks with Gaussian nSigmaKaon of variance s;
//                  s = 1 for unit Gaussians
//     background   B * (n + 1) / 60^(n+1) * x^n          rising, B = pairs in 0 - 60
//
// Step 1. Sideband: free N, s, B, n. This gives the background shape n from data.
// Step 2. Window:   free N, s, B; n fixed to step 1.
// Step 3. PID efficiency of the cut chi2_KK <= 15 from the kaon shape:
//             eff = 1 - exp(-15 / (2s))
//         for the window (the phi) and for the sideband kaons.
// Comparison only: the same fits with a Gamma shape x^(k-1) exp(-x/theta) for the kaons
//         (k = 1 is the exponential above), eff = P(k, 15/theta).
//
// Binned Poisson likelihood fits of raw pair counts (no pileup weight).
// Output: chi2_fit/chi2_fit_pt<XXX>.pdf/.png/.txt/.root   (XXX = 100 * pairPtMax)

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TMath.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>

const double chi2Max = 60;                    // fit range 0 - 60
const int nChi2Bins = 24;                     // bins of 2.5
const double chi2BinWidth = chi2Max / nChi2Bins;

// Kaon pairs: par[0] = N (pairs in 0 - infinity), par[1] = s (variance of nSigmaKaon)
double KaonShape(double *x, double *par)
{
    return chi2BinWidth * par[0] / (2 * par[1]) * std::exp(-x[0] / (2 * par[1]));
}
// Background: par[0] = B (pairs in 0 - 60), par[1] = n
double BkgShape(double *x, double *par)
{
    return chi2BinWidth * par[0] * (par[1] + 1) / std::pow(chi2Max, par[1] + 1) * std::pow(x[0], par[1]);
}
double TotalShape(double *x, double *par) { return KaonShape(x, par) + BkgShape(x, &par[2]); }

// Comparison: Gamma shape for the kaons. par[0] = N, par[1] = k, par[2] = theta
double KaonGamma(double *x, double *par)
{
    if (x[0] <= 0) return 0;
    return chi2BinWidth * par[0] * TMath::GammaDist(x[0], par[1], 0, par[2]);
}
double TotalGamma(double *x, double *par) { return KaonGamma(x, par) + BkgShape(x, &par[3]); }

void Chi2Fit(double pairPtMax = 0.5)
{
    // ---------------------------------------------------------------------------------
    // Cuts: the coherent selection of data_analysis/skim_intime.C, without the PID cut,
    // with the pair-pT cut pairPtMax
    // ---------------------------------------------------------------------------------
    const double kaonMass = 0.493677;                    // GeV/c^2
    const double massLow = 2 * kaonMass, massHigh = 1.2; // GeV/c^2, mass range of the tuple
    const double windowLow = 1.00, windowHigh = 1.04;    // GeV/c^2, phi mass window
    const double vzCentre = -5, vzHalfWidth = 45;        // cm
    const double vrMax = 5;                              // cm
    const int nHitsMin = 20;
    const double pairYMax = 0.5;
    const double chi2Cut = 15; // the PID cut

    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open("../../../data/phi-kk-mudst.root");
    TTree *tree = (TTree *)dataFile->Get("uls_data");

    TFile *shiftFile = TFile::Open("../../../plots/track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *shiftHist = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    double shiftPMin = shiftHist->GetBinCenter(1);
    double shiftPMax = shiftHist->GetBinCenter(shiftHist->GetNbinsX());

    Double_t mass, pairPt, pairY, vx, vy, vz;
    Double_t pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2;
    UShort_t nHits1, nHits2, bbcEast, bbcWest;
    UInt_t nPrimary;
    tree->SetBranchStatus("*", 0);
    for (const char *name : {"uls_phi_mass", "uls_phi_pt", "uls_phi_rapidity",
                             "uls_pair_event_vx", "uls_pair_event_vy", "uls_pair_event_vz",
                             "uls_kaon1_pt", "uls_kaon2_pt", "uls_kaon1_eta", "uls_kaon2_eta",
                             "uls_kaon1_nsigma_kaon", "uls_kaon2_nsigma_kaon", "uls_kaon1_nhits", "uls_kaon2_nhits",
                             "uls_pair_BBC_Veto_East", "uls_pair_BBC_Veto_West", "uls_pair_event_n_primary_tracks"})
        tree->SetBranchStatus(name, 1);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_pair_event_vx", &vx);
    tree->SetBranchAddress("uls_pair_event_vy", &vy);
    tree->SetBranchAddress("uls_pair_event_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nSigmaKaon1);
    tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nSigmaKaon2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);

    // ---------------------------------------------------------------------------------
    // chi2_KK histograms of the two samples. Index 0 = window, 1 = sideband.
    // ---------------------------------------------------------------------------------
    TH1::AddDirectory(false);
    const char *sampleName[2] = {"window", "sideband"};
    TH1D *chi2Hist[2];
    double nBelowCut[2] = {}, nAboveCut[2] = {}; // counted in 0 - 60
    for (int s = 0; s < 2; s++)
    {
        chi2Hist[s] = new TH1D(Form("chi2_%s", sampleName[s]), Form(";corrected #chi^{2}_{KK};pairs / %.1f", chi2BinWidth), nChi2Bins, 0, chi2Max);
        chi2Hist[s]->Sumw2();
    }

    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);

        if (bbcEast != 0 || bbcWest != 0) continue;
        if (nPrimary != 2) continue;
        if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
        if (std::hypot(vx, vy) > vrMax) continue;
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
        if (std::abs(pairY) >= pairYMax) continue;
        if (mass <= massLow || mass >= massHigh) continue;
        if (pairPt > pairPtMax) continue;

        // Corrected chi2_KK
        double p1 = pt1 * std::cosh(eta1);
        double p2 = pt2 * std::cosh(eta2);
        double corrected1 = nSigmaKaon1 - shiftHist->Interpolate(std::min(std::max(p1, shiftPMin), shiftPMax));
        double corrected2 = nSigmaKaon2 - shiftHist->Interpolate(std::min(std::max(p2, shiftPMin), shiftPMax));
        double chi2KK = corrected1 * corrected1 + corrected2 * corrected2;
        if (chi2KK >= chi2Max) continue;

        int s = (mass > windowLow && mass < windowHigh) ? 0 : 1;
        chi2Hist[s]->Fill(chi2KK);
        if (chi2KK <= chi2Cut) nBelowCut[s]++;
        else nAboveCut[s]++;
    }

    // ---------------------------------------------------------------------------------
    // Fits. Order: sideband first (gives the background shape n), then the window.
    // ---------------------------------------------------------------------------------
    TString tag = Form("pt%03d", int(std::round(100 * pairPtMax)));
    gSystem->mkdir("chi2_fit", true);
    FILE *out = fopen(Form("chi2_fit/chi2_fit_%s.txt", tag.Data()), "w");
    fprintf(out, "# Coherent PID efficiency, method 3: fit of the corrected chi2_KK in 0 - %.0f, pair pT <= %.2f GeV/c\n", chi2Max, pairPtMax);
    fprintf(out, "# kaon pairs N/(2s) exp(-x/(2s)) + background B (n+1)/60^(n+1) x^n; raw pairs, Poisson likelihood\n");

    TF1 *fitFunc[2], *kaonFunc[2], *bkgFunc[2];
    double sFit[2], sErr[2], eff[2], effErr[2], bkgBelow[2], kaonTotal[2], bkgTotal[2];
    double effGamma[2];
    double nBackground = 1; // exponent n of the background, from the sideband

    for (int s : {1, 0}) // 1 = sideband first, then 0 = window
    {
        // ---- exponential kaon shape + rising background
        fitFunc[s] = new TF1(Form("fit_%s", sampleName[s]), TotalShape, 0, chi2Max, 4);
        fitFunc[s]->SetParNames("N_kaon", "s", "B_bkg", "n_bkg");
        fitFunc[s]->SetParameters(nBelowCut[s], 1.0, std::max(nAboveCut[s], 0.5), nBackground);
        fitFunc[s]->SetParLimits(0, 0, 10 * (nBelowCut[s] + 1));
        fitFunc[s]->SetParLimits(1, 0.3, 5);
        fitFunc[s]->SetParLimits(2, 0, 10 * (nAboveCut[s] + 5));
        if (s == 1) fitFunc[s]->SetParLimits(3, 0, 8);       // sideband: background shape free
        else fitFunc[s]->FixParameter(3, nBackground);       // window: shape from the sideband
        // L: Poisson likelihood, I: integral of the function over the bin, S: result, Q: quiet, 0: no draw
        TFitResultPtr result = chi2Hist[s]->Fit(fitFunc[s], "LISQ0");
        if (s == 1) nBackground = fitFunc[s]->GetParameter(3);

        kaonFunc[s] = new TF1(Form("kaon_%s", sampleName[s]), KaonShape, 0, chi2Max, 2);
        kaonFunc[s]->SetParameters(fitFunc[s]->GetParameter(0), fitFunc[s]->GetParameter(1));
        bkgFunc[s] = new TF1(Form("bkg_%s", sampleName[s]), BkgShape, 0, chi2Max, 2);
        bkgFunc[s]->SetParameters(fitFunc[s]->GetParameter(2), fitFunc[s]->GetParameter(3));

        // Step 3: efficiency of chi2_KK <= 15 from the kaon shape, and its error from s
        sFit[s] = fitFunc[s]->GetParameter(1);
        sErr[s] = fitFunc[s]->GetParError(1);
        double tail = std::exp(-chi2Cut / (2 * sFit[s])); // fraction of kaon pairs above the cut
        eff[s] = 1 - tail;
        effErr[s] = tail * chi2Cut / (2 * sFit[s] * sFit[s]) * sErr[s];
        kaonTotal[s] = fitFunc[s]->GetParameter(0);
        bkgTotal[s] = fitFunc[s]->GetParameter(2);
        bkgBelow[s] = bkgTotal[s] * std::pow(chi2Cut / chi2Max, fitFunc[s]->GetParameter(3) + 1); // background below the cut

        // ---- comparison: Gamma kaon shape
        TF1 *gammaFit = new TF1(Form("gamma_%s", sampleName[s]), TotalGamma, 0, chi2Max, 5);
        gammaFit->SetParameters(nBelowCut[s], 1.0, 2 * sFit[s], bkgTotal[s], nBackground);
        gammaFit->SetParLimits(0, 0, 10 * (nBelowCut[s] + 1));
        gammaFit->SetParLimits(1, 0.3, 3);
        gammaFit->SetParLimits(2, 0.5, 10);
        gammaFit->SetParLimits(3, 0, 10 * (nAboveCut[s] + 5));
        gammaFit->FixParameter(4, nBackground); // background shape from the exponential sideband fit
        TFitResultPtr gammaResult = chi2Hist[s]->Fit(gammaFit, "LISQ0");
        effGamma[s] = TMath::Gamma(gammaFit->GetParameter(1), chi2Cut / gammaFit->GetParameter(2)); // regularized P(k, x)

        fprintf(out, "\n[%s] pairs in 0 - %.0f: %.0f below the cut, %.0f above\n", sampleName[s], chi2Max, nBelowCut[s], nAboveCut[s]);
        fprintf(out, "  fit status %d, likelihood chi2 / ndf = %.1f / %d\n", result->Status(), result->Chi2(), result->Ndf());
        fprintf(out, "  kaon pairs N = %.1f +- %.1f, s = %.3f +- %.3f;  background B = %.1f +- %.1f, n = %.2f +- %.2f\n", kaonTotal[s], fitFunc[s]->GetParError(0), sFit[s],
                sErr[s], bkgTotal[s], fitFunc[s]->GetParError(2), fitFunc[s]->GetParameter(3), fitFunc[s]->GetParError(3));
        fprintf(out, "  background below the cut: %.2f pairs\n", bkgBelow[s]);
        fprintf(out, "  PID efficiency (kaon shape below %.0f): %.4f +- %.4f\n", chi2Cut, eff[s], effErr[s]);
        fprintf(out, "  comparison, Gamma shape: k = %.2f +- %.2f, theta = %.2f +- %.2f, status %d -> efficiency %.4f\n", gammaFit->GetParameter(1), gammaFit->GetParError(1),
                gammaFit->GetParameter(2), gammaFit->GetParError(2), gammaResult->Status(), effGamma[s]);
    }
    fclose(out);
    printf("pair pT <= %.2f: PID efficiency from the chi2_KK fit: window %.4f +- %.4f (s = %.2f), sideband kaons %.4f +- %.4f (s = %.2f)\n", pairPtMax, eff[0], effErr[0],
           sFit[0], eff[1], effErr[1], sFit[1]);

    // ---------------------------------------------------------------------------------
    // Plot: sideband (left) and window (right)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);

    TCanvas *canvas = new TCanvas("canvas", "", 1500, 650);
    canvas->Divide(2, 1);
    for (int pad = 0; pad < 2; pad++)
    {
        int s = pad == 0 ? 1 : 0; // sideband on the left
        canvas->cd(pad + 1);
        gPad->SetLogy();
        gPad->SetLeftMargin(0.11);
        gPad->SetRightMargin(0.03);
        gPad->SetTopMargin(0.05);

        chi2Hist[s]->SetMarkerStyle(20);
        chi2Hist[s]->SetLineColor(kBlack);
        chi2Hist[s]->SetMinimum(0.05);
        chi2Hist[s]->SetMaximum(3e4 * std::max(1.0, chi2Hist[s]->GetMaximum() / 50));
        chi2Hist[s]->Draw("E1");
        fitFunc[s]->SetLineColor(kRed);
        fitFunc[s]->SetNpx(600);
        fitFunc[s]->Draw("same");
        kaonFunc[s]->SetLineColor(kGreen + 2);
        kaonFunc[s]->SetLineStyle(2);
        kaonFunc[s]->SetNpx(600);
        kaonFunc[s]->Draw("same");
        bkgFunc[s]->SetLineColor(kBlue);
        bkgFunc[s]->SetLineStyle(2);
        bkgFunc[s]->SetNpx(600);
        bkgFunc[s]->Draw("same");
        TLine *cutLine = new TLine(chi2Cut, 0.05, chi2Cut, 30);
        cutLine->SetLineColor(kGray + 2);
        cutLine->SetLineWidth(2);
        cutLine->Draw();

        TLegend *legend = new TLegend(0.60, 0.46, 0.95, 0.60);
        legend->SetBorderSize(0);
        legend->AddEntry(chi2Hist[s], "Data, raw pairs", "lp");
        legend->AddEntry(fitFunc[s], "Fit", "l");
        legend->AddEntry(kaonFunc[s], "Kaon pairs: N/(2s) e^{-x/(2s)}", "l");
        legend->AddEntry(bkgFunc[s], "Background: #propto x^{n}", "l");
        legend->Draw();

        text.SetTextSize(0.034);
        if (s == 1) text.DrawLatex(0.15, 0.90, Form("Sideband: M_{KK} outside 1.00-1.04, up to 1.2 GeV/c^{2}"));
        else text.DrawLatex(0.15, 0.90, "Window: 1.00 < M_{KK} < 1.04 GeV/c^{2}");
        text.SetTextSize(0.030);
        text.DrawLatex(0.15, 0.85, Form("ULS data, coherent event cuts, p_{T}^{KK} #leq %.2f GeV/c, |y| < 0.5, no PID cut", pairPtMax));
        text.DrawLatex(0.15, 0.80, Form("Pairs in 0-%.0f: %.0f at #chi^{2}_{KK} #leq %.0f, %.0f above (grey line: the cut)", chi2Max, nBelowCut[s], chi2Cut, nAboveCut[s]));
        text.DrawLatex(0.15, 0.75, Form("Kaons: N = %.1f, s = %.2f #pm %.2f (unit Gaussians: s = 1)", kaonTotal[s], sFit[s], sErr[s]));
        if (s == 1) text.DrawLatex(0.15, 0.70, Form("Background: B = %.1f, n = %.2f #pm %.2f (free); %.1f pairs below the cut", bkgTotal[s], fitFunc[s]->GetParameter(3), fitFunc[s]->GetParError(3), bkgBelow[s]));
        else text.DrawLatex(0.15, 0.70, Form("Background: B = %.1f, n = %.2f fixed to the sideband; %.2f pairs below the cut", bkgTotal[s], fitFunc[s]->GetParameter(3), bkgBelow[s]));
        text.DrawLatex(0.15, 0.65, Form("#varepsilon_{PID} = 1 - e^{-%.0f/(2s)} = %.4f #pm %.4f  (Gamma shape: %.4f)", chi2Cut, eff[s], effErr[s], effGamma[s]));
    }
    canvas->Print(Form("chi2_fit/chi2_fit_%s.pdf", tag.Data()));
    canvas->Print(Form("chi2_fit/chi2_fit_%s.png", tag.Data()));

    TFile *outFile = TFile::Open(Form("chi2_fit/chi2_fit_%s.root", tag.Data()), "RECREATE");
    for (int s = 0; s < 2; s++)
    {
        chi2Hist[s]->Write();
        fitFunc[s]->Write();
    }
    outFile->Close();
}
