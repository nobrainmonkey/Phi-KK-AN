// Run from data_analysis/PID/incoherent/PIDElectron/:
//     root -l -b -q ElectronBinFits.C
//
// Bin-by-bin mass fits of the incoherent DATA in every pair-pT bin and every rapidity bin, for
// the four cases of ElectronData.C:
//     case 0: N_prim == 2,    no electron rejection   (nominal of the note)
//     case 1: N_prim == 2,    electron rejection
//     case 2: no N_prim cut,  no electron rejection
//     case 3: no N_prim cut,  electron rejection
// Electron rejection: chi2_ee >= 10 and chi2_ee >= 2 * chi2_KK (corrected).
//
// The recipe is the one of data_analysis/mass_fit_yield/yield_1d.C, for every case:
//   Step 1. Fit the pileup-weighted mass spectrum of ALL pairs with Voigtian + q^a e^{-bq}
//           (q = M - 2 m_K). Free: signal yield, mass, resolution, background. Gamma = PDG.
//   Step 2. Fix the mass, the resolution and the background SHAPE (a, b) to step 1.
//   Step 3. Fit every pT bin and every y bin. Only the signal yield and the background
//           normalization are free.
//   Step 4. In the mass window 1.00 - 1.04 GeV/c^2:
//               S = fitted signal,  B = fitted background,  S/B,  S / sigma_S.
//
// Output: bin_fits/
//   fits_<case>.pdf/.png      all pairs, the 7 pT bins and the 5 y bins of the case
//   s_over_b_bin_fits.pdf/.png  S/B of the bin fits, the four cases
//   ElectronBinFits.txt       every fit
//   ElectronBinFits.root      mass spectra and the S, B, S/B histograms

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include "TSystem.h"
#include "TString.h"
#include "Math/MinimizerOptions.h"
#include <cmath>
#include <cstdio>

const double mK = 0.493677;                       // GeV/c^2
const double fitMin = 2 * mK, fitMax = 1.2;       // GeV/c^2
const double windowLow = 1.00, windowHigh = 1.04; // GeV/c^2
const int nMassBins = 140;
const double massBinWidth = (fitMax - fitMin) / nMassBins;

// Signal: Voigtian in pairs per bin. par[0] = yield, par[1] = mass, par[2] = sigma, par[3] = Gamma.
double Signal(double *x, double *par)
{
    return massBinWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}
// Background: par[0] q^par[1] e^{-par[2] q}, q = M - 2 m_K
double Background(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
double Total(double *x, double *par) { return Signal(x, par) + Background(x, &par[4]); }

void ElectronBinFits()
{
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    TH1::AddDirectory(false);

    // ---------------------------------------------------------------------------------
    // Cuts: the incoherent selection of skim_intime.C, plus the electron requirements
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsMin = 20;
    const double pairYMax = 0.5;
    const double pairPtMin = 0.3, pairPtMax = 0.9; // GeV/c
    const double chi2KKMax = 10, chi2PiPiMin = 15;
    const double chi2EEMin = 10, chi2EEFactor = 2; // keep if ee >= 10 and ee >= 2 * KK

    const int nCases = 4;
    const char *caseName[nCases] = {"nprim2_noErej", "nprim2_Erej", "anyNprim_noErej", "anyNprim_Erej"};
    const char *caseLabel[nCases] = {"N_{prim} = 2, no electron rejection", "N_{prim} = 2, electron rejection",
                                     "no N_{prim} cut, no electron rejection", "no N_{prim} cut, electron rejection"};

    const int nPtBins = 7;
    double ptEdges[nPtBins + 1] = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
    const int nYBins = 5;
    double yEdges[nYBins + 1] = {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50};

    // Mass spectra per case. Index k: 0 = all pairs, 1-7 = pT bins, 8-12 = y bins.
    const int nSpectra = 1 + nPtBins + nYBins;
    TString spectrumLabel[nSpectra];
    spectrumLabel[0] = "all pairs";
    for (int k = 0; k < nPtBins; k++) spectrumLabel[1 + k] = Form("%.3f #leq p_{T} < %.3f GeV/c", ptEdges[k], ptEdges[k + 1]);
    for (int k = 0; k < nYBins; k++) spectrumLabel[1 + nPtBins + k] = Form("%.1f #leq y < %.1f", yEdges[k], yEdges[k + 1]);

    TH1D *massHist[nCases][nSpectra];
    double wWin[nCases][nSpectra] = {}; // sum of w in the window, to compare with S + B
    for (int c = 0; c < nCases; c++)
        for (int k = 0; k < nSpectra; k++)
        {
            massHist[c][k] = new TH1D(Form("mass_%s_%d", caseName[c], k), Form(";M_{KK} [GeV/c^{2}];weighted pairs / %.1f MeV/c^{2}", 1000 * massBinWidth), nMassBins, fitMin, fitMax);
            massHist[c][k]->Sumw2();
        }

    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open("../../../../data/phi-kk-mudst.root");

    TFile *weightFile = TFile::Open("../../../../plots/events/pile_up/weights/pileup_weight_vz45.root");
    TH1D *wSameHalf = (TH1D *)weightFile->Get("w_same_half");

    TFile *shiftFile = TFile::Open("../../../../plots/track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *shiftHist = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    double shiftPMin = shiftHist->GetBinCenter(1);
    double shiftPMax = shiftHist->GetBinCenter(shiftHist->GetNbinsX());

    // ---------------------------------------------------------------------------------
    // Loop over the unlike-sign pairs
    // ---------------------------------------------------------------------------------
    TTree *tree = (TTree *)dataFile->Get("uls_data");

    Double_t mass, pairPt, pairY, chi2PiPi, chi2EE;
    Double_t vx, vy, vz;
    Double_t pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2;
    UShort_t nHits1, nHits2;
    UShort_t bbcEast, bbcWest, nCrossCm, nWestOnly, nEastOnly;
    UInt_t nPrimary;
    tree->SetBranchStatus("*", 0);
    for (const char *name : {"uls_phi_mass", "uls_phi_pt", "uls_phi_rapidity", "uls_phi_x2pipi", "uls_phi_x2ee",
                             "uls_pair_event_vx", "uls_pair_event_vy", "uls_pair_event_vz",
                             "uls_kaon1_pt", "uls_kaon2_pt", "uls_kaon1_eta", "uls_kaon2_eta",
                             "uls_kaon1_nsigma_kaon", "uls_kaon2_nsigma_kaon", "uls_kaon1_nhits", "uls_kaon2_nhits",
                             "uls_pair_BBC_Veto_East", "uls_pair_BBC_Veto_West", "uls_pair_event_n_primary_tracks",
                             "uls_pair_vertex_n_cross_cm", "uls_pair_vertex_n_tpc_west_only", "uls_pair_vertex_n_tpc_east_only"})
        tree->SetBranchStatus(name, 1);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_x2pipi", &chi2PiPi);
    tree->SetBranchAddress("uls_phi_x2ee", &chi2EE);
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
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);

        // Nominal incoherent selection, except N_prim == 2 (a case) -- as skim_intime.C
        if (bbcEast != 0 || bbcWest != 0) continue;
        if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
        if (std::hypot(vx, vy) > vrMax) continue;
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
        if (std::abs(pairY) >= pairYMax) continue;
        if (mass <= fitMin || mass >= fitMax) continue;
        if (pairPt <= pairPtMin || pairPt >= pairPtMax) continue;

        // Corrected chi2_KK
        double p1 = pt1 * std::cosh(eta1);
        double p2 = pt2 * std::cosh(eta2);
        double shiftP1 = std::min(std::max(p1, shiftPMin), shiftPMax);
        double shiftP2 = std::min(std::max(p2, shiftPMin), shiftPMax);
        double corrected1 = nSigmaKaon1 - shiftHist->Interpolate(shiftP1);
        double corrected2 = nSigmaKaon2 - shiftHist->Interpolate(shiftP2);
        double chi2KK = corrected1 * corrected1 + corrected2 * corrected2;
        if (chi2KK > chi2KKMax) continue;
        if (chi2PiPi < chi2PiPiMin) continue;

        // The two switches of the four cases
        bool isNprim2 = nPrimary == 2;
        bool passElectron = chi2EE >= chi2EEMin && chi2EE >= chi2EEFactor * chi2KK;

        // Pileup weight
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        double w = 1;
        if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz - vzCentre)));

        // Which spectra: all pairs, the pT bin, the y bin
        int ptSpectrum = -1, ySpectrum = -1;
        for (int k = 0; k < nPtBins; k++)
            if (pairPt >= ptEdges[k] && pairPt < ptEdges[k + 1]) ptSpectrum = 1 + k;
        for (int k = 0; k < nYBins; k++)
            if (pairY >= yEdges[k] && pairY < yEdges[k + 1]) ySpectrum = 1 + nPtBins + k;

        bool inWindow = mass > windowLow && mass < windowHigh;
        for (int c = 0; c < nCases; c++)
        {
            bool needNprim2 = (c == 0 || c == 1);
            bool needElectron = (c == 1 || c == 3);
            if (needNprim2 && !isNprim2) continue;
            if (needElectron && !passElectron) continue;
            for (int k : {0, ptSpectrum, ySpectrum})
            {
                if (k < 0) continue;
                massHist[c][k]->Fill(mass, w);
                if (inWindow) wWin[c][k] += w;
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Fits
    // ---------------------------------------------------------------------------------
    gSystem->mkdir("bin_fits", true);
    gStyle->SetOptStat(0);
    FILE *out = fopen("bin_fits/ElectronBinFits.txt", "w");
    fprintf(out, "# Bin-by-bin mass fits, incoherent data, pileup-weighted, not efficiency corrected\n");
    fprintf(out, "# Voigtian (Gamma = PDG) + q^a e^{-bq}; mass, resolution and (a, b) fixed to the fit of all pairs of the case\n");
    fprintf(out, "# S, B = fitted signal and background in the mass window %.2f - %.2f GeV/c^2\n", windowLow, windowHigh);

    TH1D *sPtHist[nCases], *bPtHist[nCases], *sbPtHist[nCases], *sYHist[nCases], *bYHist[nCases], *sbYHist[nCases];
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);

    for (int c = 0; c < nCases; c++)
    {
        sPtHist[c] = new TH1D(Form("s_pt_%s", caseName[c]), ";Pair p_{T} [GeV/c];S (bin fit)", nPtBins, ptEdges);
        bPtHist[c] = new TH1D(Form("b_pt_%s", caseName[c]), ";Pair p_{T} [GeV/c];B (bin fit)", nPtBins, ptEdges);
        sbPtHist[c] = new TH1D(Form("sb_pt_%s", caseName[c]), ";Pair p_{T} [GeV/c];S / B in the mass window (bin fits)", nPtBins, ptEdges);
        sYHist[c] = new TH1D(Form("s_y_%s", caseName[c]), ";Pair y;S (bin fit)", nYBins, yEdges);
        bYHist[c] = new TH1D(Form("b_y_%s", caseName[c]), ";Pair y;B (bin fit)", nYBins, yEdges);
        sbYHist[c] = new TH1D(Form("sb_y_%s", caseName[c]), ";Pair y;S / B in the mass window (bin fits)", nYBins, yEdges);

        TCanvas *canvas = new TCanvas(Form("canvas_%s", caseName[c]), "", 2000, 1500);
        canvas->Divide(4, 4, 0.002, 0.002);

        fprintf(out, "\n[%s]\n", caseName[c]);
        fprintf(out, "  spectrum                        status  chi2/ndf      W_win       S        +-       B        +-     S/B    S/sigma_S\n");

        TF1 *f = new TF1(Form("fit_%s", caseName[c]), Total, fitMin, fitMax, 7);
        double signalAll = 0, bkgNormAll = 0, integralAll = massHist[c][0]->Integral();
        for (int k = 0; k < nSpectra; k++)
        {
            if (k == 0)
            {
                // Step 1: all pairs, everything free except Gamma
                f->SetParameters(200, 1.019, 0.004, 0.004249, 50, 1, 5);
                f->FixParameter(3, 0.004249);     // Gamma: PDG width
                f->SetParLimits(1, 1.010, 1.030); // mass
                f->SetParLimits(2, 0.0005, 0.02); // resolution
            }
            else
            {
                // Step 3: start from the fit of all pairs, scaled to the size of the bin
                double fraction = massHist[c][k]->Integral() / integralAll;
                f->SetParameter(0, signalAll * fraction);
                f->SetParameter(4, bkgNormAll * fraction);
            }
            TFitResultPtr result = massHist[c][k]->Fit(f, "WLSRQI0");

            // Signal and background parts
            TF1 *signalFunc = new TF1(Form("signal_%s_%d", caseName[c], k), Signal, fitMin, fitMax, 4);
            for (int i = 0; i < 4; i++) signalFunc->SetParameter(i, f->GetParameter(i));
            TF1 *bkgFunc = new TF1(Form("bkg_%s_%d", caseName[c], k), Background, fitMin, fitMax, 3);
            for (int i = 0; i < 3; i++) bkgFunc->SetParameter(i, f->GetParameter(i + 4));

            // Step 4: S and B in the window (functions are per bin: divide by the bin width)
            double S = signalFunc->Integral(windowLow, windowHigh, 1e-6) / massBinWidth;
            double SErr = f->GetParameter(0) != 0 ? std::abs(f->GetParError(0) * S / f->GetParameter(0)) : 0;
            double B = bkgFunc->Integral(windowLow, windowHigh, 1e-6) / massBinWidth;
            // Error of B from the background normalization. Not meaningful for the fit of all
            // pairs (k == 0), where the shape parameters are free and correlated with it.
            double BErr = (k > 0 && f->GetParameter(4) != 0) ? std::abs(f->GetParError(4) * B / f->GetParameter(4)) : 0;
            double ratio = B > 0 ? S / B : 0;
            double ratioErr = (S > 0 && B > 0) ? ratio * std::sqrt(std::pow(SErr / S, 2) + std::pow(BErr / B, 2)) : 0;

            TString plainLabel = spectrumLabel[k];
            plainLabel.ReplaceAll("#leq", "<=").ReplaceAll("p_{T}", "pT");
            fprintf(out, "  %-30s  %3d   %6.1f/%-3d   %7.1f   %7.1f  %6.1f   %6.2f  %6.2f   %6.1f   %6.1f\n", plainLabel.Data(), result->Status(), result->Chi2(), result->Ndf(),
                    wWin[c][k], S, SErr, B, BErr, ratio, SErr > 0 ? S / SErr : 0);

            if (k >= 1 && k <= nPtBins)
            {
                sPtHist[c]->SetBinContent(k, S);
                sPtHist[c]->SetBinError(k, SErr);
                bPtHist[c]->SetBinContent(k, B);
                bPtHist[c]->SetBinError(k, BErr);
                sbPtHist[c]->SetBinContent(k, ratio);
                sbPtHist[c]->SetBinError(k, ratioErr);
            }
            if (k > nPtBins)
            {
                sYHist[c]->SetBinContent(k - nPtBins, S);
                sYHist[c]->SetBinError(k - nPtBins, SErr);
                bYHist[c]->SetBinContent(k - nPtBins, B);
                bYHist[c]->SetBinError(k - nPtBins, BErr);
                sbYHist[c]->SetBinContent(k - nPtBins, ratio);
                sbYHist[c]->SetBinError(k - nPtBins, ratioErr);
            }

            // Draw: pad 1 = all pairs, pads 2-8 = pT bins, pads 9-13 = y bins
            canvas->cd(k + 1);
            gPad->SetLeftMargin(0.13);
            gPad->SetRightMargin(0.03);
            gPad->SetTopMargin(0.04);
            massHist[c][k]->SetMarkerStyle(20);
            massHist[c][k]->SetMarkerSize(0.5);
            massHist[c][k]->SetLineColor(kBlack);
            massHist[c][k]->SetMaximum(1.5 * massHist[c][k]->GetMaximum());
            massHist[c][k]->SetMinimum(0);
            massHist[c][k]->Draw("E");
            TF1 *fDraw = (TF1 *)f->Clone(Form("draw_%s_%d", caseName[c], k));
            fDraw->SetLineColor(kRed);
            fDraw->SetNpx(1000);
            fDraw->Draw("same");
            bkgFunc->SetLineColor(kBlue);
            bkgFunc->SetLineStyle(2);
            bkgFunc->SetNpx(1000);
            bkgFunc->Draw("same");
            text.SetTextSize(0.050);
            text.DrawLatex(0.42, 0.89, spectrumLabel[k]);
            text.SetTextSize(0.044);
            text.DrawLatex(0.42, 0.82, Form("S = %.1f #pm %.1f", S, SErr));
            if (k == 0) text.DrawLatex(0.42, 0.76, Form("B = %.1f", B));
            else text.DrawLatex(0.42, 0.76, Form("B = %.1f #pm %.1f", B, BErr));
            text.DrawLatex(0.42, 0.70, Form("S/B = %.1f,  S/#sigma_{S} = %.1f", ratio, SErr > 0 ? S / SErr : 0));
            text.DrawLatex(0.42, 0.64, Form("#chi^{2}/ndf = %.0f/%d", result->Chi2(), result->Ndf()));

            if (k == 0)
            {
                // Step 2: fix the mass, the resolution and the background shape for the bins
                signalAll = f->GetParameter(0);
                bkgNormAll = f->GetParameter(4);
                f->FixParameter(1, f->GetParameter(1));
                f->FixParameter(2, f->GetParameter(2));
                f->FixParameter(5, f->GetParameter(5));
                f->FixParameter(6, f->GetParameter(6));
                text.DrawLatex(0.42, 0.58, Form("M = %.2f MeV, #sigma = %.2f MeV", 1000 * f->GetParameter(1), 1000 * f->GetParameter(2)));
            }
        }

        // The recipe, in the first free pad
        canvas->cd(14);
        text.SetTextSize(0.060);
        text.DrawLatex(0.05, 0.88, caseLabel[c]);
        text.SetTextSize(0.046);
        text.DrawLatex(0.05, 0.78, "Incoherent data, 0.3 < p_{T}^{KK} < 0.9 GeV/c, |y| < 0.5");
        text.DrawLatex(0.05, 0.71, "#chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15; pileup-weighted pairs");
        if (c == 1 || c == 3) text.DrawLatex(0.05, 0.64, "Electron rejection: #chi^{2}_{ee} #geq 10 and #chi^{2}_{ee} #geq 2#chi^{2}_{KK}");
        text.DrawLatex(0.05, 0.54, "Fit: Voigtian (#Gamma = PDG) + q^{a}e^{-bq}, q = M - 2m_{K}");
        text.DrawLatex(0.05, 0.47, "Red: total, blue dashed: background");
        text.DrawLatex(0.05, 0.40, "Bins: mass, #sigma, a, b fixed to the fit of all pairs;");
        text.DrawLatex(0.05, 0.33, "free: signal yield and background normalization");
        text.DrawLatex(0.05, 0.23, "S, B: fitted signal and background in 1.00-1.04 GeV/c^{2}");
        text.DrawLatex(0.05, 0.16, "Not corrected for efficiency");

        canvas->Print(Form("bin_fits/fits_%s.pdf", caseName[c]));
        canvas->Print(Form("bin_fits/fits_%s.png", caseName[c]));
    }
    fclose(out);

    // ---------------------------------------------------------------------------------
    // S/B of the bin fits, the four cases
    // ---------------------------------------------------------------------------------
    int caseColor[nCases] = {kBlue + 1, kRed + 1, kBlue + 1, kRed + 1};
    int caseMarker[nCases] = {20, 20, 24, 24};

    TCanvas *sbCanvas = new TCanvas("sbCanvas", "", 1400, 600);
    sbCanvas->Divide(2, 1);
    for (int pad = 0; pad < 2; pad++)
    {
        sbCanvas->cd(pad + 1);
        gPad->SetLeftMargin(0.12);
        gPad->SetRightMargin(0.03);
        gPad->SetTopMargin(0.04);
        TLegend *legend = new TLegend(0.45, 0.58, 0.95, 0.76);
        legend->SetBorderSize(0);
        for (int c = 0; c < nCases; c++)
        {
            TH1D *h = pad == 0 ? sbPtHist[c] : sbYHist[c];
            h->SetMarkerStyle(caseMarker[c]);
            h->SetMarkerColor(caseColor[c]);
            h->SetLineColor(caseColor[c]);
            h->SetMinimum(0);
            h->SetMaximum(40);
            h->Draw(c == 0 ? "E1" : "E1 same");
            legend->AddEntry(h, caseLabel[c], "lp");
        }
        legend->Draw();
        text.SetTextSize(0.034);
        text.DrawLatex(0.16, 0.90, "Incoherent data, pileup-weighted; mass window 1.00-1.04 GeV/c^{2}");
        text.DrawLatex(0.16, 0.85, "S and B from a mass fit in every bin: Voigtian + q^{a}e^{-bq},");
        text.DrawLatex(0.16, 0.80, "shape fixed to the fit of all pairs of the case");
    }
    sbCanvas->Print("bin_fits/s_over_b_bin_fits.pdf");
    sbCanvas->Print("bin_fits/s_over_b_bin_fits.png");

    // ---------------------------------------------------------------------------------
    // Output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open("bin_fits/ElectronBinFits.root", "RECREATE");
    for (int c = 0; c < nCases; c++)
    {
        for (int k = 0; k < nSpectra; k++) massHist[c][k]->Write();
        sPtHist[c]->Write();
        bPtHist[c]->Write();
        sbPtHist[c]->Write();
        sYHist[c]->Write();
        bYHist[c]->Write();
        sbYHist[c]->Write();
    }
    outFile->Close();

    printf("Written: bin_fits/ElectronBinFits.txt and the plots in bin_fits/\n");
}
