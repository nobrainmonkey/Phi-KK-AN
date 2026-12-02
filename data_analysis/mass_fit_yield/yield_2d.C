// Run from data_analysis/mass_fit_yield/ after ../skim_intime.C:
//     root -l -b -q 'yield_2d.C(0)'     coherent    -> output_2d/coherent/
//     root -l -b -q 'yield_2d.C(1)'     incoherent  -> output_2d/incoherent/
//
// In-time (pileup-weighted) yields in 2-D (y, pT) cells, with and without background
// subtraction, and their projections onto pair pT and pair rapidity. The cells have too few
// pairs to fit, so the background is subtracted with one ratio R from the integrated fit
// (the method of plots/signal/*/raw_yield_2d.C), with every pair filled with its pileup weight w.
// For yields from a mass fit in every 1-D bin, see yield_1d.C.
//
// Step 1. Fit the weighted mass spectrum of ALL pairs with  Voigtian + background.
//         Four background shapes; the first, q^a e^{-bq} (q = M - 2 m_K), is nominal.
// Step 2. From the fitted background get
//             R = B_win / B_out
//         B_win = background inside the mass window 1.00 < M < 1.04 GeV/c^2
//         B_out = background outside the window, inside the fit range 2 m_K < M < 1.2 GeV/c^2
// Step 3. In every (y, pT) cell, with the SAME R:
//             without subtraction:  W_win                  +- sqrt(sum of w^2 in the window)
//             with subtraction:     S = W_win - R * W_out
//                                   +- sqrt(sum w^2 (win) + R^2 sum w^2 (out) + (W_out sigma_R)^2)
//         W_win, W_out = sum of w of the pairs inside / outside the window.
// Step 4. Projections: add the cells over y (for pT) or over pT (for y), same formulas.
//
// sigma_R, the statistical uncertainty of R, comes from a bootstrap (step 2b in the code):
// the pairs are resampled 1000 times (every pair enters each resample a Poisson(1) number
// of times), the nominal fit is repeated on every resample, and sigma_R is half of the
// interval that holds the central 68% of the R values. The error from the fit covariance
// is not usable: the background parameters are too poorly constrained (coherent: 61 pairs
// outside the window). sigma_R is the same for every bin, so this part of the error is
// common to all bins.
//
// The shape sqrt(q) (1 + a q) is NOT used as an alternative for the coherent sample. It fixes
// the rise at threshold to sqrt(q), the two-kaon phase space. For coherent pairs the kaons
// near threshold are too soft to be reconstructed, so the efficiency turns on at threshold and
// the measured background rises more slowly. The data say the same: with the exponent free
// (nominal shape) the fit gives a = 1.9, 68% range 1.4 to 2.9, never below 0.5 in 2000
// bootstrap resamples, and the sqrt(q) fit is worse (chi2 42.8/35 against 39.7/34).
// For the incoherent sample it stays: there a = 0.56 and the sqrt(q) fit is as good as the nominal.
// The fit is made and printed for both samples.
//
// Yields are pairs per bin (not divided by the bin width), not corrected for efficiency.
// Coherent: the track-pT cut is not applied (as in the note's nominal yields).
//
// Output in output_2d/<s>/ (<s> = coherent or incoherent):
//   mass_fit_<s>_<shape>.pdf   the four integrated fits
//   yield_2d_<s>.txt           R of every shape, every cell, and the projections
//   yield_2d_<s>.root          TH2D yield_2d_nosub, yield_2d_sub (x = y, y = pT);
//                              TH1D proj_pt_nosub, proj_pt_sub, proj_y_nosub, proj_y_sub; TParameter R_<shape>
//   yield_2d_<s>.pdf           the two 2-D maps
//   yield_2d_proj_<s>.pdf      the projections
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include "TROOT.h"
#include "TRandom3.h"
#include "TSystem.h"
#include "TString.h"
#include "Math/MinimizerOptions.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

const double mK = 0.493677;           // GeV/c^2
const double fitMin = 2 * mK;         // GeV/c^2
const double fitMax = 1.2;            // GeV/c^2
const double windowLow = 1.00, windowHigh = 1.04; // GeV/c^2
double binWidth = 0;                  // GeV/c^2, set in the macro (depends on the sample)

// Signal: Voigtian (Breit-Wigner convolved with a Gaussian), in pairs per bin.
// par[0] = signal yield, par[1] = mass, par[2] = sigma (resolution), par[3] = Gamma (fixed to PDG).
double Signal(double *x, double *par)
{
    return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}

// Backgrounds, as functions of q = M - 2 m_K.
// q^a e^{-bq}  (nominal)
double BkgExpPower(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
// sqrt(q) (1 + a q)
double BkgSqrtLinear(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * std::sqrt(q) * (1 + par[1] * q) : 0;
}
// q^a
double BkgPower(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * std::pow(q, par[1]) : 0;
}
// B0 (1 + a q)
double BkgLinear(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * (1 + par[1] * q) : 0;
}

// Signal + background: par[0-3] signal, par[4-] background.
double TotalExpPower(double *x, double *par) { return Signal(x, par) + BkgExpPower(x, &par[4]); }
double TotalSqrtLinear(double *x, double *par) { return Signal(x, par) + BkgSqrtLinear(x, &par[4]); }
double TotalPower(double *x, double *par) { return Signal(x, par) + BkgPower(x, &par[4]); }
double TotalLinear(double *x, double *par) { return Signal(x, par) + BkgLinear(x, &par[4]); }

// One fit of a mass histogram as in step 1, returning only R = B_win / B_out. Used for the
// bootstrap resamples. total, background: the functions of one shape; startValues: its start values.
double backgroundRatio(TH1D *hist, double (*total)(double *, double *), double (*background)(double *, double *), int nParameters, const double *startValues, double signalStart, int &status)
{
    TF1 f("f_resample", total, fitMin, fitMax, nParameters);
    for (int i = 0; i < nParameters; i++) f.SetParameter(i, startValues[i]);
    f.SetParameter(0, signalStart);
    f.FixParameter(3, 0.004249);
    f.SetParLimits(1, 1.010, 1.030);
    f.SetParLimits(2, 0.0005, 0.02);
    TFitResultPtr result = hist->Fit(&f, "WLSRQI0");
    status = result->Status();
    TF1 bkg("bkg_resample", background, fitMin, fitMax, nParameters - 4);
    for (int i = 0; i < nParameters - 4; i++) bkg.SetParameter(i, f.GetParameter(i + 4));
    double bWin = bkg.Integral(windowLow, windowHigh, 1e-6);
    double bOut = bkg.Integral(fitMin, windowLow, 1e-6) + bkg.Integral(windowHigh, fitMax, 1e-6);
    return bWin / bOut;
}

void yield_2d(int sample = 0)
{
    // The sqrt(q) (1 + a q) shape is an alternative for the incoherent sample only (see the header).
    const bool useSqrtTurnOnShape = sample != 0;
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    const char *sampleName = sample == 0 ? "coherent" : "incoherent";

    // Everything is written to output_2d/<sample>/.
    TString outDir = Form("output_2d/%s/", sampleName);
    gSystem->mkdir(outDir, true);

    // ---------------------------------------------------------------------------------
    // Binning of the analysis note
    // ---------------------------------------------------------------------------------
    int nMassBins = sample == 0 ? 40 : 140;
    binWidth = (fitMax - fitMin) / nMassBins;

    int nYBins, nPtBins;
    double yEdges[10], ptEdges[10];
    if (sample == 0)
    {
        nYBins = 3;
        double y[4] = {-0.5, -0.25, 0.25, 0.5};
        for (int k = 0; k <= nYBins; k++) yEdges[k] = y[k];
        nPtBins = 4;
        double pt[5] = {0, 0.03, 0.05, 0.065, 0.10}; // GeV/c
        for (int k = 0; k <= nPtBins; k++) ptEdges[k] = pt[k];
    }
    else
    {
        nYBins = 5;
        double y[6] = {-0.5, -0.3, -0.1, 0.1, 0.3, 0.5};
        for (int k = 0; k <= nYBins; k++) yEdges[k] = y[k];
        nPtBins = 7;
        double pt[8] = {0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9}; // GeV/c
        for (int k = 0; k <= nPtBins; k++) ptEdges[k] = pt[k];
    }

    // ---------------------------------------------------------------------------------
    // Loop over the unlike-sign pairs of the skim
    // ---------------------------------------------------------------------------------
    TFile *skim = TFile::Open(Form("../intime_%s.root", sampleName));
    TTree *tree = (TTree *)skim->Get("uls");
    Double_t mass, pt, y, w;
    tree->SetBranchAddress("mass", &mass);
    tree->SetBranchAddress("pair_pt", &pt);
    tree->SetBranchAddress("pair_y", &y);
    tree->SetBranchAddress("w", &w);

    gROOT->cd();
    TH1D *massAll = new TH1D("mass_all", Form(";M_{KK} [GeV/c^{2}];weighted pairs / %.1f MeV/c^{2}", 1000 * binWidth), nMassBins, fitMin, fitMax);
    massAll->Sumw2();

    // Per (y, pT) cell: raw count and sums of w and w^2, inside and outside the mass window.
    double nWin[10][10] = {};     // raw pairs in the window
    double sumWWin[10][10] = {};  // sum of w in the window
    double sumW2Win[10][10] = {}; // sum of w^2 in the window
    double sumWOut[10][10] = {};  // sum of w outside the window (in the fit range)
    double sumW2Out[10][10] = {}; // sum of w^2 outside the window

    std::vector<double> pairMass, pairWeight; // every pair, kept for the bootstrap of R
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        massAll->Fill(mass, w);
        pairMass.push_back(mass);
        pairWeight.push_back(w);

        int yBin = -1, ptBin = -1;
        for (int k = 0; k < nYBins; k++)
            if (y >= yEdges[k] && y < yEdges[k + 1]) yBin = k;
        for (int k = 0; k < nPtBins; k++)
            if (pt >= ptEdges[k] && pt < ptEdges[k + 1]) ptBin = k;
        if (yBin < 0 || ptBin < 0) continue;

        bool inWindow = mass > windowLow && mass < windowHigh;
        if (inWindow)
        {
            nWin[yBin][ptBin]++;
            sumWWin[yBin][ptBin] += w;
            sumW2Win[yBin][ptBin] += w * w;
        }
        else
        {
            sumWOut[yBin][ptBin] += w;
            sumW2Out[yBin][ptBin] += w * w;
        }
    }

    // ---------------------------------------------------------------------------------
    // Step 1 and 2: fit the weighted mass spectrum with each background shape, get R
    // ---------------------------------------------------------------------------------
    const int nShapes = 4;
    const char *shapeName[nShapes] = {"exppower", "sqrtlinear", "power", "linear"};
    const char *shapeLabel[nShapes] = {"Voigtian + q^{a} e^{-bq}", "Voigtian + #sqrt{q}(1 + aq)", "Voigtian + q^{a}", "Voigtian + B_{0}(1 + aq)"};
    double (*totalFunc[nShapes])(double *, double *) = {TotalExpPower, TotalSqrtLinear, TotalPower, TotalLinear};
    double (*bkgFunc[nShapes])(double *, double *) = {BkgExpPower, BkgSqrtLinear, BkgPower, BkgLinear};
    int nPar[nShapes] = {7, 6, 6, 6};
    // Start values, as in the note: {N_sig, M, sigma, Gamma, background parameters...}
    double start[nShapes][7] = {{15, 1.019, 0.004, 0.004249, 50, 1, 5},
                                {50, 1.019, 0.004, 0.004249, 5, 0, 0},
                                {50, 1.019, 0.004, 0.004249, 10, 1, 0},
                                {50, 1.019, 0.004, 0.004249, 1, 5, 0}};
    double R[nShapes], sWinFit[nShapes], sWinFitErr[nShapes];

    FILE *out = fopen(outDir + Form("yield_2d_%s.txt", sampleName), "w");
    fprintf(out, "# In-time (pileup-weighted) yields, %s; pairs per bin, not corrected for efficiency\n", sampleName);
    fprintf(out, "# mass window %.2f < M < %.2f GeV/c^2; fit range %.6f - %.2f GeV/c^2, %d bins\n", windowLow, windowHigh, fitMin, fitMax, nMassBins);
    fprintf(out, "# weighted pairs in the fit range: %.2f\n\n", massAll->Integral());
    fprintf(out, "# Integrated fits: R = B_win / B_out\n");

    gStyle->SetOptStat(0);
    for (int s = 0; s < nShapes; s++)
    {
        TF1 *f = new TF1(Form("f_%s", shapeName[s]), totalFunc[s], fitMin, fitMax, nPar[s]);
        for (int i = 0; i < nPar[s]; i++) f->SetParameter(i, start[s][i]);
        f->SetParameter(0, sample == 0 ? 50 : 200);
        f->FixParameter(3, 0.004249);      // Gamma: PDG width
        f->SetParLimits(1, 1.010, 1.030);  // mass
        f->SetParLimits(2, 0.0005, 0.02);  // resolution
        // W: weighted likelihood, L: likelihood, S: return the result, R: fit range, Q: quiet, I: bin integral
        TFitResultPtr result = massAll->Fit(f, "WLSRQI0"); // 0: do not draw here

        // Signal and background parts of the fit.
        TF1 *fSignal = new TF1(Form("signal_%s", shapeName[s]), Signal, fitMin, fitMax, 4);
        for (int i = 0; i < 4; i++) fSignal->SetParameter(i, f->GetParameter(i));
        TF1 *fBkg = new TF1(Form("bkg_%s", shapeName[s]), bkgFunc[s], fitMin, fitMax, nPar[s] - 4);
        for (int i = 0; i < nPar[s] - 4; i++) fBkg->SetParameter(i, f->GetParameter(i + 4));

        // Integrals in pairs (the functions are per bin, so divide by the bin width).
        double bWin = fBkg->Integral(windowLow, windowHigh, 1e-6) / binWidth;
        double bOut = (fBkg->Integral(fitMin, windowLow, 1e-6) + fBkg->Integral(windowHigh, fitMax, 1e-6)) / binWidth;
        R[s] = bWin / bOut;
        sWinFit[s] = fSignal->Integral(windowLow, windowHigh, 1e-6) / binWidth;
        sWinFitErr[s] = f->GetParError(0) * sWinFit[s] / f->GetParameter(0);

        printf("[%-10s] status %d, chi2/ndf %.1f/%d, M = %.2f MeV, sigma = %.2f MeV, S_win(fit) = %.1f +- %.1f, B_win = %.1f, B_out = %.1f, R = %.4f\n",
               shapeName[s], result->Status(), result->Chi2(), result->Ndf(), 1000 * f->GetParameter(1), 1000 * f->GetParameter(2),
               sWinFit[s], sWinFitErr[s], bWin, bOut, R[s]);
        fprintf(out, "%-10s status %d, chi2/ndf %6.1f/%-3d M = %.2f MeV, sigma = %.2f MeV, S_win(fit) = %7.2f +- %5.2f, B_win = %6.2f, B_out = %7.2f, R = %.4f\n",
                shapeName[s], result->Status(), result->Chi2(), result->Ndf(), 1000 * f->GetParameter(1), 1000 * f->GetParameter(2),
                sWinFit[s], sWinFitErr[s], bWin, bOut, R[s]);

        // Plot of the fit.
        TCanvas *c = new TCanvas(Form("c_%s", shapeName[s]), "", 800, 600);
        massAll->SetMarkerStyle(20);
        massAll->SetLineColor(kBlack);
        massAll->Draw("E");
        f->SetLineColor(kRed);
        f->SetNpx(1000);
        f->DrawCopy("SAME");
        fSignal->SetLineColor(kGreen + 2);
        fSignal->SetLineStyle(2);
        fSignal->SetNpx(1000);
        fSignal->Draw("SAME");
        fBkg->SetLineColor(kBlue);
        fBkg->SetLineStyle(2);
        fBkg->SetNpx(1000);
        fBkg->Draw("SAME");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.035);
        text.DrawLatex(0.50, 0.85, Form("%s, pileup-weighted pairs", sampleName));
        text.DrawLatex(0.50, 0.80, shapeLabel[s]);
        text.DrawLatex(0.50, 0.75, Form("S_{win} = %.1f #pm %.1f", sWinFit[s], sWinFitErr[s]));
        text.DrawLatex(0.50, 0.70, Form("M = %.2f MeV, #sigma = %.2f MeV", 1000 * f->GetParameter(1), 1000 * f->GetParameter(2)));
        text.DrawLatex(0.50, 0.65, Form("B_{win} = %.1f, B_{out} = %.1f, R = %.4f", bWin, bOut, R[s]));
        text.DrawLatex(0.50, 0.60, Form("#chi^{2}/ndf = %.1f/%d, status %d", result->Chi2(), result->Ndf(), result->Status()));
        c->Print(outDir + Form("mass_fit_%s_%s.pdf", sampleName, shapeName[s]));
    }

    // Nominal R (q^a e^{-bq}) and the spread of R over the four shapes.
    double Rnominal = R[0];
    // The sqrt(q) shape (index 1) is left out for coherent (useSqrtTurnOnShape).
    double meanR = 0, rmsR = 0;
    int nUsed = 0;
    for (int s = 0; s < nShapes; s++)
    {
        if (s == 1 && !useSqrtTurnOnShape) continue;
        meanR += R[s];
        nUsed++;
    }
    meanR /= nUsed;
    for (int s = 0; s < nShapes; s++)
    {
        if (s == 1 && !useSqrtTurnOnShape) continue;
        rmsR += (R[s] - meanR) * (R[s] - meanR) / nUsed;
    }
    rmsR = std::sqrt(rmsR);
    printf("nominal R = %.4f (exppower); RMS of R over the %d shapes in use = %.4f\n", Rnominal, nUsed, rmsR);
    fprintf(out, "nominal R = %.4f (exppower); RMS of R over the %d shapes in use = %.4f\n", Rnominal, nUsed, rmsR);
    if (!useSqrtTurnOnShape)
        fprintf(out, "sqrtlinear is NOT used for this sample: its sqrt(q) rise at threshold is not expected after the efficiency turn-on, and the fit is worse.\n");

    // ---------------------------------------------------------------------------------
    // Step 2b: statistical uncertainty of R, by bootstrap.
    // Each resample takes every pair a Poisson(1) number of times, which imitates a repeat of
    // the experiment. The nominal fit is redone on every resample; the central 68% of the R
    // values gives sigma_R. Fits that do not converge are left out and counted.
    // ---------------------------------------------------------------------------------
    const int nBootstrap = 1000;
    TRandom3 random(20261201); // fixed seed: the same numbers in every run
    TH1D *resample = (TH1D *)massAll->Clone("resample");
    std::vector<double> rBootstrap;
    int nBootstrapFailed = 0;
    for (int t = 0; t < nBootstrap; t++)
    {
        resample->Reset();
        for (size_t i = 0; i < pairMass.size(); i++)
        {
            int copies = random.Poisson(1);
            for (int k = 0; k < copies; k++) resample->Fill(pairMass[i], pairWeight[i]);
        }
        int status = 0;
        double r = backgroundRatio(resample, totalFunc[0], bkgFunc[0], nPar[0], start[0], sample == 0 ? 50 : 200, status);
        if (status != 0 || !std::isfinite(r))
        {
            nBootstrapFailed++;
            continue;
        }
        rBootstrap.push_back(r);
    }
    std::sort(rBootstrap.begin(), rBootstrap.end());
    double rLow = rBootstrap[int(0.1587 * rBootstrap.size())];
    double rHigh = rBootstrap[int(0.8413 * rBootstrap.size())];
    double sigmaR = 0.5 * (rHigh - rLow);
    printf("bootstrap of R: %d resamples, %d fits failed; 68%% interval %.4f to %.4f; sigma_R = %.4f\n", nBootstrap, nBootstrapFailed, rLow, rHigh, sigmaR);
    fprintf(out, "bootstrap of R: %d resamples, %d fits failed; 68%% interval %.4f to %.4f; sigma_R = %.4f\n", nBootstrap, nBootstrapFailed, rLow, rHigh, sigmaR);
    for (int s = 1; s < nShapes; s++)
        fprintf(out, "  %-10s R = %.4f is %+.1f sigma_R from the nominal%s\n", shapeName[s], R[s], (R[s] - Rnominal) / sigmaR, (s == 1 && !useSqrtTurnOnShape) ? "   (not used)" : "");

    // ---------------------------------------------------------------------------------
    // Step 3: yields per bin, with the same R everywhere
    // ---------------------------------------------------------------------------------
    TH2D *yield2dNoSub = new TH2D("yield_2d_nosub", ";pair y;pair p_{T} [GeV/c];weighted pairs in the window", nYBins, yEdges, nPtBins, ptEdges);
    TH2D *yield2dSub = new TH2D("yield_2d_sub", ";pair y;pair p_{T} [GeV/c];W_{win} - R W_{out}", nYBins, yEdges, nPtBins, ptEdges);
    TH1D *yieldPtNoSub = new TH1D("proj_pt_nosub", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    TH1D *yieldPtSub = new TH1D("proj_pt_sub", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    TH1D *yieldYNoSub = new TH1D("proj_y_nosub", ";pair y;pairs per bin", nYBins, yEdges);
    TH1D *yieldYSub = new TH1D("proj_y_sub", ";pair y;pairs per bin", nYBins, yEdges);

    // 2-D cells.
    fprintf(out, "\n# 2-D (y, pT): N_win = raw pairs; W_win, W_out = sums of w; S = W_win - R W_out\n");
    fprintf(out, "# error of S = sqrt(sum w^2 (win) + R^2 sum w^2 (out) + (W_out sigma_R)^2); the last part is common to all bins\n");
    fprintf(out, "%-15s %-13s %6s %16s %8s %18s\n", "y", "pT [GeV/c]", "N_win", "W_win", "W_out", "S");
    for (int iy = 0; iy < nYBins; iy++)
    {
        for (int ip = 0; ip < nPtBins; ip++)
        {
            double noSub = sumWWin[iy][ip];
            double noSubErr = std::sqrt(sumW2Win[iy][ip]);
            double sub = sumWWin[iy][ip] - Rnominal * sumWOut[iy][ip];
            double subErr = std::sqrt(sumW2Win[iy][ip] + Rnominal * Rnominal * sumW2Out[iy][ip] + std::pow(sumWOut[iy][ip] * sigmaR, 2));
            yield2dNoSub->SetBinContent(iy + 1, ip + 1, noSub);
            yield2dNoSub->SetBinError(iy + 1, ip + 1, noSubErr);
            yield2dSub->SetBinContent(iy + 1, ip + 1, sub);
            yield2dSub->SetBinError(iy + 1, ip + 1, subErr);
            fprintf(out, "%5.2f to %5.2f  %5.3f-%5.3f  %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f\n", yEdges[iy], yEdges[iy + 1], ptEdges[ip],
                    ptEdges[ip + 1], nWin[iy][ip], noSub, noSubErr, sumWOut[iy][ip], sub, subErr);
        }
    }

    // Projection onto pT: sum the cells over y.
    fprintf(out, "\n# Projection onto pair pT (sum over y)\n");
    fprintf(out, "%-13s %6s %16s %8s %18s\n", "pT [GeV/c]", "N_win", "W_win", "W_out", "S");
    printf("\n%-24s %6s %16s %8s %18s\n", "bin", "N_win", "W_win (no sub)", "W_out", "S (subtracted)");
    for (int ip = 0; ip < nPtBins; ip++)
    {
        double n = 0, wWin = 0, w2Win = 0, wOut = 0, w2Out = 0;
        for (int iy = 0; iy < nYBins; iy++)
        {
            n += nWin[iy][ip];
            wWin += sumWWin[iy][ip];
            w2Win += sumW2Win[iy][ip];
            wOut += sumWOut[iy][ip];
            w2Out += sumW2Out[iy][ip];
        }
        double sub = wWin - Rnominal * wOut;
        double subErr = std::sqrt(w2Win + Rnominal * Rnominal * w2Out + std::pow(wOut * sigmaR, 2));
        yieldPtNoSub->SetBinContent(ip + 1, wWin);
        yieldPtNoSub->SetBinError(ip + 1, std::sqrt(w2Win));
        yieldPtSub->SetBinContent(ip + 1, sub);
        yieldPtSub->SetBinError(ip + 1, subErr);
        fprintf(out, "%5.3f-%5.3f  %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f\n", ptEdges[ip], ptEdges[ip + 1], n, wWin, std::sqrt(w2Win), wOut, sub, subErr);
        printf("pT %5.3f-%5.3f GeV/c     %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f\n", ptEdges[ip], ptEdges[ip + 1], n, wWin, std::sqrt(w2Win), wOut, sub, subErr);
    }

    // Projection onto y: sum the cells over pT. Also the total.
    fprintf(out, "\n# Projection onto pair rapidity (sum over pT)\n");
    fprintf(out, "%-15s %6s %16s %8s %18s\n", "y", "N_win", "W_win", "W_out", "S");
    double totalN = 0, totalWWin = 0, totalW2Win = 0, totalWOut = 0, totalW2Out = 0;
    for (int iy = 0; iy < nYBins; iy++)
    {
        double n = 0, wWin = 0, w2Win = 0, wOut = 0, w2Out = 0;
        for (int ip = 0; ip < nPtBins; ip++)
        {
            n += nWin[iy][ip];
            wWin += sumWWin[iy][ip];
            w2Win += sumW2Win[iy][ip];
            wOut += sumWOut[iy][ip];
            w2Out += sumW2Out[iy][ip];
        }
        double sub = wWin - Rnominal * wOut;
        double subErr = std::sqrt(w2Win + Rnominal * Rnominal * w2Out + std::pow(wOut * sigmaR, 2));
        yieldYNoSub->SetBinContent(iy + 1, wWin);
        yieldYNoSub->SetBinError(iy + 1, std::sqrt(w2Win));
        yieldYSub->SetBinContent(iy + 1, sub);
        yieldYSub->SetBinError(iy + 1, subErr);
        fprintf(out, "%5.2f to %5.2f  %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f\n", yEdges[iy], yEdges[iy + 1], n, wWin, std::sqrt(w2Win), wOut, sub, subErr);
        printf("y  %5.2f to %5.2f         %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f\n", yEdges[iy], yEdges[iy + 1], n, wWin, std::sqrt(w2Win), wOut, sub, subErr);
        totalN += n;
        totalWWin += wWin;
        totalW2Win += w2Win;
        totalWOut += wOut;
        totalW2Out += w2Out;
    }
    double totalSub = totalWWin - Rnominal * totalWOut;
    double totalSubErrFixedR = std::sqrt(totalW2Win + Rnominal * Rnominal * totalW2Out);
    double totalSubErr = std::sqrt(totalW2Win + Rnominal * Rnominal * totalW2Out + std::pow(totalWOut * sigmaR, 2));
    double totalShapeSyst = rmsR * totalWOut; // spread of the shapes in use: RMS(R) * W_out, for comparison with W_out sigma_R
    fprintf(out, "\n# Total\n");
    fprintf(out, "N_win = %.0f, W_win = %.2f +- %.2f, W_out = %.2f, S = %.2f +- %.2f (stat, R fixed: %.2f; from R: W_out sigma_R = %.2f); RMS(R) * W_out = %.2f\n", totalN,
            totalWWin, std::sqrt(totalW2Win), totalWOut, totalSub, totalSubErr, totalSubErrFixedR, totalWOut * sigmaR, totalShapeSyst);
    fprintf(out, "S_win of the nominal integrated fit, for comparison: %.2f +- %.2f\n", sWinFit[0], sWinFitErr[0]);
    printf("total                    %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f  (R fixed: %.2f; RMS(R) * W_out = %.2f)\n", totalN, totalWWin,
           std::sqrt(totalW2Win), totalWOut, totalSub, totalSubErr, totalSubErrFixedR, totalShapeSyst);
    printf("S_win of the nominal integrated fit, for comparison: %.2f +- %.2f\n", sWinFit[0], sWinFitErr[0]);
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + Form("yield_2d_%s.root", sampleName), "RECREATE");
    massAll->Write();
    yieldPtNoSub->Write();
    yieldPtSub->Write();
    yieldYNoSub->Write();
    yieldYSub->Write();
    yield2dNoSub->Write();
    yield2dSub->Write();
    for (int s = 0; s < nShapes; s++) TParameter<double>(Form("R_%s", shapeName[s]), R[s]).Write();
    TParameter<double>("R_sigma", sigmaR).Write(); // bootstrap, half of the central 68% interval
    TParameter<double>("R_low", rLow).Write();
    TParameter<double>("R_high", rHigh).Write();
    outFile->Close();

    // ---------------------------------------------------------------------------------
    // Plot: projections, without (open) and with (filled) background subtraction
    // ---------------------------------------------------------------------------------
    TCanvas *c1 = new TCanvas("c_1d", "", 1300, 550);
    c1->Divide(2, 1);
    TH1D *noSubList[2] = {yieldPtNoSub, yieldYNoSub};
    TH1D *subList[2] = {yieldPtSub, yieldYSub};
    for (int pad = 0; pad < 2; pad++)
    {
        c1->cd(pad + 1);
        gPad->SetTopMargin(0.10);
        noSubList[pad]->SetMinimum(0);
        noSubList[pad]->SetMaximum(1.6 * noSubList[pad]->GetMaximum());
        noSubList[pad]->SetMarkerStyle(24);
        noSubList[pad]->SetLineColor(kBlack);
        subList[pad]->SetMarkerStyle(20);
        subList[pad]->SetMarkerColor(kRed + 1);
        subList[pad]->SetLineColor(kRed + 1);
        noSubList[pad]->Draw("E1");
        subList[pad]->Draw("E1 SAME");
        TLegend *legend = new TLegend(0.14, 0.74, 0.80, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(noSubList[pad], Form("W_{win}, no subtraction (total %.1f)", totalWWin), "lp");
        legend->AddEntry(subList[pad], Form("W_{win} - R W_{out}, R = %.4f (total %.1f)", Rnominal, totalSub), "lp");
        legend->Draw();
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        text.DrawLatex(0.10, 0.93, Form("%s, projection of the 2-D cells, pileup-weighted", sampleName));
    }
    c1->Print(outDir + Form("yield_2d_proj_%s.pdf", sampleName));

    // ---------------------------------------------------------------------------------
    // Plot: 2-D yields, without (left) and with (right) background subtraction
    // ---------------------------------------------------------------------------------
    gStyle->SetPaintTextFormat(".1f");
    TCanvas *c2 = new TCanvas("c_2d", "", 1500, 600);
    c2->Divide(2, 1);
    TH2D *list2d[2] = {yield2dNoSub, yield2dSub};
    const char *title2d[2] = {"no subtraction: W_{win}", "subtracted: W_{win} - R W_{out}"};
    for (int pad = 0; pad < 2; pad++)
    {
        c2->cd(pad + 1);
        gPad->SetRightMargin(0.15);
        gPad->SetTopMargin(0.10);
        list2d[pad]->SetMarkerSize(sample == 0 ? 1.6 : 1.1);
        list2d[pad]->Draw("COLZ TEXTE");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        text.DrawLatex(0.10, 0.93, Form("%s, %s", sampleName, title2d[pad]));
    }
    c2->Print(outDir + Form("yield_2d_%s.pdf", sampleName));
}
