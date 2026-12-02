// Run from results/coherent/:   root -l -b -q 'step05_yield_2d.C("nominal")'
//
// STEP 5. In-time (pileup-weighted) yields in 2-D (y, pT) cells, with and without background
// subtraction, and their projections onto pair pT and pair rapidity. THE NOMINAL YIELDS of the
// cross section are the projections proj_pt_sub and proj_y_sub.
// The cells have too few pairs to fit, so the background is subtracted with one ratio R from the
// fit of all pairs. Every pair is filled with its pileup weight w.
//
// Reads
//   output/<variation>/data_skim/skim.root    tree uls (step 4)
// Writes, in output/<variation>/yield_2d/
//   mass_fit_<shape>.pdf   the four integrated fits
//   yield_2d.txt           R of every shape, every cell, and the projections
//   yield_2d.root          TH2D yield_2d_nosub, yield_2d_sub (x = y, y = pT);
//                          TH1D proj_pt_nosub, proj_pt_sub, proj_y_nosub, proj_y_sub; mass_all;
//                          TParameter R_<shape>, R_nominal
//   yield_2d.pdf           the two 2-D maps
//   yield_2d_proj.pdf      the projections
//
// Step 1. Fit the weighted mass spectrum of ALL pairs with  Voigtian + background.
//         Four background shapes; the one chosen by backgroundShape in cuts.h is nominal
//         (0: q^a e^{-bq}, q = M - 2 m_K).
// Step 2. From the fitted background get
//             R = B_win / B_out
//         B_win = background inside the mass window (cutMassWindowLow, cutMassWindowHigh)
//         B_out = background outside the window, inside the fit range (fitMassMin, fitMassMax)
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
// common to all bins; the cross-section step adds it linearly in the sum over the bins.
// The alternative shapes are compared with sigma_R in yield_2d.txt.
//
// Yields are pairs per bin (not divided by the bin width), not corrected for efficiency.
// The track-pT cut is not applied.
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
#include "cuts.h"
#include "inputs.h"

// The mass window, the fit range and the number of mass bins come from cuts.h.
double binWidth = 0; // GeV/c^2, width of a mass bin, set in the macro

// Signal: Voigtian (Breit-Wigner convolved with a Gaussian), in pairs per bin.
// par[0] = signal yield, par[1] = mass, par[2] = sigma (resolution), par[3] = Gamma (fixed to PDG).
// With signalShape = 1 (cuts.h) the Voigtian is replaced by the reconstructed mass distribution of the
// simulation: signalTemplate, a histogram normalised to unit sum, shifted so that its peak (PDG mass in the
// simulation) sits at par[1]. par[2] and par[3] are then not used.
TH1D *signalTemplate = 0;             // set in the macro if signalShape == 1
const double templateMass = 1.019461; // GeV/c^2, phi mass of the simulation (PDG)

// Fraction of the template between two masses (a histogram: its content is spread evenly inside each bin).
double templateFraction(double low, double high)
{
    TAxis *axis = signalTemplate->GetXaxis();
    if (low < axis->GetXmin()) low = axis->GetXmin();
    if (high > axis->GetXmax()) high = axis->GetXmax();
    if (high <= low) return 0;
    int binLow = axis->FindBin(low), binHigh = axis->FindBin(high);
    if (binHigh > axis->GetNbins()) binHigh = axis->GetNbins();
    if (binLow == binHigh) return signalTemplate->GetBinContent(binLow) * (high - low) / axis->GetBinWidth(binLow);
    double sum = signalTemplate->GetBinContent(binLow) * (axis->GetBinUpEdge(binLow) - low) / axis->GetBinWidth(binLow);
    for (int b = binLow + 1; b < binHigh; b++) sum += signalTemplate->GetBinContent(b);
    sum += signalTemplate->GetBinContent(binHigh) * (high - axis->GetBinLowEdge(binHigh)) / axis->GetBinWidth(binHigh);
    return sum;
}

double Signal(double *x, double *par)
{
    if (signalTemplate)
    {
        // The template has no formula. The function is made constant inside every bin of the mass histogram of
        // the data, equal to what the shifted template puts into that bin. The fit integrates the function over
        // each bin, so it gets exactly that content, and no numerical integration of a histogram is needed.
        double shift = par[1] - templateMass;
        int k = int((x[0] - fitMassMin) / binWidth);
        double low = fitMassMin + k * binWidth;
        return par[0] * templateFraction(low - shift, low + binWidth - shift);
    }
    return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}

// Backgrounds, as functions of q = M - 2 m_K.
// q^a e^{-bq}  (nominal)
double BkgExpPower(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
// sqrt(q) (1 + a q)
double BkgSqrtLinear(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::sqrt(q) * (1 + par[1] * q) : 0;
}
// q^a
double BkgPower(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) : 0;
}
// B0 (1 + a q)
double BkgLinear(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * (1 + par[1] * q) : 0;
}

// Signal + background: par[0-3] signal, par[4-] background.
double TotalExpPower(double *x, double *par) { return Signal(x, par) + BkgExpPower(x, &par[4]); }
double TotalSqrtLinear(double *x, double *par) { return Signal(x, par) + BkgSqrtLinear(x, &par[4]); }
double TotalPower(double *x, double *par) { return Signal(x, par) + BkgPower(x, &par[4]); }
double TotalLinear(double *x, double *par) { return Signal(x, par) + BkgLinear(x, &par[4]); }

// Start value of the signal yield in the fits.
const double signalStart = 50;

// One fit of a mass histogram as in step 1, returning only R = B_win / B_out. Used for the
// bootstrap resamples. total, background: the functions of one shape; startValues: its start values.
double backgroundRatio(TH1D *hist, double (*total)(double *, double *), double (*background)(double *, double *), int nParameters, const double *startValues, int &status)
{
    TF1 f("f_resample", total, fitMassMin, fitMassMax, nParameters);
    for (int i = 0; i < nParameters; i++) f.SetParameter(i, startValues[i]);
    f.SetParameter(0, signalStart);
    f.FixParameter(3, phiWidth);
    f.SetParLimits(1, 1.010, 1.030);
    f.SetParLimits(2, 0.0005, 0.02);
    if (signalShape == 1) f.FixParameter(2, 0.001); // not used with the template
    TFitResultPtr result = hist->Fit(&f, "WLSRQI0");
    status = result->Status();
    TF1 bkg("bkg_resample", background, fitMassMin, fitMassMax, nParameters - 4);
    for (int i = 0; i < nParameters - 4; i++) bkg.SetParameter(i, f.GetParameter(i + 4));
    double bWin = bkg.Integral(cutMassWindowLow, cutMassWindowHigh, 1e-6);
    double bOut = bkg.Integral(fitMassMin, cutMassWindowLow, 1e-6) + bkg.Integral(cutMassWindowHigh, fitMassMax, 1e-6);
    return bWin / bOut;
}

void step05_yield_2d(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "yield_2d");

    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);

    // Mass bins, pT bins (ptEdges) and y bins (yEdges) are those of cuts.h.
    binWidth = (fitMassMax - fitMassMin) / nMassBins;

    // Signal template of the simulation, if cuts.h asks for it. It is taken from the NOMINAL run, so that
    // the template does not depend on the yields of this run (the MC weights are fitted to them).
    if (signalShape == 1)
    {
        TFile *templateFile = TFile::Open("output/nominal/mc_efficiency/mc_efficiency.root");
        signalTemplate = (TH1D *)templateFile->Get("rc_mass")->Clone("signal_template");
        signalTemplate->SetDirectory(0);
        signalTemplate->Scale(1.0 / signalTemplate->Integral()); // unit sum
        templateFile->Close();
    }

    // ---------------------------------------------------------------------------------
    // Loop over the unlike-sign pairs of the skim
    // ---------------------------------------------------------------------------------
    TFile *skim = TFile::Open("output/" + variation + "/data_skim/skim.root");
    TTree *tree = (TTree *)skim->Get("uls");
    Double_t mass, pt, y, w;
    tree->SetBranchAddress("mass", &mass);
    tree->SetBranchAddress("pair_pt", &pt);
    tree->SetBranchAddress("pair_y", &y);
    tree->SetBranchAddress("w", &w);

    gROOT->cd();
    TH1D *massAll = new TH1D("mass_all", Form(";M_{KK} [GeV/c^{2}];weighted pairs / %.1f MeV/c^{2}", 1000 * binWidth), nMassBins, fitMassMin, fitMassMax);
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

        bool inWindow = mass > cutMassWindowLow && mass < cutMassWindowHigh;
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
    double start[nShapes][7] = {{15, 1.019, 0.004, phiWidth, 50, 1, 5},
                                {50, 1.019, 0.004, phiWidth, 5, 0, 0},
                                {50, 1.019, 0.004, phiWidth, 10, 1, 0},
                                {50, 1.019, 0.004, phiWidth, 1, 5, 0}};
    double R[nShapes], sWinFit[nShapes], sWinFitErr[nShapes];

    FILE *out = fopen(outDir + "yield_2d.txt", "w");
    fprintf(out, "# In-time (pileup-weighted) yields, %s, variation %s; pairs per bin, not corrected for efficiency\n", sampleName, variation.Data());
    fprintf(out, "# mass window %.2f < M < %.2f GeV/c^2; fit range %.6f - %.2f GeV/c^2, %d bins\n", cutMassWindowLow, cutMassWindowHigh, fitMassMin, fitMassMax, nMassBins);
    fprintf(out, "# weighted pairs in the fit range: %.2f\n\n", massAll->Integral());
    fprintf(out, "# Integrated fits: R = B_win / B_out\n");

    gStyle->SetOptStat(0);
    for (int s = 0; s < nShapes; s++)
    {
        TF1 *f = new TF1(Form("f_%s", shapeName[s]), totalFunc[s], fitMassMin, fitMassMax, nPar[s]);
        for (int i = 0; i < nPar[s]; i++) f->SetParameter(i, start[s][i]);
        f->SetParameter(0, signalStart);   // start value of the signal yield
        f->FixParameter(3, phiWidth);      // Gamma: PDG width
        f->SetParLimits(1, 1.010, 1.030);  // mass
        f->SetParLimits(2, 0.0005, 0.02);
        if (signalShape == 1) f->FixParameter(2, 0.001); // not used with the template  // resolution
        // W: weighted likelihood, L: likelihood, S: return the result, R: fit range, Q: quiet, I: bin integral
        TFitResultPtr result = massAll->Fit(f, "WLSRQI0"); // 0: do not draw here

        // Signal and background parts of the fit.
        TF1 *fSignal = new TF1(Form("signal_%s", shapeName[s]), Signal, fitMassMin, fitMassMax, 4);
        for (int i = 0; i < 4; i++) fSignal->SetParameter(i, f->GetParameter(i));
        TF1 *fBkg = new TF1(Form("bkg_%s", shapeName[s]), bkgFunc[s], fitMassMin, fitMassMax, nPar[s] - 4);
        for (int i = 0; i < nPar[s] - 4; i++) fBkg->SetParameter(i, f->GetParameter(i + 4));

        // Integrals in pairs (the functions are per bin, so divide by the bin width).
        double bWin = fBkg->Integral(cutMassWindowLow, cutMassWindowHigh, 1e-6) / binWidth;
        double bOut = (fBkg->Integral(fitMassMin, cutMassWindowLow, 1e-6) + fBkg->Integral(cutMassWindowHigh, fitMassMax, 1e-6)) / binWidth;
        R[s] = bWin / bOut;
        sWinFit[s] = fSignal->Integral(cutMassWindowLow, cutMassWindowHigh, 1e-6) / binWidth;
        if (signalTemplate) // exact for the template
            sWinFit[s] = f->GetParameter(0) * templateFraction(cutMassWindowLow - (f->GetParameter(1) - templateMass), cutMassWindowHigh - (f->GetParameter(1) - templateMass));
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
        c->Print(outDir + Form("mass_fit_%s.pdf", shapeName[s]));
    }

    // Nominal R (the shape chosen in cuts.h) and the spread of R over the four shapes.
    double Rnominal = R[backgroundShape];
    // The sqrt(q) shape (index 1) is left out where cuts.h says so (useSqrtTurnOnShape).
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
    printf("nominal R = %.4f (%s); RMS of R over the %d shapes in use = %.4f\n", Rnominal, shapeName[backgroundShape], nUsed, rmsR);
    fprintf(out, "nominal R = %.4f (%s); RMS of R over the %d shapes in use = %.4f\n", Rnominal, shapeName[backgroundShape], nUsed, rmsR);
    if (!useSqrtTurnOnShape)
        fprintf(out, "sqrtlinear is NOT used for this sample (cuts.h): its sqrt(q) rise at threshold is not expected after the efficiency turn-on, and the fit is worse.\n");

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
        double r = backgroundRatio(resample, totalFunc[backgroundShape], bkgFunc[backgroundShape], nPar[backgroundShape], start[backgroundShape], status);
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
    for (int s = 0; s < nShapes; s++)
    {
        if (s == backgroundShape) continue;
        fprintf(out, "  %-10s R = %.4f is %+.1f sigma_R from the nominal%s\n", shapeName[s], R[s], (R[s] - Rnominal) / sigmaR, (s == 1 && !useSqrtTurnOnShape) ? "   (not used)" : "");
    }

    // ---------------------------------------------------------------------------------
    // Step 3: yields per bin, with the same R everywhere
    // ---------------------------------------------------------------------------------
    TH2D *yield2dNoSub = new TH2D("yield_2d_nosub", ";pair y;pair p_{T} [GeV/c];weighted pairs in the window", nYBins, yEdges, nPtBins, ptEdges);
    TH2D *yield2dSub = new TH2D("yield_2d_sub", ";pair y;pair p_{T} [GeV/c];W_{win} - R W_{out}", nYBins, yEdges, nPtBins, ptEdges);
    TH1D *yieldPtNoSub = new TH1D("proj_pt_nosub", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    TH1D *yieldPtSub = new TH1D("proj_pt_sub", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    TH1D *yieldYNoSub = new TH1D("proj_y_nosub", ";pair y;pairs per bin", nYBins, yEdges);
    TH1D *yieldYSub = new TH1D("proj_y_sub", ";pair y;pairs per bin", nYBins, yEdges);
    // W_out of every bin: with sigma_R it gives the part of the error that is common to all bins (cross-section step)
    TH1D *wOutPt = new TH1D("proj_pt_wout", ";pair p_{T} [GeV/c];W_{out}", nPtBins, ptEdges);
    TH1D *wOutY = new TH1D("proj_y_wout", ";pair y;W_{out}", nYBins, yEdges);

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
        wOutPt->SetBinContent(ip + 1, wOut);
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
        wOutY->SetBinContent(iy + 1, wOut);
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
    fprintf(out, "S_win of the nominal integrated fit, for comparison: %.2f +- %.2f\n", sWinFit[backgroundShape], sWinFitErr[backgroundShape]);
    printf("total                    %6.0f %7.2f +- %5.2f %8.2f %8.2f +- %5.2f  (R fixed: %.2f; RMS(R) * W_out = %.2f)\n", totalN, totalWWin,
           std::sqrt(totalW2Win), totalWOut, totalSub, totalSubErr, totalSubErrFixedR, totalShapeSyst);
    printf("S_win of the nominal integrated fit, for comparison: %.2f +- %.2f\n", sWinFit[backgroundShape], sWinFitErr[backgroundShape]);
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "yield_2d.root", "RECREATE");
    massAll->Write();
    yieldPtNoSub->Write();
    yieldPtSub->Write();
    yieldYNoSub->Write();
    yieldYSub->Write();
    yield2dNoSub->Write();
    yield2dSub->Write();
    for (int s = 0; s < nShapes; s++) TParameter<double>(Form("R_%s", shapeName[s]), R[s]).Write();
    TParameter<double>("R_nominal", Rnominal).Write();
    TParameter<double>("R_rms", rmsR).Write();
    TParameter<double>("R_sigma", sigmaR).Write(); // bootstrap, half of the central 68% interval
    TParameter<double>("R_low", rLow).Write();
    TParameter<double>("R_high", rHigh).Write();
    wOutPt->Write();
    wOutY->Write();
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
    c1->Print(outDir + "yield_2d_proj.pdf");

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
        list2d[pad]->SetMarkerSize(1.6);
        list2d[pad]->Draw("COLZ TEXTE");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        text.DrawLatex(0.10, 0.93, Form("%s, %s", sampleName, title2d[pad]));
    }
    c2->Print(outDir + "yield_2d.pdf");
}
