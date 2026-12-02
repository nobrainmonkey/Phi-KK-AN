// Run from results/coherent/, after step05_yield_2d.C:   root -l -b -q 'step06_yield_1d.C("nominal")'
//
// STEP 6 (cross-check of step 5). In-time (pileup-weighted) yields in 1-D bins of pair pT and of
// pair rapidity, from a mass fit in EVERY bin. Every pair is filled with its pileup weight w.
// The cross section uses the yields of step 5; these are compared with them here and are also
// carried to the end of the chain as an alternative.
//
// Reads
//   output/<variation>/data_skim/skim.root      tree uls (step 4)
//   output/<variation>/yield_2d/yield_2d.root   proj_pt_sub, proj_y_sub (step 5), for the overlay
// Writes, in output/<variation>/yield_1d/
//   fits_1d.pdf/.png   the nominal fit of all pairs and of every bin
//   yield_1d.txt       every fit, and the yields of every bin for the four shapes
//   yield_1d.root      TH1D yield_pt_nosub, yield_pt_fit, yield_y_nosub, yield_y_fit (nominal shape),
//                      yield_pt_fit_<shape>, yield_y_fit_<shape> (the other shapes)
//   yield_1d.pdf       the yields; the projection of the 2-D cells is overlaid
//
// Step 1. Fit the weighted mass spectrum of ALL pairs with  Voigtian + background.
//         Free: signal yield, mass, resolution, background parameters. Gamma fixed to PDG.
// Step 2. Fix the mass, the resolution and the background SHAPE to the values of step 1.
// Step 3. Fit the weighted mass spectrum of every pT bin and every y bin. Only the signal
//         yield and the background normalization are free.
// Step 4. Yield of the bin:
//             with subtraction:     S_win = fitted signal inside the mass window
//             without subtraction:  W_win = sum of w of the pairs inside the window
// Steps 1-4 are repeated for four background shapes; the one chosen by backgroundShape in cuts.h
// is nominal (0: q^a e^{-bq}, q = M - 2 m_K), the RMS over the shapes is the background-shape spread.
//
// Yields are pairs per bin (not divided by the bin width), not corrected for efficiency.
// The track-pT cut is not applied.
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
#include "TROOT.h"
#include "TSystem.h"
#include "TString.h"
#include "Math/MinimizerOptions.h"
#include <cmath>
#include <cstdio>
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

// Backgrounds, as functions of q = M - 2 m_K. par[0] is always the normalization.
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

// Fitted signal inside the mass window, in pairs.
double SignalInWindow(TF1 *f)
{
    TF1 signal("signal_in_window", Signal, fitMassMin, fitMassMax, 4);
    for (int i = 0; i < 4; i++) signal.SetParameter(i, f->GetParameter(i));
    if (signalTemplate) // exact for the template
        return f->GetParameter(0) * templateFraction(cutMassWindowLow - (f->GetParameter(1) - templateMass), cutMassWindowHigh - (f->GetParameter(1) - templateMass));
    return signal.Integral(cutMassWindowLow, cutMassWindowHigh, 1e-6) / binWidth; // the function is per bin
}

// Draw a fitted histogram with the total fit (red), signal (green) and background (blue).
void DrawFit(TH1D *h, TF1 *f, double (*bkgFunc)(double *, double *), TString label, double sWin, double sWinErr)
{
    h->SetMarkerStyle(20);
    h->SetMarkerSize(0.5);
    h->SetLineColor(kBlack);
    h->SetMinimum(0);
    h->Draw("E");
    f->SetLineColor(kRed);
    f->SetNpx(1000);
    f->DrawCopy("SAME");
    TF1 *fSignal = new TF1(Form("signal_%s", h->GetName()), Signal, fitMassMin, fitMassMax, 4);
    for (int i = 0; i < 4; i++) fSignal->SetParameter(i, f->GetParameter(i));
    fSignal->SetLineColor(kGreen + 2);
    fSignal->SetLineStyle(2);
    fSignal->SetNpx(1000);
    fSignal->Draw("SAME");
    TF1 *fBkg = new TF1(Form("bkg_%s", h->GetName()), bkgFunc, fitMassMin, fitMassMax, f->GetNpar() - 4);
    for (int i = 0; i < f->GetNpar() - 4; i++) fBkg->SetParameter(i, f->GetParameter(i + 4));
    fBkg->SetLineColor(kBlue);
    fBkg->SetLineStyle(2);
    fBkg->SetNpx(1000);
    fBkg->Draw("SAME");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.05);
    text.DrawLatex(0.14, 0.93, label);
    text.DrawLatex(0.45, 0.80, Form("S_{win} = %.1f #pm %.1f", sWin, sWinErr));
}

void step06_yield_1d(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "yield_1d");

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
    // Loop over the unlike-sign pairs of the skim: weighted mass spectra and window sums
    // ---------------------------------------------------------------------------------
    TFile *skim = TFile::Open("output/" + variation + "/data_skim/skim.root");
    TTree *tree = (TTree *)skim->Get("uls");
    Double_t mass, pt, y, w;
    tree->SetBranchAddress("mass", &mass);
    tree->SetBranchAddress("pair_pt", &pt);
    tree->SetBranchAddress("pair_y", &y);
    tree->SetBranchAddress("w", &w);

    gROOT->cd();
    const char *massTitle = ";M_{KK} [GeV/c^{2}];weighted pairs";
    TH1D *massAll = new TH1D("mass_all", massTitle, nMassBins, fitMassMin, fitMassMax);
    massAll->Sumw2();
    TH1D *massPt[10], *massY[10];
    for (int k = 0; k < nPtBins; k++)
    {
        massPt[k] = new TH1D(Form("mass_pt%d", k), massTitle, nMassBins, fitMassMin, fitMassMax);
        massPt[k]->Sumw2();
    }
    for (int k = 0; k < nYBins; k++)
    {
        massY[k] = new TH1D(Form("mass_y%d", k), massTitle, nMassBins, fitMassMin, fitMassMax);
        massY[k]->Sumw2();
    }
    // Pairs inside the mass window per bin: raw count, sum of w, sum of w^2.
    double nWinPt[10] = {}, sumWPt[10] = {}, sumW2Pt[10] = {};
    double nWinY[10] = {}, sumWY[10] = {}, sumW2Y[10] = {};

    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        bool inWindow = mass > cutMassWindowLow && mass < cutMassWindowHigh;
        massAll->Fill(mass, w);
        for (int k = 0; k < nPtBins; k++)
        {
            if (pt < ptEdges[k] || pt >= ptEdges[k + 1]) continue;
            massPt[k]->Fill(mass, w);
            if (inWindow)
            {
                nWinPt[k]++;
                sumWPt[k] += w;
                sumW2Pt[k] += w * w;
            }
        }
        for (int k = 0; k < nYBins; k++)
        {
            if (y < yEdges[k] || y >= yEdges[k + 1]) continue;
            massY[k]->Fill(mass, w);
            if (inWindow)
            {
                nWinY[k]++;
                sumWY[k] += w;
                sumW2Y[k] += w * w;
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Fits, for each background shape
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

    // Fitted S_win and its error: [shape][bin], and for all pairs.
    double sAll[nShapes], sAllErr[nShapes];
    double sPt[nShapes][10], sPtErr[nShapes][10];
    double sY[nShapes][10], sYErr[nShapes][10];

    FILE *out = fopen(outDir + "yield_1d.txt", "w");
    fprintf(out, "# In-time (pileup-weighted) yields from a mass fit in every 1-D bin, %s, variation %s\n", sampleName, variation.Data());
    fprintf(out, "# pairs per bin, not corrected for efficiency\n");
    fprintf(out, "# mass window %.2f < M < %.2f GeV/c^2; fit range %.6f - %.2f GeV/c^2, %d bins\n", cutMassWindowLow, cutMassWindowHigh, fitMassMin, fitMassMax, nMassBins);
    fprintf(out, "# bin fits: mass, resolution and background shape fixed to the fit of all pairs\n");

    // Canvas with the nominal fits: all pairs, then the y bins, then the pT bins.
    gStyle->SetOptStat(0);
    int nPads = 1 + nYBins + nPtBins;
    int nColumns = 4;
    int nRows = (nPads + nColumns - 1) / nColumns;
    TCanvas *cFits = new TCanvas("c_fits", "", 320 * nColumns, 300 * nRows);
    cFits->Divide(nColumns, nRows);

    for (int s = 0; s < nShapes; s++)
    {
        TF1 *f = new TF1(Form("f_%s", shapeName[s]), totalFunc[s], fitMassMin, fitMassMax, nPar[s]);
        for (int i = 0; i < nPar[s]; i++) f->SetParameter(i, start[s][i]);
        f->SetParameter(0, 50); // start value of the signal yield
        f->FixParameter(3, phiWidth);     // Gamma: PDG width
        f->SetParLimits(1, 1.010, 1.030); // mass
        f->SetParLimits(2, 0.0005, 0.02);
        if (signalShape == 1) f->FixParameter(2, 0.001); // not used with the template // resolution

        // Step 1: all pairs. W: weighted likelihood, L: likelihood, S: return the result,
        // R: fit range, Q: quiet, I: integral of the function over each bin.
        // 0: do not draw (the fits are drawn by DrawFit below).
        TFitResultPtr resultAll = massAll->Fit(f, "WLSRQI0");
        sAll[s] = SignalInWindow(f);
        sAllErr[s] = f->GetParError(0) * sAll[s] / f->GetParameter(0);
        printf("\n[%s] all pairs: status %d, chi2/ndf %.1f/%d, M = %.2f MeV, sigma = %.2f MeV, S_win = %.1f +- %.1f\n", shapeName[s],
               resultAll->Status(), resultAll->Chi2(), resultAll->Ndf(), 1000 * f->GetParameter(1), 1000 * f->GetParameter(2), sAll[s], sAllErr[s]);
        fprintf(out, "\n# [%s] %s\n", shapeName[s], shapeLabel[s]);
        fprintf(out, "all pairs: status %d, chi2/ndf %.1f/%d, M = %.2f MeV, sigma = %.2f MeV, S_win = %.2f +- %.2f\n", resultAll->Status(),
                resultAll->Chi2(), resultAll->Ndf(), 1000 * f->GetParameter(1), 1000 * f->GetParameter(2), sAll[s], sAllErr[s]);
        if (s == backgroundShape)
        {
            cFits->cd(1);
            gPad->SetTopMargin(0.10);
            DrawFit(massAll, f, bkgFunc[s], Form("%s, all pairs", sampleName), sAll[s], sAllErr[s]);
        }

        // Step 2: fix the mass, the resolution and the background shape.
        // Free in the bins: par[0] (signal yield) and par[4] (background normalization).
        f->FixParameter(1, f->GetParameter(1));
        f->FixParameter(2, f->GetParameter(2));
        for (int i = 5; i < nPar[s]; i++) f->FixParameter(i, f->GetParameter(i));
        double signalAll = f->GetParameter(0), bkgNormAll = f->GetParameter(4);
        double weightedAll = massAll->Integral();

        // Step 3: rapidity bins.
        fprintf(out, "%-24s %6s %16s %18s %10s %6s\n", "bin", "N_win", "W_win", "S_win (fit)", "chi2/ndf", "status");
        for (int k = 0; k < nYBins; k++)
        {
            // Start from the all-pairs values scaled to the size of the bin.
            double fraction = massY[k]->Integral() / weightedAll;
            f->SetParameter(0, signalAll * fraction);
            f->SetParameter(4, bkgNormAll * fraction);
            TFitResultPtr result = massY[k]->Fit(f, "WLSRQI0");
            sY[s][k] = SignalInWindow(f);
            sYErr[s][k] = f->GetParError(0) * sY[s][k] / f->GetParameter(0);
            fprintf(out, "y  %5.2f to %5.2f        %6.0f %7.2f +- %5.2f %8.2f +- %5.2f %6.1f/%-3d %6d\n", yEdges[k], yEdges[k + 1], nWinY[k], sumWY[k],
                    std::sqrt(sumW2Y[k]), sY[s][k], sYErr[s][k], result->Chi2(), result->Ndf(), result->Status());
            if (s == backgroundShape)
            {
                cFits->cd(2 + k);
                gPad->SetTopMargin(0.10);
                DrawFit(massY[k], f, bkgFunc[s], Form("%.2f #leq y < %.2f", yEdges[k], yEdges[k + 1]), sY[s][k], sYErr[s][k]);
            }
        }

        // Step 3: pT bins.
        for (int k = 0; k < nPtBins; k++)
        {
            double fraction = massPt[k]->Integral() / weightedAll;
            f->SetParameter(0, signalAll * fraction);
            f->SetParameter(4, bkgNormAll * fraction);
            TFitResultPtr result = massPt[k]->Fit(f, "WLSRQI0");
            sPt[s][k] = SignalInWindow(f);
            sPtErr[s][k] = f->GetParError(0) * sPt[s][k] / f->GetParameter(0);
            fprintf(out, "pT %5.3f-%5.3f GeV/c    %6.0f %7.2f +- %5.2f %8.2f +- %5.2f %6.1f/%-3d %6d\n", ptEdges[k], ptEdges[k + 1], nWinPt[k], sumWPt[k],
                    std::sqrt(sumW2Pt[k]), sPt[s][k], sPtErr[s][k], result->Chi2(), result->Ndf(), result->Status());
            if (s == backgroundShape)
            {
                cFits->cd(2 + nYBins + k);
                gPad->SetTopMargin(0.10);
                DrawFit(massPt[k], f, bkgFunc[s], Form("%.3f #leq p_{T} < %.3f GeV/c", ptEdges[k], ptEdges[k + 1]), sPt[s][k], sPtErr[s][k]);
            }
        }
    }
    cFits->Print(outDir + "fits_1d.pdf");
    cFits->Print(outDir + "fits_1d.png");

    // ---------------------------------------------------------------------------------
    // Projection of the 2-D cells (step 5), if it exists, for the comparison
    // ---------------------------------------------------------------------------------
    TH1D *projPt = nullptr, *projY = nullptr;
    TString file2dName = "output/" + variation + "/yield_2d/yield_2d.root";
    if (!gSystem->AccessPathName(file2dName)) // AccessPathName returns false if the file exists
    {
        TFile *file2d = TFile::Open(file2dName);
        projPt = (TH1D *)file2d->Get("proj_pt_sub");
        projY = (TH1D *)file2d->Get("proj_y_sub");
    }

    // ---------------------------------------------------------------------------------
    // Step 4: yields per bin, nominal shape, with the spread over the shapes
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *yieldPtNoSub = new TH1D("yield_pt_nosub", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    TH1D *yieldYNoSub = new TH1D("yield_y_nosub", ";pair y;pairs per bin", nYBins, yEdges);
    TH1D *yieldPtFit[nShapes], *yieldYFit[nShapes];
    for (int s = 0; s < nShapes; s++)
    {
        // The nominal shape gets the short name.
        TString suffix = s == backgroundShape ? "" : Form("_%s", shapeName[s]);
        yieldPtFit[s] = new TH1D("yield_pt_fit" + suffix, ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
        yieldYFit[s] = new TH1D("yield_y_fit" + suffix, ";pair y;pairs per bin", nYBins, yEdges);
    }

    printf("\n%-24s %6s %16s %18s %8s %18s\n", "bin", "N_win", "W_win (no sub)", "S_win (fit)", "RMS", "2-D projection");
    fprintf(out, "\n# Summary, nominal shape (%s); RMS = spread of S_win over the four shapes;\n", shapeName[backgroundShape]);
    fprintf(out, "# last column: projection of the 2-D cells, W_win - R W_out (step 5)\n");
    fprintf(out, "%-24s %6s %16s %18s %8s %18s\n", "bin", "N_win", "W_win (no sub)", "S_win (fit)", "RMS", "2-D projection");
    double sumFitY = 0, sumFitPt = 0;
    for (int axis = 0; axis < 2; axis++) // 0 = rapidity bins, 1 = pT bins
    {
        int nBins = axis == 0 ? nYBins : nPtBins;
        for (int k = 0; k < nBins; k++)
        {
            double n = axis == 0 ? nWinY[k] : nWinPt[k];
            double wWin = axis == 0 ? sumWY[k] : sumWPt[k];
            double wWinErr = std::sqrt(axis == 0 ? sumW2Y[k] : sumW2Pt[k]);

            // Mean and RMS of the fitted yield over the four shapes.
            double mean = 0, rms = 0;
            for (int s = 0; s < nShapes; s++) mean += (axis == 0 ? sY[s][k] : sPt[s][k]) / nShapes;
            for (int s = 0; s < nShapes; s++) rms += std::pow((axis == 0 ? sY[s][k] : sPt[s][k]) - mean, 2) / nShapes;
            rms = std::sqrt(rms);

            double fit = axis == 0 ? sY[backgroundShape][k] : sPt[backgroundShape][k];
            double fitErr = axis == 0 ? sYErr[backgroundShape][k] : sPtErr[backgroundShape][k];
            if (axis == 0) sumFitY += fit;
            if (axis == 1) sumFitPt += fit;

            TH1D *proj = axis == 0 ? projY : projPt;
            TString projText = proj ? Form("%8.2f +- %5.2f", proj->GetBinContent(k + 1), proj->GetBinError(k + 1)) : "       (not run)";
            TString binText = axis == 0 ? Form("y  %5.2f to %5.2f", yEdges[k], yEdges[k + 1]) : Form("pT %5.3f-%5.3f GeV/c", ptEdges[k], ptEdges[k + 1]);
            printf("%-24s %6.0f %7.2f +- %5.2f %8.2f +- %5.2f %8.2f %s\n", binText.Data(), n, wWin, wWinErr, fit, fitErr, rms, projText.Data());
            fprintf(out, "%-24s %6.0f %7.2f +- %5.2f %8.2f +- %5.2f %8.2f %s\n", binText.Data(), n, wWin, wWinErr, fit, fitErr, rms, projText.Data());

            // Histograms.
            if (axis == 0)
            {
                yieldYNoSub->SetBinContent(k + 1, wWin);
                yieldYNoSub->SetBinError(k + 1, wWinErr);
                for (int s = 0; s < nShapes; s++)
                {
                    yieldYFit[s]->SetBinContent(k + 1, sY[s][k]);
                    yieldYFit[s]->SetBinError(k + 1, sYErr[s][k]);
                }
            }
            else
            {
                yieldPtNoSub->SetBinContent(k + 1, wWin);
                yieldPtNoSub->SetBinError(k + 1, wWinErr);
                for (int s = 0; s < nShapes; s++)
                {
                    yieldPtFit[s]->SetBinContent(k + 1, sPt[s][k]);
                    yieldPtFit[s]->SetBinError(k + 1, sPtErr[s][k]);
                }
            }
        }
    }
    printf("sum of the bin fits: y bins %.2f, pT bins %.2f; fit of all pairs %.2f +- %.2f\n", sumFitY, sumFitPt, sAll[backgroundShape], sAllErr[backgroundShape]);
    fprintf(out, "\nsum of the bin fits: y bins %.2f, pT bins %.2f; fit of all pairs %.2f +- %.2f\n", sumFitY, sumFitPt, sAll[backgroundShape], sAllErr[backgroundShape]);
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "yield_1d.root", "RECREATE");
    massAll->Write();
    for (int k = 0; k < nYBins; k++) massY[k]->Write();
    for (int k = 0; k < nPtBins; k++) massPt[k]->Write();
    yieldPtNoSub->Write();
    yieldYNoSub->Write();
    for (int s = 0; s < nShapes; s++)
    {
        yieldPtFit[s]->Write();
        yieldYFit[s]->Write();
    }
    outFile->Close();

    // ---------------------------------------------------------------------------------
    // Plot: yields without subtraction (open), from the bin fits (red), and the 2-D projection (blue)
    // ---------------------------------------------------------------------------------
    TCanvas *cYield = new TCanvas("c_yield", "", 1300, 550);
    cYield->Divide(2, 1);
    TH1D *noSubList[2] = {yieldPtNoSub, yieldYNoSub};
    TH1D *fitList[2] = {yieldPtFit[backgroundShape], yieldYFit[backgroundShape]};
    TH1D *projList[2] = {projPt, projY};
    for (int pad = 0; pad < 2; pad++)
    {
        cYield->cd(pad + 1);
        gPad->SetTopMargin(0.10);
        noSubList[pad]->SetMinimum(0);
        noSubList[pad]->SetMaximum(1.7 * noSubList[pad]->GetMaximum());
        noSubList[pad]->SetMarkerStyle(24);
        noSubList[pad]->SetLineColor(kBlack);
        noSubList[pad]->Draw("E1");
        fitList[pad]->SetMarkerStyle(20);
        fitList[pad]->SetMarkerColor(kRed + 1);
        fitList[pad]->SetLineColor(kRed + 1);
        fitList[pad]->Draw("E1 SAME");
        TLegend *legend = new TLegend(0.14, 0.70, 0.80, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(noSubList[pad], "W_{win}, no subtraction", "lp");
        legend->AddEntry(fitList[pad], "S_{win}, mass fit in every bin", "lp");
        if (projList[pad])
        {
            projList[pad]->SetMarkerStyle(25);
            projList[pad]->SetMarkerColor(kBlue + 1);
            projList[pad]->SetLineColor(kBlue + 1);
            projList[pad]->Draw("E1 SAME");
            legend->AddEntry(projList[pad], "projection of the 2-D cells, W_{win} - R W_{out}", "lp");
        }
        legend->Draw();
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        text.DrawLatex(0.10, 0.93, Form("%s, pileup-weighted, not efficiency corrected", sampleName));
    }
    cYield->Print(outDir + "yield_1d.pdf");
}
