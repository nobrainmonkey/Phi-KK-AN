// Run from plots/yields/:   root -l -b -q 'yield_figures.C("coherent")'     and   'yield_figures.C("incoherent")'
//
// FIGURES OF THE YIELD EXTRACTION for the analysis note, in the note style. The numbers are those of
// steps 5 and 6 of the chain (results/<sample>/step05_yield_2d.C, step06_yield_1d.C); this macro only
// draws them. The chain saves the histograms but not the fitted functions, so the fits are repeated here
// on the saved histograms with the same model and the same fit options, and the macro prints a check that
// they give the saved numbers (R of every shape, sigma_R of the bootstrap).
//
// All pairs carry their pileup weight w. Mass window 1.00 < M < 1.04 GeV/c^2; fit range 2 m_K to 1.2 GeV/c^2.
//   model       Voigtian (Gamma = PDG) + background(q), q = M - 2 m_K
//   backgrounds q^a e^{-bq} (nominal),  sqrt(q)(1 + aq),  q^a,  B0 (1 + aq)
//   R           background inside the window / background outside it (inside the fit range)
//   yield       S = W_win - R W_out      (W = sum of w inside / outside the window)
//
// Writes, in this folder (<s> = sample):
//   yield_mass_fit_<s>.pdf       mass spectrum of all selected pairs with the nominal fit, its signal and background part
//   yield_mass_shapes_<s>.pdf    the same spectrum, zoomed on the background, with the background of the four shapes
//   yield_mass_ls_<s>.pdf        the unlike-sign and the like-sign mass spectrum (both pileup weighted): no like-sign subtraction is made
//   yield_bootstrap_R_<s>.pdf    R of the 1000 bootstrap resamples, its central 68% interval, R of the other shapes
//   yield_bootstrap_S_<s>.pdf    the yield S = W_win - R W_out of the same resamples (every resample with its own R and its own sums)
//   yield_cells_<s>.pdf          S in the (y, pT) cells
//   yield_pt_<s>.pdf, yield_y_<s>.pdf     pairs per bin: W_win, S (sideband, nominal), S_win of the 1-D bin fits
//   yield_binfit_<s>_pt<k>.pdf, yield_binfit_<s>_y<k>.pdf   the 1-D fit of every bin (mass, resolution, shape fixed)
//   yield_template_fit_<s>.pdf   the fit with the reconstructed mass distribution of the simulation in place of the Voigtian
//   yield_bootstrap_values_<s>.txt   R, W_win and W_out of every resample (made once; delete the file to redo the 1000 fits)
//   yield_figures_<s>.txt        the numbers on the plots and the checks against the chain
//
// Reads   ../../results/<s>/output/nominal/yield_2d/yield_2d.root   mass_all, R_<shape>, R_sigma, R_low, R_high, yield_2d_sub, proj_*
//         ../../results/<s>/output/nominal/yield_2d/yield_2d.txt    number of accepted resamples
//         ../../results/<s>/output/nominal/yield_1d/yield_1d.root   mass_pt<k>, mass_y<k>, yield_pt_fit, yield_y_fit
//         ../../results/<s>/output/nominal/data_skim/skim.root      trees uls, ls: mass, w (for the bootstrap and the like-sign spectrum)
//         ../../results/<s>/output/nominal/mc_efficiency/mc_efficiency.root   rc_mass (the signal template)
#include "../NoteStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TMath.h"
#include "TSystem.h"
#include "Math/MinimizerOptions.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------------------
// The fit model, copied from results/<sample>/step05_yield_2d.C
// ---------------------------------------------------------------------------------------
const double kaonMass = 0.493677;       // GeV/c^2
const double phiWidth = 0.004249;       // GeV/c^2, PDG
const double fitMassMin = 2 * kaonMass; // GeV/c^2
const double fitMassMax = 1.2;          // GeV/c^2
const double windowLow = 1.00, windowHigh = 1.04; // GeV/c^2
double binWidth = 0;                    // GeV/c^2, set in the macro

TH1D *signalTemplate = 0;             // reconstructed mass of the simulation, unit sum; used when not 0
const double templateMass = 1.019461; // GeV/c^2, phi mass of the simulation

// Fraction of the template between two masses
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
// par: 0 signal yield, 1 mass, 2 resolution, 3 Gamma. Pairs per mass bin.
double Signal(double *x, double *par)
{
    if (signalTemplate)
    {
        double shift = par[1] - templateMass;
        int k = int((x[0] - fitMassMin) / binWidth);
        double low = fitMassMin + k * binWidth;
        return par[0] * templateFraction(low - shift, low + binWidth - shift);
    }
    return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}
double BkgExpPower(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
double BkgSqrtLinear(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::sqrt(q) * (1 + par[1] * q) : 0;
}
double BkgPower(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * std::pow(q, par[1]) : 0;
}
double BkgLinear(double *x, double *par)
{
    double q = x[0] - 2 * kaonMass;
    return q > 0 ? par[0] * (1 + par[1] * q) : 0;
}
double TotalExpPower(double *x, double *par) { return Signal(x, par) + BkgExpPower(x, &par[4]); }
double TotalSqrtLinear(double *x, double *par) { return Signal(x, par) + BkgSqrtLinear(x, &par[4]); }
double TotalPower(double *x, double *par) { return Signal(x, par) + BkgPower(x, &par[4]); }
double TotalLinear(double *x, double *par) { return Signal(x, par) + BkgLinear(x, &par[4]); }

const int nShapes = 4;
const char *shapeName[nShapes] = {"exppower", "sqrtlinear", "power", "linear"};
const char *shapeLabel[nShapes] = {"q^{a} e^{#minus bq}", "#sqrt{q} (1 + aq)", "q^{a}", "B_{0} (1 + aq)"};
double (*totalFunc[nShapes])(double *, double *) = {TotalExpPower, TotalSqrtLinear, TotalPower, TotalLinear};
double (*bkgFunc[nShapes])(double *, double *) = {BkgExpPower, BkgSqrtLinear, BkgPower, BkgLinear};
const int nPar[nShapes] = {7, 6, 6, 6};
const double startValues[nShapes][7] = {{15, 1.019, 0.004, phiWidth, 50, 1, 5}, {50, 1.019, 0.004, phiWidth, 5, 0, 0}, {50, 1.019, 0.004, phiWidth, 10, 1, 0}, {50, 1.019, 0.004, phiWidth, 1, 5, 0}};

// The fit of all pairs with one shape, as in step 5. Returns the fitted function.
TF1 *fitAllPairs(TH1D *hist, int shape, TString name, double signalStart = 50.)
{
    TF1 *f = new TF1(name, totalFunc[shape], fitMassMin, fitMassMax, nPar[shape]);
    for (int i = 0; i < nPar[shape]; i++) f->SetParameter(i, startValues[shape][i]);
    f->SetParameter(0, signalStart);
    f->FixParameter(3, phiWidth);
    f->SetParLimits(1, 1.010, 1.030);
    f->SetParLimits(2, 0.0005, 0.02);
    if (signalTemplate) f->FixParameter(2, 0.001); // not used with the template
    hist->Fit(f, "WLSRQI0");
    return f;
}
// R = background inside the window / background outside it, for a fitted total function
double backgroundRatio(TF1 *f, int shape)
{
    TF1 bkg("bkg_ratio", bkgFunc[shape], fitMassMin, fitMassMax, nPar[shape] - 4);
    for (int i = 0; i < nPar[shape] - 4; i++) bkg.SetParameter(i, f->GetParameter(i + 4));
    double inside = bkg.Integral(windowLow, windowHigh, 1e-6);
    double outside = bkg.Integral(fitMassMin, windowLow, 1e-6) + bkg.Integral(windowHigh, fitMassMax, 1e-6);
    return inside / outside;
}

void yield_figures(TString sample = "coherent")
{
    setNoteStyle();
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    bool coherent = sample == "coherent";
    const double signalStart = coherent ? 50. : 200.; // steps 5 and 6, including every bootstrap fit
    TString sampleTitle = coherent ? "Coherent" : "Incoherent";
    TString sampleLine = sampleTitle + " #phi #rightarrow K^{+}K^{-} candidates";
    TString weightLine = "pileup-weighted ULS pairs";
    TString chain = "../../results/" + sample + "/output/nominal/";
    FILE *out = fopen("yield_figures_" + sample + ".txt", "w");

    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *file2d = TFile::Open(chain + "yield_2d/yield_2d.root");
    TH1D *massAll = (TH1D *)file2d->Get("mass_all");
    TH2D *cells = (TH2D *)file2d->Get("yield_2d_sub");
    TH1D *projSub[2] = {(TH1D *)file2d->Get("proj_pt_sub"), (TH1D *)file2d->Get("proj_y_sub")};
    TH1D *projNoSub[2] = {(TH1D *)file2d->Get("proj_pt_nosub"), (TH1D *)file2d->Get("proj_y_nosub")};
    massAll->SetDirectory(0);
    cells->SetDirectory(0);
    for (int k = 0; k < 2; k++)
    {
        projSub[k]->SetDirectory(0);
        projNoSub[k]->SetDirectory(0);
    }
    double savedR[nShapes];
    for (int s = 0; s < nShapes; s++) savedR[s] = ((TParameter<double> *)file2d->Get(Form("R_%s", shapeName[s])))->GetVal();
    double sigmaR = ((TParameter<double> *)file2d->Get("R_sigma"))->GetVal();
    double rLow = ((TParameter<double> *)file2d->Get("R_low"))->GetVal();
    double rHigh = ((TParameter<double> *)file2d->Get("R_high"))->GetVal();
    file2d->Close();

    TFile *file1d = TFile::Open(chain + "yield_1d/yield_1d.root");
    TH1D *fitYield[2] = {(TH1D *)file1d->Get("yield_pt_fit"), (TH1D *)file1d->Get("yield_y_fit")};
    fitYield[0]->SetDirectory(0);
    fitYield[1]->SetDirectory(0);
    const int nPtBins = fitYield[0]->GetNbinsX(), nYBins = fitYield[1]->GetNbinsX();
    TH1D *massPt[20], *massY[20];
    for (int k = 0; k < nPtBins; k++)
    {
        massPt[k] = (TH1D *)file1d->Get(Form("mass_pt%d", k));
        massPt[k]->SetDirectory(0);
    }
    for (int k = 0; k < nYBins; k++)
    {
        massY[k] = (TH1D *)file1d->Get(Form("mass_y%d", k));
        massY[k]->SetDirectory(0);
    }
    file1d->Close();
    gROOT->cd();

    const int nMassBins = massAll->GetNbinsX();
    binWidth = (fitMassMax - fitMassMin) / nMassBins;
    TString massAxisTitle = Form("Weighted pairs / %.1f MeV/c^{2}", 1000 * binWidth);
    const bool useSqrtShape = !coherent; // the sqrt(q) shape is not used for the coherent sample (cuts.h)

    // ---------------------------------------------------------------------------------
    // The fits of all pairs with the four shapes; check of R against the chain
    // ---------------------------------------------------------------------------------
    TF1 *fit[nShapes], *background[nShapes];
    double R[nShapes], chi2[nShapes];
    int ndf[nShapes];
    fprintf(out, "# %s: fits of all pairs repeated on the saved histogram; R against the value saved by step 5\n", sample.Data());
    for (int s = 0; s < nShapes; s++)
    {
        fit[s] = fitAllPairs(massAll, s, Form("fit_%s", shapeName[s]), signalStart);
        background[s] = new TF1(Form("bkg_%s", shapeName[s]), bkgFunc[s], fitMassMin, fitMassMax, nPar[s] - 4);
        for (int i = 0; i < nPar[s] - 4; i++) background[s]->SetParameter(i, fit[s]->GetParameter(i + 4));
        R[s] = backgroundRatio(fit[s], s);
        chi2[s] = fit[s]->GetChisquare();
        ndf[s] = fit[s]->GetNDF();
        fprintf(out, "%-10s R = %.4f (saved %.4f), chi2/ndf = %.1f/%d, M = %.2f MeV, sigma = %.2f MeV\n", shapeName[s], R[s], savedR[s], chi2[s], ndf[s], 1000 * fit[s]->GetParameter(1),
                1000 * fit[s]->GetParameter(2));
        if (std::abs(R[s] - savedR[s]) > 2e-4) printf("yield_figures.C: WARNING, R of %s is %.4f here and %.4f in the chain\n", shapeName[s], R[s], savedR[s]);
    }

    // The uncertainty of R that linear propagation of the fit covariance would give (NOT used: the bootstrap is).
    // R depends on the shape parameters a and b of the nominal background (parameters 5 and 6), not on its normalisation.
    {
        TF1 *f = new TF1("fit_covariance", totalFunc[0], fitMassMin, fitMassMax, nPar[0]);
        for (int i = 0; i < nPar[0]; i++) f->SetParameter(i, startValues[0][i]);
        f->SetParameter(0, signalStart);
        f->FixParameter(3, phiWidth);
        f->SetParLimits(1, 1.010, 1.030);
        f->SetParLimits(2, 0.0005, 0.02);
        TFitResultPtr result = massAll->Fit(f, "WLSRQI0");
        double gradient[2];
        for (int k = 0; k < 2; k++)
        {
            int index = 5 + k;
            double value = f->GetParameter(index), step = 1e-3 * std::max(std::abs(value), 0.1);
            f->SetParameter(index, value + step);
            double up = backgroundRatio(f, 0);
            f->SetParameter(index, value - step);
            double down = backgroundRatio(f, 0);
            f->SetParameter(index, value);
            gradient[k] = (up - down) / (2 * step);
        }
        double variance = 0;
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++) variance += gradient[i] * gradient[j] * result->CovMatrix(5 + i, 5 + j);
        fprintf(out, "R with the error from linear propagation of the fit covariance (not used): %.4f +- %.4f; bootstrap: +- %.4f\n", backgroundRatio(f, 0), std::sqrt(std::max(0.0, variance)),
                sigmaR);
        fprintf(out, "   shape parameters of the nominal background: a = %.2f +- %.2f, b = %.2f +- %.2f, correlation %.3f\n", f->GetParameter(5), f->GetParError(5), f->GetParameter(6),
                f->GetParError(6), result->Correlation(5, 6));
    }

    // yield_mass_fit_<s>.pdf
    {
        TCanvas *c = noteCanvas("c_mass_fit");
        double top = 1.55 * (massAll->GetMaximum() + massAll->GetBinError(massAll->GetMaximumBin()));
        noteFrame(c, fitMassMin, 0, fitMassMax, top, "M_{KK} [GeV/c^{2}]", massAxisTitle);
        TF1 *signal = new TF1("signal_nominal", Signal, fitMassMin, fitMassMax, 4);
        for (int i = 0; i < 4; i++) signal->SetParameter(i, fit[0]->GetParameter(i));
        noteFunction(fit[0], 1, 1);
        noteFunction(signal, 2, 2);
        noteFunction(background[0], 3, 7);
        noteHist(massAll, 0, true);
        if (!coherent) massAll->SetMarkerSize(0.9); // 140 bins
        background[0]->DrawCopy("SAME");
        signal->Draw("SAME");
        fit[0]->DrawCopy("SAME");
        massAll->Draw("E1 SAME");
        noteCutLine(windowLow, 0, 0.60 * top);
        noteCutLine(windowHigh, 0, 0.60 * top);
        double y = noteLabel(sampleLine, weightLine);
        TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 4, 0.93, 0.925);
        legend->AddEntry(massAll, "data", "lep");
        legend->AddEntry(fit[0], "Voigtian + q^{a} e^{#minus bq}", "l");
        legend->AddEntry(signal, "signal", "l");
        legend->AddEntry(background[0], "background", "l");
        legend->Draw();
        noteText(0.90, 0.925 - 0.051 * 4 - 0.02, Form("#chi^{2}/ndf = %.1f/%d", chi2[0], ndf[0]), 33, noteLegendSize);
        noteText(0.90, 0.925 - 0.051 * 5 - 0.02, Form("R = %.3f #pm %.3f", savedR[0], sigmaR), 33, noteLegendSize);
        c->Print("yield_mass_fit_" + sample + ".pdf");
    }

    // yield_mass_shapes_<s>.pdf: zoom on the background
    {
        TCanvas *c = noteCanvas("c_mass_shapes");
        double outsideMax = 0;
        for (int b = 1; b <= nMassBins; b++)
        {
            double centre = massAll->GetBinCenter(b);
            if (centre > windowLow && centre < windowHigh) continue;
            outsideMax = std::max(outsideMax, massAll->GetBinContent(b) + massAll->GetBinError(b));
        }
        double top = 2.3 * outsideMax;
        noteFrame(c, fitMassMin, 0, fitMassMax, top, "M_{KK} [GeV/c^{2}]", massAxisTitle);
        // only the pairs outside the mass window are drawn: they are what constrains the background
        TH1D *data = (TH1D *)massAll->Clone("mass_zoom");
        for (int b = 1; b <= nMassBins; b++)
        {
            double centre = data->GetBinCenter(b);
            if (centre > windowLow && centre < windowHigh)
            {
                data->SetBinContent(b, -1e9); // off scale: not drawn
                data->SetBinError(b, 0);
            }
        }
        noteHist(data, 0, true);
        if (!coherent) data->SetMarkerSize(0.9); // 140 bins
        TBox *windowBox = new TBox(windowLow, 0, windowHigh, 0.62 * top);
        windowBox->SetFillColorAlpha(noteColor(5), 0.20);
        windowBox->SetLineWidth(0);
        windowBox->Draw();
        TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 6, 0.93, 0.925);
        legend->AddEntry(data, "data outside the window", "lep");
        legend->AddEntry(windowBox, "mass window", "f");
        for (int s = 0; s < nShapes; s++)
        {
            int color = s == 0 ? 1 : (s == 1 ? 4 : (s == 2 ? 2 : 3)); // nominal red; sqrt(q) orange, q^a blue, linear green
            noteFunction(background[s], color, s == 0 ? 1 : noteLineStyle(s));
            background[s]->Draw("SAME");
            TString entry = Form("%s,  R = %.3f", shapeLabel[s], savedR[s]);
            if (s == 0) entry += " (nominal)";
            if (s == 1 && !useSqrtShape) entry += " (not used)";
            legend->AddEntry(background[s], entry, "l");
        }
        data->Draw("E1 SAME");
        noteLabel(sampleTitle + " #phi candidates", weightLine, "background of the four fits");
        c->RedrawAxis();
        legend->Draw();
        c->Print("yield_mass_shapes_" + sample + ".pdf");
    }

    // yield_mass_ls_<s>.pdf: unlike-sign and like-sign pairs, both with their pileup weight. No like-sign
    // subtraction is made in the analysis; this shows how many like-sign pairs there are.
    {
        TFile *skim = TFile::Open(chain + "data_skim/skim.root");
        TH1D *massSign[2];
        double nWindowSign[2] = {0, 0}, sumWindowSign[2] = {0, 0}, nAllSign[2] = {0, 0};
        const char *treeName[2] = {"uls", "ls"};
        int lsBins = coherent ? nMassBins : nMassBins / 2; // incoherent: 3 MeV bins, the like-sign pairs are few
        for (int k = 0; k < 2; k++)
        {
            gROOT->cd();
            massSign[k] = new TH1D(Form("mass_sign_%d", k), "", lsBins, fitMassMin, fitMassMax);
            massSign[k]->Sumw2();
            TTree *tree = (TTree *)skim->Get(treeName[k]);
            Double_t mass, w;
            tree->SetBranchAddress("mass", &mass);
            tree->SetBranchAddress("w", &w);
            for (Long64_t i = 0; i < tree->GetEntries(); i++)
            {
                tree->GetEntry(i);
                massSign[k]->Fill(mass, w);
                nAllSign[k]++;
                if (mass > windowLow && mass < windowHigh)
                {
                    nWindowSign[k]++;
                    sumWindowSign[k] += w;
                }
            }
        }
        skim->Close();
        gROOT->cd();
        fprintf(out, "like-sign pairs: fit range %.0f (unlike-sign %.0f); mass window %.0f (unlike-sign %.0f), sum of weights %.2f (unlike-sign %.2f): %.1f%% of the unlike-sign pairs in the window\n",
                nAllSign[1], nAllSign[0], nWindowSign[1], nWindowSign[0], sumWindowSign[1], sumWindowSign[0], 100 * nWindowSign[1] / nWindowSign[0]);
        TCanvas *c = noteCanvas("c_mass_ls");
        double top = 1.55 * (massSign[0]->GetMaximum() + massSign[0]->GetBinError(massSign[0]->GetMaximumBin()));
        noteFrame(c, fitMassMin, 0, fitMassMax, top, "M_{KK} [GeV/c^{2}]", Form("Weighted pairs / %.1f MeV/c^{2}", 1000 * (fitMassMax - fitMassMin) / lsBins));
        noteHist(massSign[0], 0, true);
        noteHist(massSign[1], 2, true);
        massSign[1]->SetMarkerStyle(24);
        if (!coherent)
        {
            massSign[0]->SetMarkerSize(1.0);
            massSign[1]->SetMarkerSize(1.0);
        }
        massSign[0]->Draw("E1 SAME");
        // like-sign: only the bins with pairs, so that empty bins do not draw a row of markers at zero
        TGraphErrors *likeSign = new TGraphErrors();
        for (int b = 1; b <= lsBins; b++)
        {
            if (massSign[1]->GetBinContent(b) <= 0) continue;
            int point = likeSign->GetN();
            likeSign->SetPoint(point, massSign[1]->GetBinCenter(b), massSign[1]->GetBinContent(b));
            likeSign->SetPointError(point, 0.5 * massSign[1]->GetBinWidth(b), massSign[1]->GetBinError(b));
        }
        noteGraph(likeSign, 2);
        likeSign->SetMarkerStyle(24);
        if (!coherent) likeSign->SetMarkerSize(1.0);
        likeSign->Draw("PZ SAME");
        noteCutLine(windowLow, 0, 0.60 * top);
        noteCutLine(windowHigh, 0, 0.60 * top);
        noteLabel(sampleTitle + " #phi candidates", "pileup-weighted pairs");
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(massSign[0], Form("unlike sign, %.0f in the window", nWindowSign[0]), "lep");
        legend->AddEntry(likeSign, Form("like sign, %.0f in the window", nWindowSign[1]), "lep");
        legend->Draw();
        c->Print("yield_mass_ls_" + sample + ".pdf");
    }

    // ---------------------------------------------------------------------------------
    // Bootstrap of R, exactly as step 5 (same seed, same order): every pair enters a resample a
    // Poisson(1) number of times, the nominal fit is repeated. The R values are kept in a text file.
    // ---------------------------------------------------------------------------------
    std::vector<double> rBootstrap, sBootstrap; // R, and the yield S = W_win - R W_out of the same resample
    TString bootstrapFile = "yield_bootstrap_values_" + sample + ".txt";
    if (gSystem->AccessPathName(bootstrapFile)) // true: the file does not exist
    {
        TFile *skim = TFile::Open(chain + "data_skim/skim.root");
        TTree *tree = (TTree *)skim->Get("uls");
        Double_t mass, w;
        tree->SetBranchAddress("mass", &mass);
        tree->SetBranchAddress("w", &w);
        std::vector<double> pairMass, pairWeight;
        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);
            pairMass.push_back(mass);
            pairWeight.push_back(w);
        }
        skim->Close();
        gROOT->cd();
        TRandom3 random(20261201);
        TH1D *resample = (TH1D *)massAll->Clone("resample");
        FILE *list = fopen(bootstrapFile, "w");
        for (int t = 0; t < 1000; t++)
        {
            resample->Reset();
            double sumWindow = 0, sumOutside = 0; // W_win and W_out of this resample
            for (size_t i = 0; i < pairMass.size(); i++)
            {
                int copies = random.Poisson(1);
                for (int k = 0; k < copies; k++) resample->Fill(pairMass[i], pairWeight[i]);
                if (pairMass[i] > windowLow && pairMass[i] < windowHigh) sumWindow += copies * pairWeight[i];
                else sumOutside += copies * pairWeight[i];
            }
            TF1 f("f_resample", totalFunc[0], fitMassMin, fitMassMax, nPar[0]);
            for (int i = 0; i < nPar[0]; i++) f.SetParameter(i, startValues[0][i]);
            f.SetParameter(0, signalStart);
            f.FixParameter(3, phiWidth);
            f.SetParLimits(1, 1.010, 1.030);
            f.SetParLimits(2, 0.0005, 0.02);
            TFitResultPtr result = resample->Fit(&f, "WLSRQI0");
            double r = backgroundRatio(&f, 0);
            if (result->Status() != 0 || !std::isfinite(r)) continue; // failed fits are left out, as in step 5
            fprintf(list, "%.6f %.6f %.6f\n", r, sumWindow, sumOutside);
        }
        fclose(list);
    }
    {
        std::ifstream list(bootstrapFile.Data());
        double r, sumWindow, sumOutside;
        while (list >> r >> sumWindow >> sumOutside)
        {
            rBootstrap.push_back(r);
            sBootstrap.push_back(sumWindow - r * sumOutside);
        }
    }
    // Check the retained count as well as the quantiles. A stale cache can
    // agree with the rounded uncertainty even if different fits converged.
    std::ifstream summary((chain + "yield_2d/yield_2d.txt").Data());
    std::string line;
    int trials = 0, failed = 0;
    while (std::getline(summary, line))
        if (std::sscanf(line.c_str(), "bootstrap of R: %d resamples, %d fits failed", &trials, &failed) == 2) break;
    if (rBootstrap.empty() || int(rBootstrap.size()) != trials - failed)
        throw std::runtime_error("Check step 5 and regenerate the bootstrap cache: retained fit count differs.");
    std::sort(rBootstrap.begin(), rBootstrap.end());
    double rLowHere = rBootstrap[int(0.1587 * rBootstrap.size())], rHighHere = rBootstrap[int(0.8413 * rBootstrap.size())];
    if (std::abs(rLowHere - rLow) > 1e-6 || std::abs(rHighHere - rHigh) > 1e-6)
        throw std::runtime_error("Check step 5 and regenerate the bootstrap cache: interval differs.");
    fprintf(out, "bootstrap of R: %d resamples kept; 68%% interval %.4f to %.4f (saved %.4f to %.4f); sigma_R = %.4f (saved %.4f)\n", int(rBootstrap.size()), rLowHere, rHighHere, rLow,
            rHigh, 0.5 * (rHighHere - rLowHere), sigmaR);
    if (std::abs(0.5 * (rHighHere - rLowHere) - sigmaR) > 2e-4) printf("yield_figures.C: WARNING, sigma_R of the bootstrap is %.4f here and %.4f in the chain\n", 0.5 * (rHighHere - rLowHere), sigmaR);

    // yield_bootstrap_R_<s>.pdf
    {
        TCanvas *c = noteCanvas("c_bootstrap");
        double xHigh = coherent ? 0.30 : 0.26;
        TH1D *hist = new TH1D("bootstrap_R", "", 60, 0, xHigh);
        for (size_t i = 0; i < rBootstrap.size(); i++) hist->Fill(rBootstrap[i]);
        double top = 1.60 * hist->GetMaximum();
        noteFrame(c, 0, 0, xHigh, top, "R = B_{win} / B_{out}", Form("Resamples / %.3f", hist->GetBinWidth(1)));
        TBox *interval = new TBox(rLow, 0, rHigh, 0.62 * top);
        interval->SetFillColorAlpha(noteColor(5), 0.25);
        interval->SetLineWidth(0);
        interval->Draw();
        noteHist(hist, 0, false);
        hist->SetLineStyle(1);
        hist->Draw("HIST SAME");
        TLine *nominal = new TLine(savedR[0], 0, savedR[0], 0.62 * top);
        nominal->SetLineColor(noteColor(1));
        nominal->SetLineWidth(3);
        nominal->Draw();
        TLegend *legend = noteLegend(0.55, 0.925 - 0.051 * 6, 0.93, 0.925);
        legend->AddEntry(hist, Form("%d of %d fits retained", int(rBootstrap.size()), trials), "l");
        legend->AddEntry(interval, Form("central 68%%: #sigma_{R} = %.3f", sigmaR), "f");
        legend->AddEntry(nominal, Form("nominal fit, R = %.3f", savedR[0]), "l");
        for (int s = 1; s < nShapes; s++)
        {
            TLine *other = new TLine(savedR[s], 0, savedR[s], 0.45 * top);
            other->SetLineColor(noteColor(s == 1 ? 4 : (s == 2 ? 2 : 3))); // the colours of yield_mass_shapes
            other->SetLineStyle(noteLineStyle(s));
            other->SetLineWidth(3);
            other->Draw();
            TString entry = shapeLabel[s];
            if (s == 1 && !useSqrtShape) entry += " (not used)";
            legend->AddEntry(other, entry, "l");
        }
        legend->Draw();
        noteLabel(sampleLine, weightLine);
        c->RedrawAxis();
        c->Print("yield_bootstrap_R_" + sample + ".pdf");
    }

    // yield_bootstrap_S_<s>.pdf: the yield of every resample, with its own R and its own sums
    {
        double sum = 0, sum2 = 0;
        for (size_t i = 0; i < sBootstrap.size(); i++)
        {
            sum += sBootstrap[i];
            sum2 += sBootstrap[i] * sBootstrap[i];
        }
        double mean = sum / sBootstrap.size(), rms = std::sqrt(sum2 / sBootstrap.size() - mean * mean);
        std::vector<double> sorted = sBootstrap;
        std::sort(sorted.begin(), sorted.end());
        double sLow = sorted[int(0.1587 * sorted.size())], sHigh = sorted[int(0.8413 * sorted.size())];
        double nominalS = projSub[0]->Integral();
        // the statistical error of the total yield in the chain: counts and (W_out sigma_R)
        double third = 0, fourth = 0;
        for (size_t i = 0; i < sBootstrap.size(); i++)
        {
            third += std::pow(sBootstrap[i] - mean, 3);
            fourth += std::pow(sBootstrap[i] - mean, 4);
        }
        double skewness = third / sBootstrap.size() / std::pow(rms, 3), kurtosis = fourth / sBootstrap.size() / std::pow(rms, 4) - 3;
        fprintf(out, "bootstrap of the yield: nominal S %.2f; resamples mean %.2f, RMS %.2f, central 68%% %.2f to %.2f (half width %.2f); skewness %+.2f, excess kurtosis %+.2f\n", nominalS,
                mean, rms, sLow, sHigh, 0.5 * (sHigh - sLow), skewness, kurtosis);
        TCanvas *c = noteCanvas("c_bootstrap_s");
        TH1D *hist = new TH1D("bootstrap_S", "", 40, mean - 4.5 * rms, mean + 4.5 * rms);
        for (size_t i = 0; i < sBootstrap.size(); i++) hist->Fill(sBootstrap[i]);
        double top = 1.60 * hist->GetMaximum();
        noteFrame(c, mean - 4.5 * rms, 0, mean + 4.5 * rms, top, "Yield S = W_{win} #minus R W_{out} [pairs]", "Resamples");
        TBox *interval = new TBox(sLow, 0, sHigh, 0.62 * top);
        interval->SetFillColorAlpha(noteColor(5), 0.25);
        interval->SetLineWidth(0);
        interval->Draw();
        noteHist(hist, 0, true);
        hist->Draw("E1 SAME");
        // a Gaussian with the mean and the RMS of the resamples, not fitted
        TF1 *gaussian = new TF1("gaussian_s", "gaus", mean - 4.5 * rms, mean + 4.5 * rms);
        gaussian->SetParameters(sBootstrap.size() * hist->GetBinWidth(1) / (rms * std::sqrt(2 * TMath::Pi())), mean, rms);
        noteFunction(gaussian, 1, 1);
        gaussian->Draw("SAME");
        TLine *nominal = new TLine(nominalS, 0, nominalS, 0.62 * top);
        nominal->SetLineColor(noteColor(2));
        nominal->SetLineStyle(2);
        nominal->SetLineWidth(3);
        nominal->Draw();
        TLegend *legend = noteLegend(0.57, 0.925 - 0.051 * 4, 0.93, 0.925);
        legend->AddEntry(hist, "bootstrap resamples", "lep");
        legend->AddEntry(gaussian, Form("Gaussian, RMS %.1f", rms), "l");
        legend->AddEntry(interval, Form("central 68%%: #pm %.1f", 0.5 * (sHigh - sLow)), "f");
        legend->AddEntry(nominal, Form("data, S = %.1f", nominalS), "l");
        legend->Draw();
        noteLabel(sampleLine, weightLine);
        c->RedrawAxis();
        c->Print("yield_bootstrap_S_" + sample + ".pdf");
    }

    // ---------------------------------------------------------------------------------
    // yield_cells_<s>.pdf: S in the (y, pT) cells
    // ---------------------------------------------------------------------------------
    {
        TCanvas *c = noteCanvas("c_cells", true);
        noteHist2D(cells);
        cells->GetXaxis()->SetTitle("y_{KK}");
        cells->GetYaxis()->SetTitle("p_{T}^{KK} [GeV/c]");
        cells->GetZaxis()->SetTitle("S [pairs]");
        cells->GetZaxis()->SetTitleOffset(0.95);
        cells->SetMarkerSize(coherent ? 1.8 : 1.4);
        cells->SetMarkerColor(kBlack);
        gStyle->SetPaintTextFormat(".1f");
        // room for the label above the cells: the y axis is drawn up to 1.35 times its range
        double yLow = cells->GetYaxis()->GetXmin(), yHigh = cells->GetYaxis()->GetXmax();
        TH1F *frame = c->DrawFrame(cells->GetXaxis()->GetXmin(), yLow, cells->GetXaxis()->GetXmax(), yLow + 1.38 * (yHigh - yLow));
        noteAxis(frame->GetXaxis());
        noteAxis(frame->GetYaxis());
        frame->GetXaxis()->SetTitle("y_{KK}");
        frame->GetYaxis()->SetTitle("p_{T}^{KK} [GeV/c]");
        frame->GetYaxis()->SetTitleOffset(1.40);
        cells->SetMinimum(std::min(0.0, cells->GetMinimum()));
        cells->Draw("COLZ TEXT SAME");
        noteLabel(sampleLine, weightLine + ", sideband subtracted");
        c->RedrawAxis();
        c->Print("yield_cells_" + sample + ".pdf");
    }

    // ---------------------------------------------------------------------------------
    // yield_pt_<s>.pdf, yield_y_<s>.pdf: W_win, S (sideband), S_win (bin fits)
    // ---------------------------------------------------------------------------------
    const char *axisName[2] = {"pt", "y"};
    const char *axisTitle[2] = {"p_{T}^{KK} [GeV/c]", "y_{KK}"};
    for (int k = 0; k < 2; k++)
    {
        TCanvas *c = noteCanvas(Form("c_yield_%d", k));
        int nBins = projSub[k]->GetNbinsX();
        TGraphErrors *graph[3];
        TH1D *source[3] = {projNoSub[k], projSub[k], fitYield[k]};
        double shift[3] = {-0.18, 0, 0.18}; // in units of the bin width
        int color[3] = {5, 0, 2}; // W_win grey, S (nominal) black, bin fits blue
        double top = 0;
        for (int g = 0; g < 3; g++)
        {
            graph[g] = new TGraphErrors();
            for (int b = 1; b <= nBins; b++)
            {
                double width = source[g]->GetBinWidth(b);
                graph[g]->SetPoint(b - 1, source[g]->GetBinCenter(b) + shift[g] * width, source[g]->GetBinContent(b));
                graph[g]->SetPointError(b - 1, g == 1 ? 0.5 * width : 0, source[g]->GetBinError(b));
                top = std::max(top, source[g]->GetBinContent(b) + source[g]->GetBinError(b));
            }
            noteGraph(graph[g], color[g]);
        }
        graph[0]->SetMarkerStyle(25); // open squares
        graph[2]->SetMarkerStyle(24); // open circles
        noteFrame(c, projSub[k]->GetXaxis()->GetXmin(), 0, projSub[k]->GetXaxis()->GetXmax(), 1.70 * top, axisTitle[k], "Pairs per bin");
        graph[0]->Draw("PZ SAME");
        graph[2]->Draw("PZ SAME");
        graph[1]->Draw("PZ SAME");
        noteLabel(sampleLine, weightLine);
        TLegend *legend = noteLegend(0.55, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(graph[1], "S = W_{win} #minus R W_{out} (nominal)", "lep");
        legend->AddEntry(graph[2], "S_{win} of the bin fits", "lep");
        legend->AddEntry(graph[0], "W_{win}, no subtraction", "lep");
        legend->Draw();
        c->Print(Form("yield_%s_", axisName[k]) + sample + ".pdf");
        fprintf(out, "%s bins: sum of S %.2f, sum of S_win(bin fits) %.2f, sum of W_win %.2f\n", axisName[k], projSub[k]->Integral(), fitYield[k]->Integral(), projNoSub[k]->Integral());
    }

    // ---------------------------------------------------------------------------------
    // yield_binfit_<s>_pt<k>.pdf, _y<k>.pdf: the 1-D fits of step 6 (nominal shape). Mass, resolution and
    // background shape fixed to the fit of all pairs; free: signal yield and background normalisation.
    // ---------------------------------------------------------------------------------
    double signalAll = fit[0]->GetParameter(0), bkgNormAll = fit[0]->GetParameter(4), weightedAll = massAll->Integral();
    for (int k = 0; k < nPtBins + nYBins; k++)
    {
        bool isPt = k < nPtBins;
        int bin = isPt ? k : k - nPtBins;
        TH1D *hist = isPt ? massPt[bin] : massY[bin];
        TF1 *f = new TF1(Form("fit_bin_%d", k), totalFunc[0], fitMassMin, fitMassMax, nPar[0]);
        for (int i = 0; i < nPar[0]; i++) f->FixParameter(i, fit[0]->GetParameter(i));
        f->ReleaseParameter(0);
        f->ReleaseParameter(4);
        double fraction = hist->Integral() / weightedAll;
        f->SetParameter(0, signalAll * fraction);
        f->SetParameter(4, bkgNormAll * fraction);
        hist->Fit(f, "WLSRQI0");
        TF1 *signal = new TF1(Form("signal_bin_%d", k), Signal, fitMassMin, fitMassMax, 4);
        for (int i = 0; i < 4; i++) signal->SetParameter(i, f->GetParameter(i));
        TF1 *bkg = new TF1(Form("bkg_bin_%d", k), bkgFunc[0], fitMassMin, fitMassMax, nPar[0] - 4);
        for (int i = 0; i < nPar[0] - 4; i++) bkg->SetParameter(i, f->GetParameter(i + 4));
        double sWin = signal->Integral(windowLow, windowHigh, 1e-6) / binWidth;
        double sWinErr = f->GetParError(0) * sWin / f->GetParameter(0);
        double saved = fitYield[isPt ? 0 : 1]->GetBinContent(bin + 1);
        fprintf(out, "bin fit %s %d: S_win = %.2f +- %.2f (saved %.2f)\n", isPt ? "pT" : "y", bin, sWin, sWinErr, saved);
        if (std::abs(sWin - saved) > 0.02) printf("yield_figures.C: WARNING, bin fit %s %d gives %.2f here and %.2f in the chain\n", isPt ? "pT" : "y", bin, sWin, saved);

        TCanvas *c = noteCanvas(Form("c_binfit_%d", k));
        double top = 1.75 * (hist->GetMaximum() + hist->GetBinError(hist->GetMaximumBin()));
        noteFrame(c, fitMassMin, 0, fitMassMax, top, "M_{KK} [GeV/c^{2}]", massAxisTitle);
        noteFunction(f, 1, 1);
        noteFunction(bkg, 3, 7);
        noteHist(hist, 0, true);
        if (!coherent) hist->SetMarkerSize(0.9); // 140 bins
        bkg->Draw("SAME");
        f->Draw("SAME");
        hist->Draw("E1 SAME");
        noteCutLine(windowLow, 0, 0.55 * top);
        noteCutLine(windowHigh, 0, 0.55 * top);
        TAxis *axis = fitYield[isPt ? 0 : 1]->GetXaxis();
        // Step 4 removes y = -0.5 and incoherent pT = 0.3 before the half-open step 6 bins.
        const char *lower = bin == 0 && (!isPt || !coherent) ? "<" : "#leq";
        TString binLine = isPt ? Form("%.3f %s p_{T}^{KK} < %.3f GeV/c", axis->GetBinLowEdge(bin + 1), lower, axis->GetBinUpEdge(bin + 1))
                               : Form("%.2f %s y_{KK} < %.2f", axis->GetBinLowEdge(bin + 1), lower, axis->GetBinUpEdge(bin + 1));
        noteLabel(sampleLine, binLine);
        TLegend *legend = noteLegend(0.62, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(hist, "data", "lep");
        legend->AddEntry(f, "fit, shapes fixed", "l");
        legend->AddEntry(bkg, "background", "l");
        legend->Draw();
        noteText(0.90, 0.925 - 0.051 * 3 - 0.02, Form("S_{win} = %.1f #pm %.1f", sWin, sWinErr), 33, noteLegendSize);
        c->Print(Form("yield_binfit_%s_%s%d.pdf", sample.Data(), isPt ? "pt" : "y", bin));
    }

    // ---------------------------------------------------------------------------------
    // yield_template_fit_<s>.pdf: reconstructed mass of the simulation as the signal shape (variation signal_template)
    // Both fits are drawn as the expected pairs per mass bin, because the template has no formula.
    // ---------------------------------------------------------------------------------
    {
        TFile *templateFile = TFile::Open(chain + "mc_efficiency/mc_efficiency.root");
        TH1D *rcMass = (TH1D *)templateFile->Get("rc_mass")->Clone("signal_template");
        rcMass->SetDirectory(0);
        templateFile->Close();
        gROOT->cd();
        rcMass->Scale(1.0 / rcMass->Integral());

        // expected content of every bin for the Voigtian fit (integral of the function over the bin)
        TH1D *expectedVoigtian = (TH1D *)massAll->Clone("expected_voigtian");
        expectedVoigtian->Reset();
        for (int b = 1; b <= nMassBins; b++) expectedVoigtian->SetBinContent(b, fit[0]->Integral(massAll->GetBinLowEdge(b), massAll->GetBinLowEdge(b + 1), 1e-4) / binWidth);
        double chi2Voigtian = chi2[0];
        int ndfVoigtian = ndf[0];

        signalTemplate = rcMass; // from here on Signal() is the template
        TF1 *fitTemplate = fitAllPairs(massAll, 0, "fit_template", signalStart);
        double rTemplate = backgroundRatio(fitTemplate, 0);
        TH1D *expectedTemplate = (TH1D *)massAll->Clone("expected_template");
        expectedTemplate->Reset();
        // the template part is constant inside a bin (see Signal), so only the background is integrated
        TF1 *bkgTemplate = new TF1("bkg_template", bkgFunc[0], fitMassMin, fitMassMax, nPar[0] - 4);
        for (int i = 0; i < nPar[0] - 4; i++) bkgTemplate->SetParameter(i, fitTemplate->GetParameter(i + 4));
        for (int b = 1; b <= nMassBins; b++)
        {
            double centre[1] = {massAll->GetBinCenter(b)};
            double signalPart = Signal(centre, fitTemplate->GetParameters());
            double bkgPart = bkgTemplate->Integral(massAll->GetBinLowEdge(b), massAll->GetBinLowEdge(b + 1), 1e-6) / binWidth;
            expectedTemplate->SetBinContent(b, signalPart + bkgPart);
        }
        double shift = fitTemplate->GetParameter(1) - templateMass;
        double sTemplate = fitTemplate->GetParameter(0) * templateFraction(windowLow - shift, windowHigh - shift);
        TF1 *signalVoigtian = new TF1("signal_voigtian", "[0]*TMath::Voigt(x-[1],[2],[3])", fitMassMin, fitMassMax);
        for (int i = 0; i < 4; i++) signalVoigtian->SetParameter(i, fit[0]->GetParameter(i));
        double sVoigtian = signalVoigtian->Integral(windowLow, windowHigh, 1e-6);
        TFile *variationFile = TFile::Open("../../results/" + sample + "/output/signal_template/yield_2d/yield_2d.root");
        double savedRTemplate = ((TParameter<double> *)variationFile->Get("R_exppower"))->GetVal();
        variationFile->Close();
        gROOT->cd();
        fprintf(out, "template fit: chi2/ndf = %.1f/%d, mass shift %.2f MeV, S_win = %.2f, R = %.4f (saved by the variation signal_template: %.4f); Voigtian: chi2/ndf = %.1f/%d, S_win = %.2f\n",
                fitTemplate->GetChisquare(), fitTemplate->GetNDF(), 1000 * shift, sTemplate, rTemplate, savedRTemplate, chi2Voigtian, ndfVoigtian, sVoigtian);

        TCanvas *c = noteCanvas("c_template");
        double xHigh = 1.08; // the peak region
        double top = 1.55 * (massAll->GetMaximum() + massAll->GetBinError(massAll->GetMaximumBin()));
        noteFrame(c, fitMassMin, 0, xHigh, top, "M_{KK} [GeV/c^{2}]", massAxisTitle);
        noteHist(expectedVoigtian, 1, false);
        expectedVoigtian->SetLineStyle(1);
        noteHist(expectedTemplate, 2, false);
        expectedTemplate->SetLineStyle(2);
        TH1D *data = (TH1D *)massAll->Clone("mass_template_data");
        noteHist(data, 0, true);
        expectedVoigtian->Draw("HIST SAME");
        expectedTemplate->Draw("HIST SAME");
        data->Draw("E1 SAME");
        noteLabel(sampleTitle + " #phi candidates", "pileup-weighted pairs");
        TLegend *legend = noteLegend(0.49, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(data, "data", "lep");
        legend->AddEntry(expectedVoigtian, Form("Voigtian, #chi^{2}/ndf = %.1f/%d", chi2Voigtian, ndfVoigtian), "l");
        legend->AddEntry(expectedTemplate, Form("simulated shape, #chi^{2}/ndf = %.1f/%d", fitTemplate->GetChisquare(), fitTemplate->GetNDF()), "l");
        legend->Draw();
        c->Print("yield_template_fit_" + sample + ".pdf");
        signalTemplate = 0;
    }
    fclose(out);
}
