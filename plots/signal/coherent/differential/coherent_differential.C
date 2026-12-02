#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TMath.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include "Math/MinimizerOptions.h"

double mK = 0.493677; // GeV/c^2
double fit_min = 2 * mK; // GeV/c^2
double fit_max = 1.2; // GeV/c^2
double n_fit_bins = 40;
double binWidth = (fit_max - fit_min) / n_fit_bins;

// Signal function: Voigtian (Breit-Wigner (x) Gaussian)
// par[0] = signal yield, par[1] = mass, par[2] = sigma (resolution),
// par[3] = Gamma (fix to the PDG width, 0.004249 GeV/c^2)
// f(m) = binWidth * par[0] * Voigt(m - par[1], par[2], par[3]), in pairs per bin
double Signal(double *x, double *par){
  return binWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}

// Background function: threshold * power-law * exponential
// threshold = x[0] - 2 * mK, power-law = par[1], exponential = par[2]
// f(m) = (m - 2 * mK)^par[1] * exp(-par[2] * (m - 2 * mK))
double BkgExpPower(double *x, double *par){
  double q = x[0] - 2 * mK;
  return q>0 ? par[0] * std::pow(q, par[1]) * exp(-par[2] * q):0;
}

// Background function: threshold * sqrt * (1 + linear)
// threshold = x[0] - 2 * mK, sqrt = sqrt(q), linear = par[1] * q
// f(m) = (m - 2 * mK)^(1/2) * (1 + par[1] * (m - 2 * mK))  
double BkgSqrtLinear(double *x, double *par){
  double q = x[0] - 2 * mK;
  return q>0? par[0] * sqrt(q) * (1+par[1] *q) : 0;  
}

// Background function: threshold * power-law
// threshold = x[0] - 2 * mK, power-law = par[1]
// f(m) = (m - 2 * mK)^par[1]
double BkgPower(double *x, double *par){
  double q = x[0] - 2 * mK;
  return q > 0? par[0] * pow(q,par[1]) : 0; 
}

// Background function: linear
// f(m) = par[0] * (1 + par[1] * (m - 2 * mK)); par[0] is the normalization,
// so that fixing par[1] fixes the shape
double BkgLinear(double *x, double *par){
  double q = x[0] - 2 * mK;
  return q > 0? par[0] * (1 + par[1] * q) : 0;
}

// constant
double BkgConstant(double *x, double *par){
  return par[0];
}

// Signal + background: par[0-3] signal, par[4-] background.
double TotalExpPower(double *x, double *par){
  return Signal(x, par) + BkgExpPower(x, &par[4]);
}
double TotalSqrtLinear(double *x, double *par){
  return Signal(x, par) + BkgSqrtLinear(x, &par[4]);
}
double TotalPower(double *x, double *par){
  return Signal(x, par) + BkgPower(x, &par[4]);
}
double TotalLinear(double *x, double *par){
  return Signal(x, par) + BkgLinear(x, &par[4]);
}
double TotalConstant(double *x, double *par){
  return Signal(x, par) + BkgConstant(x, &par[4]);
}

// Fitted signal inside [lo, hi], in pairs.
double SignalInWindow(TF1 *f, double lo, double hi){
  TF1 sig("sig_in_window", Signal, fit_min, fit_max, 4);
  for (int i = 0; i < 4; ++i)
    sig.SetParameter(i, f->GetParameter(i));
  return sig.Integral(lo, hi, 1e-6) / binWidth; // TMath::Voigt cannot reach the default tolerance
}

// Fitted background inside [lo, hi], in pairs. bkgFunc is the background part
// of the fit function f (par[4-] of f).
double BackgroundInRange(TF1 *f, double (*bkgFunc)(double *, double *), double lo, double hi){
  TF1 bkg("bkg_in_range", bkgFunc, fit_min, fit_max, f->GetNpar() - 4);
  for (int i = 0; i < f->GetNpar() - 4; ++i)
    bkg.SetParameter(i, f->GetParameter(i + 4));
  return bkg.Integral(lo, hi, 1e-6) / binWidth;
}

// Draw a fitted histogram with the total fit, the signal and the background,
// and the fit results. bkgFunc is the background part of the fit function f.
void DrawFit(TH1D *h, TF1 *f, double (*bkgFunc)(double *, double *),
             TFitResultPtr r, TString model, TString label, TString file){
  TF1 *f_sig = new TF1("sig_" + file, Signal, fit_min, fit_max, 4);
  TF1 *f_bkg = new TF1("bkg_" + file, bkgFunc, fit_min, fit_max, f->GetNpar() - 4);
  for (int i = 0; i < 4; ++i)
    f_sig->SetParameter(i, f->GetParameter(i));
  for (int i = 0; i < f->GetNpar() - 4; ++i)
    f_bkg->SetParameter(i, f->GetParameter(i + 4));

  TCanvas *c = new TCanvas("c_" + file, "", 800, 600);
  h->SetStats(false);
  h->SetMarkerStyle(20);
  h->SetLineColor(kBlack);
  h->Draw("E");
  f->SetLineColor(kRed);
  f->SetNpx(1000);
  f->DrawCopy("SAME");
  f_sig->SetLineColor(kGreen + 2);
  f_sig->SetLineStyle(2);
  f_sig->SetNpx(1000);
  f_sig->Draw("SAME");
  f_bkg->SetLineColor(kBlue);
  f_bkg->SetLineStyle(2);
  f_bkg->SetNpx(1000);
  f_bkg->Draw("SAME");

  TLatex text;
  text.SetNDC();
  text.SetTextSize(0.035);
  text.DrawLatex(0.50, 0.85, label);
  text.DrawLatex(0.50, 0.80, model);
  text.DrawLatex(0.50, 0.75, Form("N_{sig} = %.1f #pm %.1f", f->GetParameter(0),
                                  f->GetParError(0)));
  text.DrawLatex(0.50, 0.70, Form("S_{win} = %.1f", SignalInWindow(f, 1.00, 1.04)));
  text.DrawLatex(0.50, 0.65, Form("M = %.2f MeV, #sigma = %.2f MeV",
                                  1000 * f->GetParameter(1), 1000 * f->GetParameter(2)));
  text.DrawLatex(0.50, 0.60, Form("#chi^{2}/ndf = %.1f/%d", r->Chi2(), r->Ndf()));
  text.DrawLatex(0.50, 0.55, Form("Fit status = %d, cov. status = %d", r->Status(),
                                  r->CovMatrixStatus()));
  c->Print(file);
  delete c;
}



// Run from plots/signal/coherent/differential:
//   root -l -b -q 'coherent_differential.C'
// Skeleton for the uncorrected coherent yields in bins of pair pT and pair
// rapidity. Fills the mass spectrum of every bin, with and without the
// track-momentum requirement; the fits are still to do.
void coherent_differential(
    TString input_file = "../../../../data/phi-kk-mudst.root") {
  ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
  ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);

  // Nominal cuts.
  double massMin = 1.00, massMax = 1.04; // GeV/c^2; strict window edges
  double pairPtMax = 0.1;                // GeV/c
  double pairYMax = 0.5;
  double trackPtMax = 0.20; // GeV/c; upper limit on each track
  double chi2Max = 15;
  int nHitsMin = 20;
  double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm; |Vz + 5| <= 45

  // Analysis bins.
  const int nPtBins = 4, nYBins = 3;
  double ptEdges[nPtBins + 1] = {0, 0.03, 0.05, 0.07, 0.10}; // GeV/c
  double yEdges[nYBins + 1] = {-0.5, -0.25, 0.25, 0.5};

  // Input tree and kaon PID calibration.
  TFile *file = TFile::Open(input_file, "READ");
  TTree *tree = (TTree *)file->Get("uls_data");
  TFile *calibration =
      TFile::Open("../../../track/PID/nsigmakaon_mean_vs_p.root", "READ");
  TH1D *shift = (TH1D *)calibration->Get("hMeanNSigmaKaon");
  double correctionMin = shift->GetBinCenter(1);
  double correctionMax = shift->GetBinCenter(shift->GetNbinsX());

  // Variables read from each tree entry.
  UShort_t bbcEast = 0;
  UShort_t bbcWest = 0;
  UInt_t nPrimary = 0;
  Double_t vx = 0;
  Double_t vy = 0;
  Double_t vz = 0;
  Double_t mass = 0;
  Double_t pairPt = 0;
  Double_t pairY = 0;
  Double_t pt1 = 0;
  Double_t pt2 = 0;
  Double_t eta1 = 0;
  Double_t eta2 = 0;
  UShort_t nhits1 = 0;
  UShort_t nhits2 = 0;
  Double_t nsk1 = 0;
  Double_t nsk2 = 0;

  tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
  tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
  tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
  tree->SetBranchAddress("uls_pair_event_vx", &vx);
  tree->SetBranchAddress("uls_pair_event_vy", &vy);
  tree->SetBranchAddress("uls_pair_event_vz", &vz);
  tree->SetBranchAddress("uls_phi_mass", &mass);
  tree->SetBranchAddress("uls_phi_pt", &pairPt);
  tree->SetBranchAddress("uls_phi_rapidity", &pairY);
  tree->SetBranchAddress("uls_kaon1_pt", &pt1);
  tree->SetBranchAddress("uls_kaon2_pt", &pt2);
  tree->SetBranchAddress("uls_kaon1_eta", &eta1);
  tree->SetBranchAddress("uls_kaon2_eta", &eta2);
  tree->SetBranchAddress("uls_kaon1_nhits", &nhits1);
  tree->SetBranchAddress("uls_kaon2_nhits", &nhits2);
  tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nsk1);
  tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nsk2);

  // Histograms belong to the ROOT session, not to either input file.
  // Mass spectrum of each bin, with (nominal) and without the track-pT cut.
  gROOT->cd();
  TH1D *h_mass_pt[nPtBins];
  TH1D *h_mass_pt_notrackpt[nPtBins];
  TH1D *h_mass_y[nYBins];
  TH1D *h_mass_y_notrackpt[nYBins];
  for (int k = 0; k < nPtBins; ++k) {
    h_mass_pt[k] = new TH1D(Form("mass_pt%d", k),
                            ";M_{KK} [GeV/c^{2}];Pairs / 4 MeV/c^{2}", 55,
                            0.98, 1.20);
    h_mass_pt_notrackpt[k] = new TH1D(
        Form("mass_pt%d_notrackpt", k),
        Form(";M_{KK} [GeV/c^{2}];Pairs / %.1f MeV/c^{2}", 1000 * binWidth),
        n_fit_bins, fit_min, fit_max);
  }
  for (int k = 0; k < nYBins; ++k) {
    h_mass_y[k] = new TH1D(Form("mass_y%d", k),
                           ";M_{KK} [GeV/c^{2}];Pairs / 4 MeV/c^{2}", 55,
                           0.98, 1.20);
    h_mass_y_notrackpt[k] = new TH1D(
        Form("mass_y%d_notrackpt", k),
        Form(";M_{KK} [GeV/c^{2}];Pairs / %.1f MeV/c^{2}", 1000 * binWidth),
        n_fit_bins, fit_min, fit_max);
  }

  // Pairs inside the mass window per bin.
  int nWindowPt[nPtBins] = {0};
  int nWindowPtNoTrackPt[nPtBins] = {0};
  int nWindowY[nYBins] = {0};
  int nWindowYNoTrackPt[nYBins] = {0};

  // Loop over unlike-sign pairs.
  for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
    tree->GetEntry(entry);
    double p1 = pt1 * std::cosh(eta1);
    double p2 = pt2 * std::cosh(eta2);

    // Interpolate the TOF calibration; use the endpoint outside its range.
    double correctionP1 = p1;
    double correctionP2 = p2;
    if (correctionP1 < correctionMin)
      correctionP1 = correctionMin;
    if (correctionP1 > correctionMax)
      correctionP1 = correctionMax;
    if (correctionP2 < correctionMin)
      correctionP2 = correctionMin;
    if (correctionP2 > correctionMax)
      correctionP2 = correctionMax;
    double nskCorr1 = nsk1 - shift->Interpolate(correctionP1);
    double nskCorr2 = nsk2 - shift->Interpolate(correctionP2);
    double chi2 = nskCorr1 * nskCorr1 + nskCorr2 * nskCorr2;
    double vr = std::hypot(vx, vy);

    bool passBBC = bbcEast == 0 && bbcWest == 0;
    bool passMultiplicity = nPrimary == 2;
    bool passVz = std::abs(vz - vzCentre) <= vzHalfWidth;
    bool passVr = vr <= vrMax;
    bool passHits = nhits1 >= nHitsMin && nhits2 >= nHitsMin;
    bool passPairPt = pairPt <= pairPtMax;
    bool passRapidity = std::abs(pairY) < pairYMax;
    bool passPID = chi2 <= chi2Max;
    bool passTrackPt = pt1 <= trackPtMax && pt2 <= trackPtMax;
    bool inMassWindow = mass > massMin && mass < massMax;

    // Coherent selection without the track-momentum requirement.
    if (!(passBBC && passMultiplicity && passVz && passVr && passHits &&
          passPairPt && passRapidity && passPID))
      continue;

    for (int k = 0; k < nPtBins; ++k) {
      if (pairPt < ptEdges[k] || pairPt >= ptEdges[k + 1])
        continue;
      h_mass_pt_notrackpt[k]->Fill(mass);
      if (inMassWindow)
        nWindowPtNoTrackPt[k]++;
      if (passTrackPt) {
        h_mass_pt[k]->Fill(mass);
        if (inMassWindow)
          nWindowPt[k]++;
      }
    }
    for (int k = 0; k < nYBins; ++k) {
      if (pairY < yEdges[k] || pairY >= yEdges[k + 1])
        continue;
      h_mass_y_notrackpt[k]->Fill(mass);
      if (inMassWindow)
        nWindowYNoTrackPt[k]++;
      if (passTrackPt) {
        h_mass_y[k]->Fill(mass);
        if (inMassWindow)
          nWindowY[k]++;
      }
    }

    
}

  // Signal + background functions to fit the mass histograms.
  // par[0] = signal yield, par[1] = mass, par[2] = sigma, par[3] = Gamma (fixed).
  TF1 *f_exppower = new TF1("f_exppower", TotalExpPower, fit_min, fit_max, 7);
  f_exppower->SetParNames("N_{sig}", "M", "#sigma", "#Gamma", "B_{0}", "a", "b");
  f_exppower->SetParameters(15, 1.019, 0.004, 0.004249, 50, 1, 5);
  f_exppower->FixParameter(3, 0.004249);

  TF1 *f_sqrtlinear = new TF1("f_sqrtlinear", TotalSqrtLinear, fit_min, fit_max, 6);
  f_sqrtlinear->SetParNames("N_{sig}", "M", "#sigma", "#Gamma", "B_{0}", "a");
  f_sqrtlinear->SetParameters(50, 1.019, 0.004, 0.004249, 5, 0);
  f_sqrtlinear->FixParameter(3, 0.004249);

  TF1 *f_power = new TF1("f_power", TotalPower, fit_min, fit_max, 6);
  f_power->SetParNames("N_{sig}", "M", "#sigma", "#Gamma", "B_{0}", "a");
  f_power->SetParameters(50, 1.019, 0.004, 0.004249, 10, 1);
  f_power->FixParameter(3, 0.004249);

  TF1 *f_linear = new TF1("f_linear", TotalLinear, fit_min, fit_max, 6);
  f_linear->SetParNames("N_{sig}", "M", "#sigma", "#Gamma", "B_{0}", "a");
  f_linear->SetParameters(50, 1.019, 0.004, 0.004249, 1, 5);
  f_linear->FixParameter(3, 0.004249);

  TF1 *f_constant = new TF1("f_constant", TotalConstant, fit_min, fit_max, 5);
  f_constant->SetParNames("N_{sig}", "M", "#sigma", "#Gamma", "p_{0}");
  f_constant->SetParameters(10, 1.019, 0.004, 0.004249, 1);
  f_constant->FixParameter(3, 0.004249);

  // Background shapes to try; the spread of S_win between them is the
  // background-shape systematic.
  const int nShapes = 4;
  TF1 *models[nShapes] = {f_exppower, f_sqrtlinear, f_power, f_linear};
  double (*bkgFuncs[nShapes])(double *, double *) = {BkgExpPower, BkgSqrtLinear,
                                                     BkgPower, BkgLinear};
  TString shapeNames[nShapes] = {"exppower", "sqrtlinear", "power", "linear"};
  TString modelLabels[nShapes] = {"Voigtian + q^{a} e^{-bq}", "Voigtian + #sqrt{q}(1 + aq)",
                                  "Voigtian + q^{a}", "Voigtian + B_{0}(1 + aq)"};

  // All pairs without the track-pT requirement: sum of the pT bins.
  TH1D *h_all = (TH1D *)h_mass_pt_notrackpt[0]->Clone("mass_all_notrackpt");
  for (int k = 1; k < nPtBins; ++k)
    h_all->Add(h_mass_pt_notrackpt[k]);

  // Text output with every fit result.
  FILE *out = fopen("coherent_differential.txt", "w");
  fprintf(out, "# Uncorrected differential yields, coherent, without the track-pT requirement\n");
  fprintf(out, "# input: %s\n", input_file.Data());
  fprintf(out, "# mass window: %.2f < M < %.2f GeV/c^2\n", massMin, massMax);
  fprintf(out, "# fit range: %.6f - %.2f GeV/c^2, %.0f bins of %.3f MeV/c^2\n", fit_min, fit_max,
          n_fit_bins, 1000 * binWidth);
  fprintf(out, "# signal: Voigtian, Gamma fixed to 4.249 MeV/c^2\n");
  fprintf(out, "# integrated fit: all parameters free; bin fits: M, sigma and the background shape fixed\n");
  fprintf(out, "# S_win = fitted signal in the mass window; B_win, B_out = fitted background inside and\n");
  fprintf(out, "# outside the window (within the fit range); R = B_win / B_out\n");
  fprintf(out, "# pairs in the fit range: %.0f\n", h_all->Integral());

  // S_win of every shape, for the mean and RMS across shapes.
  double sWinAllShape[nShapes], sWinAllErrShape[nShapes];
  double rShape[nShapes]; // B_win / B_out of the integrated fit
  double sWinPt[nShapes][nPtBins], sWinErrPt[nShapes][nPtBins];
  double sWinY[nShapes][nYBins], sWinErrY[nShapes][nYBins];

  for (int s = 0; s < nShapes; ++s) {
    TF1 *f = models[s];

    // 1. Fit all pairs: mass, sigma and the background shape are free.
    f->SetParameter(0, 50);
    f->SetParLimits(1, 1.010, 1.030);
    f->SetParLimits(2, 0.0005, 0.02);
    TFitResultPtr rAll = h_all->Fit(f, "LSRQI");
    printf("\n[%s] all pairs: status %d, cov %d, M = %.2f MeV, sigma = %.2f MeV, "
           "N_sig = %.1f +- %.1f, S_win = %.1f\n",
           shapeNames[s].Data(), rAll->Status(), rAll->CovMatrixStatus(),
           1000 * f->GetParameter(1), 1000 * f->GetParameter(2), f->GetParameter(0),
           f->GetParError(0), SignalInWindow(f, massMin, massMax));
    DrawFit(h_all, f, bkgFuncs[s], rAll, modelLabels[s], "All pairs, no track p_{T} cut",
            "mass_all_notrackpt_" + shapeNames[s] + ".pdf");

    double sWinAll = SignalInWindow(f, massMin, massMax);
    double sWinAllErr = f->GetParError(0) * sWinAll / f->GetParameter(0);
    double bWin = BackgroundInRange(f, bkgFuncs[s], massMin, massMax);
    double bOut = BackgroundInRange(f, bkgFuncs[s], fit_min, massMin) +
                  BackgroundInRange(f, bkgFuncs[s], massMax, fit_max);
    sWinAllShape[s] = sWinAll;
    sWinAllErrShape[s] = sWinAllErr;
    rShape[s] = bWin / bOut;
    fprintf(out, "\n# [%s] %s\n", shapeNames[s].Data(), modelLabels[s].Data());
    fprintf(out, "integrated fit: status %d, cov %d, chi2/ndf = %.2f/%d\n", rAll->Status(),
            rAll->CovMatrixStatus(), rAll->Chi2(), rAll->Ndf());
    for (int i = 0; i < f->GetNpar(); ++i)
      fprintf(out, "  par %d %-8s = %12.6g +- %10.4g%s\n", i, f->GetParName(i), f->GetParameter(i),
              f->GetParError(i), i == 3 ? " (fixed)" : "");
    fprintf(out, "  S_win = %.3f +- %.3f pairs\n", sWinAll, sWinAllErr);
    fprintf(out, "  B_win = %.3f pairs\n", bWin);
    fprintf(out, "  B_out = %.3f pairs\n", bOut);
    fprintf(out, "  R = B_win / B_out = %.4f\n", bWin / bOut);

    // 2. Fix the mass, sigma and the background shape; only N_sig and the
    // background normalization (par[4]) float in each bin.
    f->FixParameter(1, f->GetParameter(1));
    f->FixParameter(2, f->GetParameter(2));
    for (int i = 5; i < f->GetNpar(); ++i)
      f->FixParameter(i, f->GetParameter(i));

    printf("%-22s %8s %16s %8s %8s\n", "bin", "N_win", "S_win (fit)", "status", "cov");
    fprintf(out, "%-22s %6s %16s %20s %20s %20s %9s %12s %6s %4s\n", "bin", "N_win", "N_win(no trk pT)",
            "N_sig", "S_win", "B_0", "B_win", "chi2/ndf", "status", "cov");
    for (int k = 0; k < nPtBins; ++k) {
      TFitResultPtr r = h_mass_pt_notrackpt[k]->Fit(f, "LSRQ");
      double sWin = SignalInWindow(f, massMin, massMax);
      double sWinErr = f->GetParError(0) * sWin / f->GetParameter(0);
      printf("pT %5.3f-%5.3f GeV/c  %8d %7.1f +- %5.1f %8d %8d\n", ptEdges[k], ptEdges[k + 1],
             nWindowPt[k], sWin, sWinErr, r->Status(), r->CovMatrixStatus());
      sWinPt[s][k] = sWin;
      sWinErrPt[s][k] = sWinErr;
      fprintf(out, "pT %5.3f-%5.3f GeV/c  %6d %16d %9.3f +- %7.3f %9.3f +- %7.3f %9.3f +- %7.3f %9.3f %8.2f/%-3d %6d %4d\n",
              ptEdges[k], ptEdges[k + 1], nWindowPt[k], nWindowPtNoTrackPt[k], f->GetParameter(0), f->GetParError(0),
              sWin, sWinErr, f->GetParameter(4), f->GetParError(4),
              BackgroundInRange(f, bkgFuncs[s], massMin, massMax), r->Chi2(), r->Ndf(), r->Status(),
              r->CovMatrixStatus());
      DrawFit(h_mass_pt_notrackpt[k], f, bkgFuncs[s], r, modelLabels[s],
              Form("%.0f #leq p_{T} < %.0f MeV/c, no track p_{T} cut", 1000 * ptEdges[k],
                   1000 * ptEdges[k + 1]),
              Form("mass_pt%d_notrackpt_%s.pdf", k, shapeNames[s].Data()));
    }
    for (int k = 0; k < nYBins; ++k) {
      TFitResultPtr r = h_mass_y_notrackpt[k]->Fit(f, "LSRQ");
      double sWin = SignalInWindow(f, massMin, massMax);
      double sWinErr = f->GetParError(0) * sWin / f->GetParameter(0);
      printf("y %5.2f to %5.2f       %8d %7.1f +- %5.1f %8d %8d\n", yEdges[k], yEdges[k + 1],
             nWindowY[k], sWin, sWinErr, r->Status(), r->CovMatrixStatus());
      sWinY[s][k] = sWin;
      sWinErrY[s][k] = sWinErr;
      fprintf(out, "y %5.2f to %5.2f       %6d %16d %9.3f +- %7.3f %9.3f +- %7.3f %9.3f +- %7.3f %9.3f %8.2f/%-3d %6d %4d\n",
              yEdges[k], yEdges[k + 1], nWindowY[k], nWindowYNoTrackPt[k], f->GetParameter(0), f->GetParError(0),
              sWin, sWinErr, f->GetParameter(4), f->GetParError(4),
              BackgroundInRange(f, bkgFuncs[s], massMin, massMax), r->Chi2(), r->Ndf(), r->Status(),
              r->CovMatrixStatus());
      DrawFit(h_mass_y_notrackpt[k], f, bkgFuncs[s], r, modelLabels[s],
              Form("%.2f #leq y < %.2f, no track p_{T} cut", yEdges[k], yEdges[k + 1]),
              Form("mass_y%d_notrackpt_%s.pdf", k, shapeNames[s].Data()));
    }
  }

  // Summary: S_win of every shape, and the mean and RMS across shapes.
  int nWinAll = 0;
  for (int k = 0; k < nPtBins; ++k)
    nWinAll += nWindowPt[k];
  fprintf(out, "\n# Summary: S_win +- stat for each background shape; mean and RMS across shapes\n");
  fprintf(out, "%-22s %6s", "bin", "N_win");
  for (int s = 0; s < nShapes; ++s)
    fprintf(out, " %18s", shapeNames[s].Data());
  fprintf(out, " %9s %9s\n", "mean", "RMS");

  double mean = 0, rms = 0;
  for (int s = 0; s < nShapes; ++s)
    mean += sWinAllShape[s] / nShapes;
  for (int s = 0; s < nShapes; ++s)
    rms += (sWinAllShape[s] - mean) * (sWinAllShape[s] - mean) / nShapes;
  fprintf(out, "%-22s %6d", "all", nWinAll);
  for (int s = 0; s < nShapes; ++s)
    fprintf(out, " %9.3f +- %6.3f", sWinAllShape[s], sWinAllErrShape[s]);
  fprintf(out, " %9.3f %9.3f\n", mean, std::sqrt(rms));
  fprintf(out, "%-22s %6s", "R = B_win/B_out (all)", "");
  for (int s = 0; s < nShapes; ++s)
    fprintf(out, " %18.4f", rShape[s]);
  fprintf(out, "\n");

  for (int k = 0; k < nPtBins; ++k) {
    mean = 0;
    rms = 0;
    for (int s = 0; s < nShapes; ++s)
      mean += sWinPt[s][k] / nShapes;
    for (int s = 0; s < nShapes; ++s)
      rms += (sWinPt[s][k] - mean) * (sWinPt[s][k] - mean) / nShapes;
    fprintf(out, "pT %5.3f-%5.3f GeV/c  %6d", ptEdges[k], ptEdges[k + 1], nWindowPt[k]);
    for (int s = 0; s < nShapes; ++s)
      fprintf(out, " %9.3f +- %6.3f", sWinPt[s][k], sWinErrPt[s][k]);
    fprintf(out, " %9.3f %9.3f\n", mean, std::sqrt(rms));
  }
  for (int k = 0; k < nYBins; ++k) {
    mean = 0;
    rms = 0;
    for (int s = 0; s < nShapes; ++s)
      mean += sWinY[s][k] / nShapes;
    for (int s = 0; s < nShapes; ++s)
      rms += (sWinY[s][k] - mean) * (sWinY[s][k] - mean) / nShapes;
    fprintf(out, "y %5.2f to %5.2f       %6d", yEdges[k], yEdges[k + 1], nWindowY[k]);
    for (int s = 0; s < nShapes; ++s)
      fprintf(out, " %9.3f +- %6.3f", sWinY[s][k], sWinErrY[s][k]);
    fprintf(out, " %9.3f %9.3f\n", mean, std::sqrt(rms));
  }
  fclose(out);
  printf("\nWrote %s\n", "coherent_differential.txt");
}
