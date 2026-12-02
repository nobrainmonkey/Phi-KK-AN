#include "../../NoteStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>

// Run from plots/signal/incoherent:
//   root -l -b -q 'raw_yield_2d.C'
// Raw incoherent yield: ULS pairs in the mass window 1.00 < M_KK < 1.04 GeV/c^2
// after the nominal incoherent selection, in bins of pair y and pair pT.
// Background-subtracted yield in each cell: S = N_win - R * N_out, with N_out
// the pairs outside the window (2 m_K < M_KK < 1.2 GeV/c^2) and R = B_win / B_out
// from the integrated fit with the nominal background (q^a e^-bq) in
// differential/incoherent_differential.txt.
void raw_yield_2d(TString input_file = "../../../data/phi-kk-mudst.root") {
  // Nominal cuts.
  double massMin = 1.00, massMax = 1.04; // GeV/c^2; strict window edges
  double pairPtMin = 0.3, pairPtMax = 0.9; // GeV/c
  double pairYMax = 0.5;
  double chi2Max = 10; // corrected kaon-pair chi2
  double chi2PionMin = 15;
  int nHitsMin = 20;
  double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm; |Vz + 5| <= 45

  // Background subtraction.
  double mK = 0.493677;    // GeV/c^2
  double massFitMax = 1.2; // GeV/c^2; upper edge of the fit range
  // R = B_win / B_out of the integrated fit for each background shape,
  // hard-coded from differential/incoherent_differential.txt. The first is nominal.
  const int nR = 4;
  double R[nR] = {0.1577, 0.1474, 0.1578, 0.1521};
  TString rNames[nR] = {"exppower", "sqrtlinear", "power", "linear"};
  // Background-shape systematic: RMS of R across the shapes times N_out.
  double meanR = 0;
  for (int r = 0; r < nR; ++r)
    meanR += R[r] / nR;
  double rmsR = 0;
  for (int r = 0; r < nR; ++r)
    rmsR += (R[r] - meanR) * (R[r] - meanR) / nR;
  rmsR = std::sqrt(rmsR);

  // Analysis bins.
  const int nPtBins = 7, nYBins = 5;
  double ptEdges[nPtBins + 1] = {0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9}; // GeV/c
  double yEdges[nYBins + 1] = {-0.5, -0.3, -0.1, 0.1, 0.3, 0.5};

  // Input tree and kaon PID calibration.
  TFile *file = TFile::Open(input_file, "READ");
  TTree *tree = (TTree *)file->Get("uls_data");
  TFile *calibration =
      TFile::Open("../../track/PID/nsigmakaon_mean_vs_p.root", "READ");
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
  Double_t chi2Pion = 0;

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
  tree->SetBranchAddress("uls_phi_x2pipi", &chi2Pion);

  // Raw yield in each (y, pT) cell.
  gROOT->cd();
  TH2D *h_raw = new TH2D("raw_yield_2d", ";y_{KK};p_{T}^{KK} [GeV/c]", nYBins, yEdges,
                         nPtBins, ptEdges);
  // Mass-window and out-of-window pairs for the background subtraction.
  TH2D *h_win = (TH2D *)h_raw->Clone("win_2d");
  TH2D *h_out = (TH2D *)h_raw->Clone("out_2d");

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

    // Incoherent BBC veto, "both sides": reject only if East AND West fired.
    bool passBBC = !(bbcEast != 0 && bbcWest != 0);
    bool passMultiplicity = nPrimary == 2;
    bool passVz = std::abs(vz - vzCentre) <= vzHalfWidth;
    bool passVr = vr <= vrMax;
    bool passHits = nhits1 >= nHitsMin && nhits2 >= nHitsMin;
    bool passPairPt = pairPt > pairPtMin && pairPt < pairPtMax;
    bool passRapidity = std::abs(pairY) < pairYMax;
    bool passKaonPID = chi2 <= chi2Max;
    bool passPionRejection = chi2Pion >= chi2PionMin;
    bool inMassWindow = mass > massMin && mass < massMax;

    bool outOfWindow = mass > 2 * mK && mass < massFitMax && !inMassWindow;

    // Nominal incoherent selection.
    bool passSelection = passBBC && passMultiplicity && passVz && passVr && passHits &&
                         passPairPt && passRapidity && passKaonPID && passPionRejection;
    if (passSelection && inMassWindow) {
      h_raw->Fill(pairY, pairPt);
      h_win->Fill(pairY, pairPt);
    }
    if (passSelection && outOfWindow)
      h_out->Fill(pairY, pairPt);
  }

  printf("Incoherent raw yield: %.0f pairs\n", h_raw->Integral());

  // Draw the counts with the number on top of each cell.
  // Note figure style (plots/NoteStyle.h): no title on the plot.
  setNoteStyle();
  gStyle->SetPaintTextFormat(".0f");
  TCanvas *c = noteCanvas("c_raw_yield_2d", true);
  noteHist2D(h_raw);
  h_raw->SetZTitle("Pairs");
  h_raw->GetZaxis()->SetTitleOffset(1.0);
  h_raw->SetMinimum(0);
  h_raw->SetMarkerSize(1.8);
  h_raw->SetMarkerColor(kBlack);
  h_raw->Draw("COLZ TEXT");

  // ROOT does not print the count of empty cells; write the 0 by hand.
  TLatex zero;
  zero.SetTextAlign(22);
  zero.SetTextFont(62);
  zero.SetTextSize(0.02 * h_raw->GetMarkerSize()); // same size as the TEXT option
  for (int i = 1; i <= nYBins; ++i) {
    for (int j = 1; j <= nPtBins; ++j) {
      if (h_raw->GetBinContent(i, j) == 0)
        zero.DrawLatex(h_raw->GetXaxis()->GetBinCenter(i), h_raw->GetYaxis()->GetBinCenter(j), "0");
    }
  }
  c->Print("raw_yield_2d.pdf");

  // The background-subtracted cells below are superseded by
  // results/incoherent/step05_yield_2d.C (pileup-weighted pairs, R fitted there).
  // The hard-coded R values belong to the old selection, so this part is
  // switched off and the old sub_yield_2d_* files are left as they are.
  bool makeSubtractedYields = false;
  if (!makeSubtractedYields)
    return;

  // Background-subtracted yield in each cell, for each R.
  for (int r = 0; r < nR; ++r) {
    TH2D *h_sub = (TH2D *)h_raw->Clone("sub_yield_2d_" + rNames[r]);
    h_sub->Reset();
    for (int i = 1; i <= nYBins; ++i) {
      for (int j = 1; j <= nPtBins; ++j) {
        double nWin = h_win->GetBinContent(i, j);
        double nOut = h_out->GetBinContent(i, j);
        h_sub->SetBinContent(i, j, nWin - R[r] * nOut);
        h_sub->SetBinError(i, j, std::sqrt(nWin + R[r] * R[r] * nOut));
      }
    }

    gStyle->SetPaintTextFormat(".1f");
    TCanvas *c_sub = new TCanvas("c_sub_yield_2d_" + rNames[r], "", 800, 600);
    c_sub->SetRightMargin(0.15);
    h_sub->SetTitle(Form("Incoherent N_{win} - R N_{out}, R = %.4f (%s)", R[r], rNames[r].Data()));
    h_sub->SetZTitle("Pairs");
    h_sub->Draw("COLZ TEXTE");
    c_sub->Print("sub_yield_2d_" + rNames[r] + ".pdf");

    // Text output: every cell, and the sums over y (pT bins) and over pT (y bins).
    FILE *out = fopen("sub_yield_2d_" + rNames[r] + ".txt", "w");
    fprintf(out, "# Incoherent background-subtracted yield, S = N_win - R * N_out, sigma^2 = N_win + R^2 N_out\n");
    fprintf(out, "# window %.2f < M < %.2f GeV/c^2; out of window: %.6f < M < %.2f GeV/c^2 outside the window\n",
            massMin, massMax, 2 * mK, massFitMax);
    fprintf(out, "# R = %.4f (%s background)\n", R[r], rNames[r].Data());
    fprintf(out, "%-14s %-14s %6s %6s %18s\n", "y", "pT [GeV/c]", "N_win", "N_out", "S");
    for (int i = 1; i <= nYBins; ++i) {
      for (int j = 1; j <= nPtBins; ++j) {
        fprintf(out, "%5.2f to %5.2f %5.3f-%5.3f    %6.0f %6.0f %8.3f +- %6.3f\n", yEdges[i - 1], yEdges[i],
                ptEdges[j - 1], ptEdges[j], h_win->GetBinContent(i, j), h_out->GetBinContent(i, j),
                h_sub->GetBinContent(i, j), h_sub->GetBinError(i, j));
      }
    }

    fprintf(out, "\n# pT bins (sum over y)\n");
    for (int j = 1; j <= nPtBins; ++j) {
      double nWin = 0, nOut = 0;
      for (int i = 1; i <= nYBins; ++i) {
        nWin += h_win->GetBinContent(i, j);
        nOut += h_out->GetBinContent(i, j);
      }
      fprintf(out, "pT %5.3f-%5.3f GeV/c  %6.0f %6.0f %8.3f +- %6.3f\n", ptEdges[j - 1], ptEdges[j], nWin,
              nOut, nWin - R[r] * nOut, std::sqrt(nWin + R[r] * R[r] * nOut));
    }
    fprintf(out, "\n# y bins (sum over pT)\n");
    for (int i = 1; i <= nYBins; ++i) {
      double nWin = 0, nOut = 0;
      for (int j = 1; j <= nPtBins; ++j) {
        nWin += h_win->GetBinContent(i, j);
        nOut += h_out->GetBinContent(i, j);
      }
      fprintf(out, "y %5.2f to %5.2f       %6.0f %6.0f %8.3f +- %6.3f\n", yEdges[i - 1], yEdges[i], nWin,
              nOut, nWin - R[r] * nOut, std::sqrt(nWin + R[r] * R[r] * nOut));
    }
    double nWinAll = h_win->Integral(), nOutAll = h_out->Integral();
    fprintf(out, "\nall                   %6.0f %6.0f %8.3f +- %6.3f\n", nWinAll, nOutAll,
            nWinAll - R[r] * nOutAll, std::sqrt(nWinAll + R[r] * R[r] * nOutAll));
    fclose(out);
  }

  // Nominal yield, S +- stat +- sys, with sys = RMS(R) * N_out (fully
  // correlated between cells).
  TH2D *h_nom = (TH2D *)h_raw->Clone("sub_yield_2d_nominal");
  h_nom->Reset();
  for (int i = 1; i <= nYBins; ++i) {
    for (int j = 1; j <= nPtBins; ++j)
      h_nom->SetBinContent(i, j, h_win->GetBinContent(i, j) - R[0] * h_out->GetBinContent(i, j));
  }
  TCanvas *c_nom = new TCanvas("c_sub_yield_2d_nominal", "", 800, 600);
  c_nom->SetRightMargin(0.15);
  h_nom->SetTitle(Form("Incoherent N_{win} - R N_{out}, R = %.4f #pm %.4f", R[0], rmsR));
  h_nom->SetZTitle("Pairs");
  h_nom->Draw("COLZ");
  TLatex cell;
  cell.SetTextAlign(22);
  cell.SetTextFont(62);
  cell.SetTextSize(0.025);
  for (int i = 1; i <= nYBins; ++i) {
    for (int j = 1; j <= nPtBins; ++j) {
      double nWin = h_win->GetBinContent(i, j);
      double nOut = h_out->GetBinContent(i, j);
      cell.DrawLatex(h_nom->GetXaxis()->GetBinCenter(i), h_nom->GetYaxis()->GetBinCenter(j),
                     Form("#splitline{  %.1f}{#pm%.1f #pm%.2f}", nWin - R[0] * nOut,
                          std::sqrt(nWin + R[0] * R[0] * nOut), rmsR * nOut));
    }
  }
  TLatex legend;
  legend.SetNDC();
  legend.SetTextSize(0.03);
  legend.DrawLatex(0.12, 0.02, "S #pm stat #pm sys (background shape)");
  c_nom->Print("sub_yield_2d_nominal.pdf");

  FILE *out = fopen("sub_yield_2d_nominal.txt", "w");
  fprintf(out, "# Incoherent background-subtracted yield, S = N_win - R * N_out, stat^2 = N_win + R^2 N_out\n");
  fprintf(out, "# R = %.4f (exppower); sys = RMS(R) * N_out, RMS(R) = %.4f across", R[0], rmsR);
  for (int r = 0; r < nR; ++r)
    fprintf(out, " %s %.4f", rNames[r].Data(), R[r]);
  fprintf(out, "\n");
  fprintf(out, "%-14s %-14s %6s %6s %8s %8s %8s\n", "y", "pT [GeV/c]", "N_win", "N_out", "S", "stat", "sys");
  for (int i = 1; i <= nYBins; ++i) {
    for (int j = 1; j <= nPtBins; ++j) {
      double nWin = h_win->GetBinContent(i, j);
      double nOut = h_out->GetBinContent(i, j);
      fprintf(out, "%5.2f to %5.2f %5.3f-%5.3f    %6.0f %6.0f %8.3f %8.3f %8.3f\n", yEdges[i - 1], yEdges[i],
              ptEdges[j - 1], ptEdges[j], nWin, nOut, nWin - R[0] * nOut, std::sqrt(nWin + R[0] * R[0] * nOut),
              rmsR * nOut);
    }
  }
  fprintf(out, "\n# pT bins (sum over y)\n");
  for (int j = 1; j <= nPtBins; ++j) {
    double nWin = 0, nOut = 0;
    for (int i = 1; i <= nYBins; ++i) {
      nWin += h_win->GetBinContent(i, j);
      nOut += h_out->GetBinContent(i, j);
    }
    fprintf(out, "pT %5.3f-%5.3f GeV/c  %6.0f %6.0f %8.3f %8.3f %8.3f\n", ptEdges[j - 1], ptEdges[j], nWin, nOut,
            nWin - R[0] * nOut, std::sqrt(nWin + R[0] * R[0] * nOut), rmsR * nOut);
  }
  fprintf(out, "\n# y bins (sum over pT)\n");
  for (int i = 1; i <= nYBins; ++i) {
    double nWin = 0, nOut = 0;
    for (int j = 1; j <= nPtBins; ++j) {
      nWin += h_win->GetBinContent(i, j);
      nOut += h_out->GetBinContent(i, j);
    }
    fprintf(out, "y %5.2f to %5.2f       %6.0f %6.0f %8.3f %8.3f %8.3f\n", yEdges[i - 1], yEdges[i], nWin, nOut,
            nWin - R[0] * nOut, std::sqrt(nWin + R[0] * R[0] * nOut), rmsR * nOut);
  }
  double nWinAll = h_win->Integral(), nOutAll = h_out->Integral();
  fprintf(out, "\nall                   %6.0f %6.0f %8.3f %8.3f %8.3f\n", nWinAll, nOutAll,
          nWinAll - R[0] * nOutAll, std::sqrt(nWinAll + R[0] * R[0] * nOutAll), rmsR * nOutAll);
  fclose(out);
}
