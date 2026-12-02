#include "TCanvas.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"

// Run from plots/signal/differential_yields:
//   root -l -b -q 'differential_yields.C'
// Uncorrected differential yields dS_win/dpT and dS_win/dy of the coherent and
// incoherent candidates, from the nominal fits (q^a e^{-bq} background).
// Values are copied from the printout of
//   ../coherent/differential/coherent_differential.C
//   ../incoherent/differential/incoherent_differential.C
// (tab:coh_diff_yields and tab:incoh_diff_yields in the analysis note).
// Error bars: statistical; boxes: RMS over the four background shapes.

// Fill a yield histogram and its systematic box histogram, divided by the bin
// width.
void FillYield(TH1D *h, TH1D *hSyst, double *s, double *stat, double *syst){
  for (int k = 1; k <= h->GetNbinsX(); ++k) {
    double width = h->GetBinWidth(k);
    h->SetBinContent(k, s[k - 1] / width);
    h->SetBinError(k, stat[k - 1] / width);
    hSyst->SetBinContent(k, s[k - 1] / width);
    hSyst->SetBinError(k, syst[k - 1] / width);
  }
}

void differential_yields() {
  gStyle->SetOptStat(0);

  // Coherent: S_win, statistical error, background-shape RMS.
  const int nCohPt = 4, nCohY = 3;
  double cohPtEdges[nCohPt + 1] = {0, 0.03, 0.05, 0.07, 0.10};
  double cohPt[nCohPt] = {9.85, 14.23, 16.59, 3.54};
  double cohPtStat[nCohPt] = {3.23, 4.00, 4.27, 2.26};
  double cohPtSyst[nCohPt] = {0.22, 0.43, 0.44, 0.42};
  double cohYEdges[nCohY + 1] = {-0.5, -0.25, 0.25, 0.5};
  double cohY[nCohY] = {10.64, 13.52, 20.31};
  double cohYStat[nCohY] = {3.38, 4.04, 4.67};
  double cohYSyst[nCohY] = {0.26, 0.72, 0.44};

  // Incoherent: S_win, statistical error, background-shape RMS.
  const int nIncPt = 7, nIncY = 5;
  double incPtEdges[nIncPt + 1] = {0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9};
  double incPt[nIncPt] = {36.43, 44.29, 39.99, 41.54, 35.12, 27.20, 27.02};
  double incPtStat[nIncPt] = {6.30, 6.79, 6.71, 6.66, 6.43, 5.43, 5.50};
  double incPtSyst[nIncPt] = {0.13, 0.09, 0.38, 0.06, 0.30, 0.07, 0.07};
  double incYEdges[nIncY + 1] = {-0.5, -0.3, -0.1, 0.1, 0.3, 0.5};
  double incY[nIncY] = {57.04, 46.18, 44.41, 49.02, 55.20};
  double incYStat[nIncY] = {7.93, 7.09, 6.92, 7.37, 7.80};
  double incYSyst[nIncY] = {0.23, 0.21, 0.10, 0.21, 0.11};

  TH1D *h_coh_pt = new TH1D("coh_pt", ";p_{T}^{KK} [GeV/c];dS_{win}/dp_{T} [(GeV/c)^{-1}]", nCohPt, cohPtEdges);
  TH1D *h_coh_pt_syst = (TH1D *)h_coh_pt->Clone("coh_pt_syst");
  TH1D *h_inc_pt = new TH1D("inc_pt", ";p_{T}^{KK} [GeV/c];dS_{win}/dp_{T} [(GeV/c)^{-1}]", nIncPt, incPtEdges);
  TH1D *h_inc_pt_syst = (TH1D *)h_inc_pt->Clone("inc_pt_syst");
  TH1D *h_coh_y = new TH1D("coh_y", ";y_{KK};dS_{win}/dy", nCohY, cohYEdges);
  TH1D *h_coh_y_syst = (TH1D *)h_coh_y->Clone("coh_y_syst");
  TH1D *h_inc_y = new TH1D("inc_y", ";y_{KK};dS_{win}/dy", nIncY, incYEdges);
  TH1D *h_inc_y_syst = (TH1D *)h_inc_y->Clone("inc_y_syst");

  FillYield(h_coh_pt, h_coh_pt_syst, cohPt, cohPtStat, cohPtSyst);
  FillYield(h_inc_pt, h_inc_pt_syst, incPt, incPtStat, incPtSyst);
  FillYield(h_coh_y, h_coh_y_syst, cohY, cohYStat, cohYSyst);
  FillYield(h_inc_y, h_inc_y_syst, incY, incYStat, incYSyst);

  int cohColor = kBlue + 1, incColor = kRed + 1;
  TH1D *coh[4] = {h_coh_pt, h_coh_pt_syst, h_coh_y, h_coh_y_syst};
  TH1D *inc[4] = {h_inc_pt, h_inc_pt_syst, h_inc_y, h_inc_y_syst};
  for (int i = 0; i < 4; ++i) {
    coh[i]->SetLineColor(cohColor);
    coh[i]->SetMarkerColor(cohColor);
    coh[i]->SetMarkerStyle(20);
    inc[i]->SetLineColor(incColor);
    inc[i]->SetMarkerColor(incColor);
    inc[i]->SetMarkerStyle(21);
  }
  h_coh_pt_syst->SetFillColorAlpha(cohColor, 0.3);
  h_coh_y_syst->SetFillColorAlpha(cohColor, 0.3);
  h_inc_pt_syst->SetFillColorAlpha(incColor, 0.3);
  h_inc_y_syst->SetFillColorAlpha(incColor, 0.3);

  TLatex text;
  text.SetNDC();
  text.SetTextSize(0.035);

  // Pair pT.
  TCanvas *c_pt = new TCanvas("c_pt", "", 800, 600);
  c_pt->SetLogy();
  // Empty frame spanning both pT regions.
  TH1D *frame_pt = new TH1D("frame_pt", ";p_{T}^{KK} [GeV/c];dS_{win}/dp_{T} [(GeV/c)^{-1}]", 1, 0, 0.9);
  frame_pt->SetMinimum(10);
  frame_pt->SetMaximum(5000);
  frame_pt->Draw("AXIS");
  h_coh_pt_syst->Draw("E2 SAME");
  h_coh_pt->Draw("E1 SAME");
  h_inc_pt_syst->Draw("E2 SAME");
  h_inc_pt->Draw("E1 SAME");
  TLegend *leg_pt = new TLegend(0.55, 0.70, 0.88, 0.85);
  leg_pt->SetBorderSize(0);
  leg_pt->AddEntry(h_coh_pt, "Coherent, |y_{KK}| < 0.5", "pe");
  leg_pt->AddEntry(h_inc_pt, "Incoherent, |y_{KK}| < 0.5", "pe");
  leg_pt->Draw();
  text.DrawLatex(0.15, 0.85, "Uncorrected, nominal fit");
  text.DrawLatex(0.15, 0.80, "Boxes: background-shape RMS");
  c_pt->Print("yield_pt.pdf");

  // Pair rapidity.
  TCanvas *c_y = new TCanvas("c_y", "", 800, 600);
  h_inc_y_syst->SetMinimum(0);
  h_inc_y_syst->SetMaximum(450);
  h_inc_y_syst->Draw("E2");
  h_inc_y->Draw("E1 SAME");
  h_coh_y_syst->Draw("E2 SAME");
  h_coh_y->Draw("E1 SAME");
  TLegend *leg_y = new TLegend(0.55, 0.70, 0.88, 0.85);
  leg_y->SetBorderSize(0);
  leg_y->AddEntry(h_coh_y, "Coherent, p_{T}^{KK} < 0.1 GeV/c", "pe");
  leg_y->AddEntry(h_inc_y, "Incoherent, 0.3 < p_{T}^{KK} < 0.9 GeV/c", "pe");
  leg_y->Draw();
  text.DrawLatex(0.15, 0.85, "Uncorrected, nominal fit");
  text.DrawLatex(0.15, 0.80, "Boxes: background-shape RMS");
  c_y->Print("yield_y.pdf");
}
