// Run from results/coherent/:   root -l -b -q 'step15_pid_efficiency.C("nominal")'
//
// STEP 15. Efficiency of the kaon PID cut (chi2_KK <= cutChi2KKMax), counted in the phi sample itself.
//
// The coherent kaons are slow (p = 0.1 - 0.3 GeV/c), where the kaon dE/dx band is far from all
// others. A real kaon pair that fails the cut would sit just above it. So take the coherent
// selection WITHOUT the PID cut and count, in the phi mass window:
//     nPass = pairs with chi2_KK <= cut
//     nGap  = pairs with cut < chi2_KK <= 60       (kaon pairs lost by the cut would be here)
//     nLost = nGap - background expected in the gap, not below 0
//     eps_PID = nPass / (nPass + nLost)
// The one-sided binomial (Clopper-Pearson) lower limit is computed from the raw counts nPass and
// nGap (no background subtracted), so it is conservative.
// chi2_KK is the corrected one: sum of (nSigmaKaon - shift(p))^2 of the two tracks.
//
// Why 60: the tuple keeps only pairs with RAW chi2_KK < 100. With the shift of up to 1.6 per
// track, the corrected chi2_KK is complete up to about 60.
//
// Background in the gap, from data: the pairs above the window are scaled to the window with
// the ratio of the two samples at chi2_KK > 60, where there are no kaon pairs. With the nominal
// cuts the gap is empty, so nothing is subtracted and eps_PID = 1.
//
// Raw pair counts (no pileup weight): the limit is a binomial one.
// The embedding dE/dx is not used: the MC efficiency of step 14 has no PID cut.
//
// Reads
//   inputPhiData                                                    tree uls_data
//   output/<variation>/nsigma_kaon_shift/nsigma_kaon_shift.root     hMeanNSigmaKaon (step 2)
// Writes, in output/<variation>/pid_efficiency/
//   pid_efficiency.root   TParameter eps_pid, eps_pid_raw (no background subtracted), eps_pid_lower68,
//                         eps_pid_lower95; TH1D chi2_window, chi2_above
//   pid_efficiency.pdf/.png, pid_efficiency.txt
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "Math/QuantFuncMathCore.h"
#include <cmath>
#include <algorithm>
#include <cstdio>
#include "TParameter.h"
#include "cuts.h"
#include "inputs.h"

void step15_pid_efficiency(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pid_efficiency");

    // ---------------------------------------------------------------------------------
    // Cuts: the coherent selection of step 4 (cuts.h), without the PID cut
    // ---------------------------------------------------------------------------------
    const double massLow = fitMassMin, massHigh = 1.2;   // GeV/c^2, mass range of the tuple
    const double windowLow = cutMassWindowLow, windowHigh = cutMassWindowHigh; // GeV/c^2, phi mass window
    const double vzCentre = cutVzCentre, vzHalfWidth = cutVzHalfWidth;         // cm
    const double vrMax = cutVrMax;                       // cm
    const int nHitsMin = cutNHitsMin;
    const double pairYMax = cutPairYMax;
    const double pairPtMax = cutPairPtMax; // GeV/c, coherent

    const double chi2Cut = cutChi2KKMax; // the PID cut
    const double chi2GapMax = 60;        // the corrected chi2_KK is complete up to here

    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open(inputPhiData);
    TTree *tree = (TTree *)dataFile->Get("uls_data");

    TFile *shiftFile = TFile::Open("output/" + variation + "/nsigma_kaon_shift/nsigma_kaon_shift.root");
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
    // Histograms and counters. chi2_KK above 100 goes into the last bin (overflow shown).
    // ---------------------------------------------------------------------------------
    TH1::AddDirectory(false);
    const int nChi2Bins = 42;
    TH1D *windowHist = new TH1D("chi2_window", ";corrected #chi^{2}_{KK};pairs / 2.5", nChi2Bins, 0, 105);
    TH1D *aboveHist = new TH1D("chi2_above", ";corrected #chi^{2}_{KK};pairs / 2.5", nChi2Bins, 0, 105);
    windowHist->Sumw2();
    aboveHist->Sumw2();

    // Index: 0 = chi2 <= 15, 1 = 15 < chi2 <= 60 (the gap), 2 = chi2 > 60
    double nWindow[3] = {}, nAbove[3] = {};

    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);

        // Coherent selection without the PID cut
        if (!passBbcVeto(bbcEast != 0, bbcWest != 0)) continue; // BBC veto (cutBbcVeto in cuts.h)
        if (cutRequireNPrim2 && nPrimary != 2) continue;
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

        int chi2Class = chi2KK <= chi2Cut ? 0 : (chi2KK <= chi2GapMax ? 1 : 2);
        double chi2Shown = std::min(chi2KK, 104.0); // everything above 100 in the last bin

        if (mass > windowLow && mass < windowHigh)
        {
            windowHist->Fill(chi2Shown);
            nWindow[chi2Class]++;
        }
        else if (mass >= windowHigh)
        {
            aboveHist->Fill(chi2Shown);
            nAbove[chi2Class]++;
        }
    }

    // ---------------------------------------------------------------------------------
    // Efficiency and its one-sided lower limits
    //     lower limit at confidence level CL: the efficiency below which nPass or more
    //     passes out of nTotal would happen with probability less than 1 - CL
    // ---------------------------------------------------------------------------------
    double nPass = nWindow[0];
    double nTotal = nWindow[0] + nWindow[1];
    double eff = nPass / nTotal;
    double lower68 = ROOT::Math::beta_quantile(1 - 0.68, nPass, nTotal - nPass + 1);
    double lower95 = ROOT::Math::beta_quantile(1 - 0.95, nPass, nTotal - nPass + 1);

    // Background expected in the gap of the window: scale the pairs above the window with the
    // ratio of the two samples at chi2 > 60 (no kaon pairs there)
    double scale = nAbove[2] > 0 ? nWindow[2] / nAbove[2] : 0;
    double bkgInGap = scale * nAbove[1];
    double bkgBelowCut = scale * nAbove[0]; // not a background estimate: the pairs above the window with chi2 <= 15 are kaons too

    // Kaon pairs lost by the cut: the gap minus its expected background, not below 0.
    double nLost = nWindow[1] - bkgInGap;
    if (nLost < 0) nLost = 0;
    double effRaw = eff;             // nPass / (nPass + nGap), no background subtracted
    eff = nPass / (nPass + nLost);   // THE efficiency

    FILE *out = fopen(outDir + "pid_efficiency.txt", "w");
    fprintf(out, "# Coherent PID efficiency, variation %s: count in the phi sample (raw pairs, no PID cut applied)\n", variation.Data());
    fprintf(out, "# corrected chi2_KK              <= %.0f    %.0f - %.0f     > %.0f\n", chi2Cut, chi2Cut, chi2GapMax, chi2GapMax);
    fprintf(out, "mass window %.2f - %.2f        %5.0f      %5.0f      %5.0f\n", windowLow, windowHigh, nWindow[0], nWindow[1], nWindow[2]);
    fprintf(out, "above the window, %.2f - %.2f   %5.0f      %5.0f      %5.0f\n", windowHigh, massHigh, nAbove[0], nAbove[1], nAbove[2]);
    fprintf(out, "\nraw count: %.0f / %.0f = %.4f\n", nPass, nTotal, effRaw);
    fprintf(out, "one-sided lower limit (raw counts): %.4f at 68%% CL, %.4f at 95%% CL\n", lower68, lower95);
    fprintf(out, "background expected in the gap of the window: %.2f pairs (scale %.4f = window / above at chi2 > %.0f)\n", bkgInGap, scale, chi2GapMax);
    fprintf(out, "kaon pairs lost by the cut: %.0f - %.2f = %.2f (not below 0)\n", nWindow[1], bkgInGap, nLost);
    fprintf(out, "efficiency of chi2_KK <= %.0f = %.0f / (%.0f + %.2f) = %.4f\n", chi2Cut, nPass, nPass, nLost, eff);
    fclose(out);
    printf("efficiency = %.4f (raw count %.0f / %.0f = %.4f); lower limit %.4f (68%% CL), %.4f (95%% CL); background expected in the gap: %.2f\n", eff, nPass,
           nTotal, effRaw, lower68, lower95, bkgInGap);

    // ---------------------------------------------------------------------------------
    // Plot
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 900, 650);
    canvas->SetLogy();
    canvas->SetLeftMargin(0.11);
    canvas->SetRightMargin(0.04);
    canvas->SetTopMargin(0.05);

    aboveHist->SetLineColor(kGray + 2);
    aboveHist->SetFillColor(kGray);
    aboveHist->SetMinimum(0.3);
    aboveHist->SetMaximum(3e5);
    aboveHist->Draw("hist");
    windowHist->SetMarkerStyle(20);
    windowHist->SetMarkerColor(kBlue + 1);
    windowHist->SetLineColor(kBlue + 1);
    windowHist->Draw("E1 same");

    TLine *cutLine = new TLine(chi2Cut, 0.3, chi2Cut, 300);
    cutLine->SetLineColor(kRed + 1);
    cutLine->SetLineWidth(2);
    cutLine->Draw();
    TLine *gapLine = new TLine(chi2GapMax, 0.3, chi2GapMax, 300);
    gapLine->SetLineColor(kRed + 1);
    gapLine->SetLineStyle(2);
    gapLine->Draw();

    TLegend *legend = new TLegend(0.50, 0.52, 0.94, 0.64);
    legend->SetBorderSize(0);
    legend->AddEntry(windowHist, Form("Mass window %.2f-%.2f GeV/c^{2}", windowLow, windowHigh), "lp");
    legend->AddEntry(aboveHist, Form("Above the window, %.2f-%.1f GeV/c^{2}", windowHigh, massHigh), "f");
    legend->Draw();

    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.030);
    text.DrawLatex(0.15, 0.90, Form("Coherent #phi #rightarrow K^{+}K^{-} data, ULS, raw pairs: p_{T}^{KK} #leq %g GeV/c, |y| < %g, N_{prim} = 2,", pairPtMax, pairYMax));
    text.DrawLatex(0.15, 0.86, Form("BBC veto, |V_{z}-(%g)| #leq %g cm, V_{r} #leq %g cm, N_{hits} #geq %d; NO PID cut (tuple: raw #chi^{2}_{KK} < 100)", vzCentre, vzHalfWidth, vrMax, nHitsMin));
    text.DrawLatex(0.15, 0.81, Form("Solid line: cut #chi^{2}_{KK} #leq %.0f. Dashed: %.0f, the corrected #chi^{2}_{KK} is complete below it. Last bin: > 100.", chi2Cut, chi2GapMax));
    text.DrawLatex(0.15, 0.76, Form("Window: %.0f pairs #leq %.0f, %.0f pairs in %.0f-%.0f, %.0f pairs > %.0f", nWindow[0], chi2Cut, nWindow[1], chi2Cut, chi2GapMax, nWindow[2], chi2GapMax));
    text.DrawLatex(0.15, 0.71, Form("#varepsilon_{PID} = %.3f (raw count %.0f / %.0f);  lower limit %.3f (68%% CL), %.3f (95%% CL)", eff, nPass, nTotal, lower68, lower95));
    text.DrawLatex(0.15, 0.66, Form("Background expected in the window at %.0f-%.0f: %.1f pairs (above-window pairs scaled at #chi^{2}_{KK} > %.0f)", chi2Cut, chi2GapMax, bkgInGap, chi2GapMax));

    canvas->Print(outDir + "pid_efficiency.pdf");
    canvas->Print(outDir + "pid_efficiency.png");

    TFile *outFile = TFile::Open(outDir + "pid_efficiency.root", "RECREATE");
    TParameter<double>("eps_pid", eff).Write();
    TParameter<double>("eps_pid_raw", effRaw).Write();
    TParameter<double>("eps_pid_lower68", lower68).Write();
    TParameter<double>("eps_pid_lower95", lower95).Write();
    windowHist->Write();
    aboveHist->Write();
    outFile->Close();
}
