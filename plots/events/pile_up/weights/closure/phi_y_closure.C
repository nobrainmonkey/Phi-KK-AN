// Run from plots/events/pile_up/weights/closure/ after ../pileup_weight.C(45):
//     root -l -b -q phi_y_closure.C
//
// Cross-check of the pileup weight versus pair rapidity, on the phi candidates in the mass
// window (nominal selections, |vz + 5| <= 45 cm), coherent and incoherent separately, in the
// analysis y bins.
//
// For every pair:  w = same-half ? w_same_half(|vz + 5|) : 1     (../pileup_weight_vz45.root)
// Per y bin:       <w> = (sum of w) / (number of pairs)          the in-time fraction of the bin
//
// Output:
//   phi_y_same_half.pdf   top: fraction of same-half pairs per y bin
//                         bottom: pileup correction 1 - <w>; the same with the all-pairs map
//                         (no topology); and the vz-tail fraction (pairs with 45 < |vz + 5|
//                         and |vz| <= 100 over all pairs), a pileup indicator independent of the weight
//   phi_y_shape.pdf       incoherent dS_win/dy before and after (S_win * <w>), normalized to unit area
//   phi_y_absolute.pdf    the same, not normalized, with the change of every bin
// S_win and its error per y bin are the nominal mass-fit yields, copied from
// plots/signal/{coherent,incoherent}/differential/*_differential.C.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void phi_y_closure(TString input_file = "../../../../../data/phi-kk-mudst.root")
{
    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    const char *sampleName[2] = {"Coherent", "Incoherent"}; // sample 0, 1

    // Analysis y bins.
    const int nYBins[2] = {3, 5};
    double yEdges[2][6] = {{-0.5, -0.25, 0.25, 0.5}, {-0.5, -0.3, -0.1, 0.1, 0.3, 0.5}};

    // Nominal S_win and its statistical error per y bin (unweighted mass fits).
    double sWin[2][5] = {{10.642, 13.523, 20.311}, {57.037, 46.182, 44.414, 49.024, 55.201}};
    double sWinErr[2][5] = {{3.384, 4.039, 4.670}, {7.930, 7.092, 6.915, 7.368, 7.801}};

    // Pileup weights.
    TFile weightFile("../pileup_weight_vz45.root");
    TH1D *wSameHalf = (TH1D *)weightFile.Get("w_same_half"); // same-half pairs (nominal)
    TH1D *inTimeAll = (TH1D *)weightFile.Get("in_time_all"); // all pairs, no topology (comparison)

    // Kaon PID calibration: mean nSigmaKaon versus momentum, subtracted before the chi2 cut.
    TFile *calibrationFile = TFile::Open("../../../../track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *nSigmaKaonShift = (TH1D *)calibrationFile->Get("hMeanNSigmaKaon");
    double shiftPMin = nSigmaKaonShift->GetBinCenter(1);
    double shiftPMax = nSigmaKaonShift->GetBinCenter(nSigmaKaonShift->GetNbinsX());

    // ---------------------------------------------------------------------------------
    // Tree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(input_file);
    TTree *tree = (TTree *)file->Get("uls_data");
    Double_t vx, vy, vz, mass, pairPt, pairY, pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2, chi2Pion;
    UShort_t bbcEast, bbcWest, nHits1, nHits2, nCrossCm, nWestOnly, nEastOnly;
    UInt_t nPrimary;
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
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nSigmaKaon1);
    tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nSigmaKaon2);
    tree->SetBranchAddress("uls_phi_x2pipi", &chi2Pion);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    // Counters per sample and y bin.
    double nInWindow[2][5] = {};   // pairs with |vz + 5| <= 45
    double nSameHalf[2][5] = {};   // of those, same-half pairs
    double sumW[2][5] = {};        // sum of w
    double sumW2[2][5] = {};       // sum of w^2
    double sumWAllMap[2][5] = {};  // sum of the all-pairs map value (no topology)
    double nTail[2][5] = {};       // pairs with 45 < |vz + 5| and |vz| <= 100
    double nAllVz[2][5] = {};      // all pairs with |vz| <= 100

    // ---------------------------------------------------------------------------------
    // Loop over the phi candidates
    // ---------------------------------------------------------------------------------
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);

        // Event and track selection.
        if (bbcEast != 0 || bbcWest != 0) continue;   // BBC veto
        if (nPrimary != 2) continue;                  // exactly two primary tracks
        if (nHits1 < 20 || nHits2 < 20) continue;     // track quality
        if (std::hypot(vx, vy) > 5) continue;         // transverse vertex
        if (std::abs(vz) > 100) continue;             // loose vz, for the tail fraction
        if (std::abs(pairY) >= 0.5) continue;         // pair rapidity
        if (mass <= 1.00 || mass >= 1.04) continue;   // phi mass window

        // Kaon PID: chi2 of the two shifted nSigmaKaon values.
        double p1 = pt1 * std::cosh(eta1);
        double p2 = pt2 * std::cosh(eta2);
        if (p1 < shiftPMin) p1 = shiftPMin;
        if (p1 > shiftPMax) p1 = shiftPMax;
        if (p2 < shiftPMin) p2 = shiftPMin;
        if (p2 > shiftPMax) p2 = shiftPMax;
        double corrected1 = nSigmaKaon1 - nSigmaKaonShift->Interpolate(p1);
        double corrected2 = nSigmaKaon2 - nSigmaKaonShift->Interpolate(p2);
        double chi2Kaon = corrected1 * corrected1 + corrected2 * corrected2;

        // Coherent or incoherent selection.
        int sample = -1;
        if (pairPt <= 0.1 && chi2Kaon <= 15 && pt1 <= 0.2 && pt2 <= 0.2) sample = 0;
        if (pairPt > 0.3 && pairPt < 0.9 && chi2Kaon <= 10 && chi2Pion >= 15) sample = 1;
        if (sample < 0) continue;

        // y bin of the pair.
        int yBin = -1;
        for (int k = 0; k < nYBins[sample]; k++)
        {
            if (pairY >= yEdges[sample][k] && pairY < yEdges[sample][k + 1]) yBin = k;
        }
        if (yBin < 0) continue;

        // vz tail (outside the nominal window): only counted.
        nAllVz[sample][yBin]++;
        if (std::abs(vz + 5) > 45)
        {
            nTail[sample][yBin]++;
            continue;
        }

        // Pileup weight inside the nominal window.
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        double w = 1;
        if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz + 5)));

        nInWindow[sample][yBin]++;
        if (sameHalf) nSameHalf[sample][yBin]++;
        sumW[sample][yBin] += w;
        sumW2[sample][yBin] += w * w;
        sumWAllMap[sample][yBin] += inTimeAll->GetBinContent(inTimeAll->FindBin(std::abs(vz + 5)));
    }

    // ---------------------------------------------------------------------------------
    // Per y bin: fractions, <w>, and dS_win/dy before and after
    // ---------------------------------------------------------------------------------
    TH1D *sameHalfFraction[2], *correction[2], *correctionAllMap[2], *tailFraction[2], *before[2], *after[2];
    double totalPairs[2] = {0, 0};
    for (int sample = 0; sample < 2; sample++)
    {
        int nb = nYBins[sample];
        sameHalfFraction[sample] = new TH1D(Form("same_half_fraction_%d", sample), "", nb, yEdges[sample]);
        correction[sample] = new TH1D(Form("correction_%d", sample), "", nb, yEdges[sample]);
        correctionAllMap[sample] = new TH1D(Form("correction_all_map_%d", sample), "", nb, yEdges[sample]);
        tailFraction[sample] = new TH1D(Form("tail_fraction_%d", sample), "", nb, yEdges[sample]);
        before[sample] = new TH1D(Form("before_%d", sample), "", nb, yEdges[sample]);
        after[sample] = new TH1D(Form("after_%d", sample), "", nb, yEdges[sample]);

        for (int k = 0; k < nb; k++)
        {
            double n = nInWindow[sample][k];
            totalPairs[sample] += n;
            double width = yEdges[sample][k + 1] - yEdges[sample][k];

            // Same-half fraction, binomial error (with a floor near 0 or 1).
            double fSame = nSameHalf[sample][k] / n;
            double fSameErr = sqrt(std::max(fSame * (1 - fSame), 0.25 / n) / n);

            // Mean weight and its error (spread of w over sqrt(N)).
            double meanW = sumW[sample][k] / n;
            double rmsW = sqrt(std::max(sumW2[sample][k] / n - meanW * meanW, 0.));
            double meanWErr = rmsW / sqrt(n);

            // Mean of the all-pairs map.
            double meanWAllMap = sumWAllMap[sample][k] / n;

            // vz-tail fraction, binomial error.
            double fTail = nTail[sample][k] / nAllVz[sample][k];
            double fTailErr = sqrt(std::max(fTail * (1 - fTail), 0.25 / nAllVz[sample][k]) / nAllVz[sample][k]);

            sameHalfFraction[sample]->SetBinContent(k + 1, fSame);
            sameHalfFraction[sample]->SetBinError(k + 1, fSameErr);
            correction[sample]->SetBinContent(k + 1, 1 - meanW);
            correction[sample]->SetBinError(k + 1, meanWErr);
            correctionAllMap[sample]->SetBinContent(k + 1, 1 - meanWAllMap);
            tailFraction[sample]->SetBinContent(k + 1, fTail);
            tailFraction[sample]->SetBinError(k + 1, fTailErr);

            // dS_win/dy before and after the pileup correction.
            before[sample]->SetBinContent(k + 1, sWin[sample][k] / width);
            before[sample]->SetBinError(k + 1, sWinErr[sample][k] / width);
            after[sample]->SetBinContent(k + 1, sWin[sample][k] * meanW / width);
            after[sample]->SetBinError(k + 1, sWinErr[sample][k] * meanW / width);

            printf("%s y [%5.2f,%5.2f): %3.0f pairs, same-half %.2f, <w> %.3f, S_win %6.2f +- %5.2f -> in-time %6.2f +- %5.2f\n",
                   sampleName[sample], yEdges[sample][k], yEdges[sample][k + 1], n, fSame, meanW, sWin[sample][k], sWinErr[sample][k],
                   sWin[sample][k] * meanW, sWinErr[sample][k] * meanW);
        }
    }

    // ---------------------------------------------------------------------------------
    // Plot 1: same-half fraction (top) and pileup correction (bottom) versus y
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *c1 = new TCanvas("c1", "", 1200, 900);
    c1->Divide(2, 2);
    for (int sample = 0; sample < 2; sample++)
    {
        c1->cd(sample + 1);
        sameHalfFraction[sample]->SetTitle(Form("%s #phi, mass window;y_{KK};Same-half fraction", sampleName[sample]));
        sameHalfFraction[sample]->SetMinimum(0);
        sameHalfFraction[sample]->SetMaximum(1.15);
        sameHalfFraction[sample]->SetMarkerStyle(20);
        sameHalfFraction[sample]->SetLineColor(kBlack);
        sameHalfFraction[sample]->Draw("E1");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.04);
        text.DrawLatex(0.14, 0.84, Form("%.0f pairs, |v_{z} + 5| #leq 45 cm", totalPairs[sample]));

        c1->cd(sample + 3);
        correction[sample]->SetTitle(Form("%s #phi, mass window;y_{KK};Fraction", sampleName[sample]));
        correction[sample]->SetMinimum(0);
        correction[sample]->SetMaximum(0.40);
        correction[sample]->SetMarkerStyle(21);
        correction[sample]->SetMarkerColor(kRed + 1);
        correction[sample]->SetLineColor(kRed + 1);
        correctionAllMap[sample]->SetLineColor(kBlue + 1);
        correctionAllMap[sample]->SetLineStyle(2);
        correctionAllMap[sample]->SetLineWidth(2);
        tailFraction[sample]->SetMarkerStyle(24);
        tailFraction[sample]->SetMarkerColor(kGreen + 2);
        tailFraction[sample]->SetLineColor(kGreen + 2);
        correction[sample]->Draw("E1");
        correctionAllMap[sample]->Draw("HIST SAME");
        tailFraction[sample]->Draw("E1 SAME");
        TLegend *legend = new TLegend(0.14, 0.68, 0.70, 0.88);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(correction[sample], "pileup correction 1 - #LTw#GT, same-half weight", "lp");
        legend->AddEntry(correctionAllMap[sample], "pileup correction, all-pairs map", "l");
        legend->AddEntry(tailFraction[sample], "v_{z} tail: 45 < |v_{z}+5|, |v_{z}| #leq 100 cm", "lp");
        legend->Draw();
    }
    c1->Print("phi_y_same_half.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 2: incoherent shape, before and after, each normalized to unit area
    // ---------------------------------------------------------------------------------
    int inc = 1; // incoherent
    TH1D *beforeShape = (TH1D *)before[inc]->Clone("before_shape");
    TH1D *afterShape = (TH1D *)after[inc]->Clone("after_shape");
    beforeShape->Scale(1. / beforeShape->Integral("width"));
    afterShape->Scale(1. / afterShape->Integral("width"));
    TCanvas *c2 = new TCanvas("c2", "", 800, 600);
    beforeShape->SetTitle("Incoherent #phi, uncorrected for efficiency;y_{KK};(1/S_{win}) dS_{win}/dy");
    beforeShape->SetMinimum(0);
    beforeShape->SetMaximum(1.8);
    beforeShape->SetMarkerStyle(24);
    beforeShape->SetLineColor(kBlack);
    afterShape->SetMarkerStyle(21);
    afterShape->SetMarkerColor(kRed + 1);
    afterShape->SetLineColor(kRed + 1);
    beforeShape->Draw("E1");
    afterShape->Draw("E1 SAME");
    TLegend *legend2 = new TLegend(0.14, 0.74, 0.70, 0.88);
    legend2->SetBorderSize(0);
    legend2->SetFillStyle(0);
    legend2->AddEntry(beforeShape, "S_{win}, before pileup correction", "lp");
    legend2->AddEntry(afterShape, "S_{win} #times #LTw#GT, after", "lp");
    legend2->Draw();
    c2->Print("phi_y_shape.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 3: incoherent dS_win/dy before and after, not normalized, with the change per bin
    // ---------------------------------------------------------------------------------
    TCanvas *c3 = new TCanvas("c3", "", 800, 600);
    double top = 0;
    for (int b = 1; b <= before[inc]->GetNbinsX(); b++)
    {
        double high = before[inc]->GetBinContent(b) + before[inc]->GetBinError(b);
        if (high > top) top = high;
    }
    before[inc]->SetTitle("Incoherent #phi, uncorrected for efficiency;y_{KK};dS_{win}/dy");
    before[inc]->SetMinimum(0);
    before[inc]->SetMaximum(1.6 * top);
    before[inc]->SetMarkerStyle(24);
    before[inc]->SetLineColor(kBlack);
    after[inc]->SetMarkerStyle(21);
    after[inc]->SetMarkerColor(kRed + 1);
    after[inc]->SetLineColor(kRed + 1);
    before[inc]->Draw("E1");
    after[inc]->Draw("E1 SAME");
    TLegend *legend3 = new TLegend(0.14, 0.76, 0.70, 0.88);
    legend3->SetBorderSize(0);
    legend3->SetFillStyle(0);
    legend3->AddEntry(before[inc], "S_{win}, before pileup correction", "lp");
    legend3->AddEntry(after[inc], "S_{win} #times #LTw#GT, after", "lp");
    legend3->Draw();

    TLatex change;
    change.SetTextAlign(21);
    change.SetTextSize(0.038);
    change.SetTextColor(kRed + 1);
    double totalBefore = 0, totalAfter = 0;
    for (int b = 1; b <= before[inc]->GetNbinsX(); b++)
    {
        double percent = 100 * (after[inc]->GetBinContent(b) / before[inc]->GetBinContent(b) - 1);
        change.DrawLatex(before[inc]->GetBinCenter(b), before[inc]->GetBinContent(b) + before[inc]->GetBinError(b) + 0.03 * top,
                         Form("%+.1f%%", percent));
        totalBefore += before[inc]->GetBinContent(b) * before[inc]->GetBinWidth(b);
        totalAfter += after[inc]->GetBinContent(b) * after[inc]->GetBinWidth(b);
    }
    TLatex totalText;
    totalText.SetNDC();
    totalText.SetTextSize(0.035);
    totalText.DrawLatex(0.14, 0.71, Form("all |y| < 0.5: S_{win} %.1f #rightarrow %.1f (%+.1f%%)", totalBefore, totalAfter,
                                         100 * (totalAfter / totalBefore - 1)));
    printf("incoherent, all |y| < 0.5: S_win %.1f -> %.1f (%+.1f%%)\n", totalBefore, totalAfter, 100 * (totalAfter / totalBefore - 1));
    c3->Print("phi_y_absolute.pdf");
}
