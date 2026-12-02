// Run from data_analysis/PID/incoherent/PIDElectron/ (after the PIDPoss.C and PIDMCTree.C of this folder):
// VERSION WITH ELECTRON REJECTION: chi2_ee >= 10 and chi2_ee >= 2 * chi2_KK (corrected).
//     root -l -b -q PIDEffPlot.C
//
// For looking at it: the PID efficiency of the incoherent selection, bin by bin, from the MC.
//     eff_PID(bin) = sum(weight * pid_p) / sum(weight)
// over the reconstructed MC pairs that pass the incoherent selection (same cuts and the same
// phi pT weight as mc_analysis/step2_incoherent/read_minitree.C). pid_p comes from the
// friend tree pid_friend.root.
// Output: plots/pid_eff_pt.pdf/.png, plots/pid_eff_y.pdf/.png, plots/pid_eff_pt_y.pdf/.png,
//         plots/pid_eff.root

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>

void PIDEffPlot()
{
    TH1::SetDefaultSumw2(kTRUE);

    // ---------------------------------------------------------------------------------
    // Cuts and bins: copied from mc_analysis/step2_incoherent/read_minitree.C
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04;  // GeV/c^2
    const double pairPtMin = 0.3, pairPtMax = 0.9; // GeV/c, incoherent
    const double ptShapeB = 3.4298629752;          // generated pT weight: pT * exp(-b pT^2)

    const int nPtBins = 7;
    double ptEdges[nPtBins + 1] = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
    const int nYBins = 5;
    double yEdges[nYBins + 1] = {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50};

    // ---------------------------------------------------------------------------------
    // Minitree and its PID friend
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../../../../mc_analysis/efficiencies/minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");
    tree->AddFriend("pid", "pid_friend.root");

    Int_t sampleId = 0;
    Float_t w, mcPt;
    Int_t bbcEast, bbcWest;
    Int_t nPrimVertices, nStoredVertices, nPrimSum;
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;
    Int_t kpNHitsFit, kmNHitsFit;
    Float_t kpVx, kpVy, kpVz;
    Float_t rcMass, rcPt, rcY;
    Float_t pidP = 0;

    tree->SetBranchStatus("*", 0);
    for (const char *br : {"sample", "w", "mc_pt", "bbc_east", "bbc_west",
                           "n_prim_vertices", "n_stored_vertices", "n_prim_sum",
                           "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim",
                           "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz",
                           "rc_mass", "rc_pt", "rc_y", "pid_p"})
        tree->SetBranchStatus(br, 1);

    tree->SetBranchAddress("sample", &sampleId);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);
    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &kpVtxNPrim);
    tree->SetBranchAddress("rc_kp_nhits_fit", &kpNHitsFit);
    tree->SetBranchAddress("rc_km_nhits_fit", &kmNHitsFit);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    tree->SetBranchAddress("pid_p", &pidP); // plain name, not "pid.pid_p"

    // ---------------------------------------------------------------------------------
    // Histograms: selected pairs without PID ("all") and weighted with pid_p ("pass")
    // ---------------------------------------------------------------------------------
    TH1D *allPtHist = new TH1D("allPtHist", ";Pair p_{T} [GeV/c];Weighted pairs", nPtBins, ptEdges);
    TH1D *passPtHist = new TH1D("passPtHist", ";Pair p_{T} [GeV/c];Weighted pairs", nPtBins, ptEdges);
    TH1D *allYHist = new TH1D("allYHist", ";Pair y;Weighted pairs", nYBins, yEdges);
    TH1D *passYHist = new TH1D("passYHist", ";Pair y;Weighted pairs", nYBins, yEdges);
    TH2D *allPtYHist = new TH2D("allPtYHist", ";Pair p_{T} [GeV/c];Pair y", nPtBins, ptEdges, nYBins, yEdges);
    TH2D *passPtYHist = new TH2D("passPtYHist", ";Pair p_{T} [GeV/c];Pair y", nPtBins, ptEdges, nYBins, yEdges);

    double sumAll = 0, sumPass = 0;

    // ---------------------------------------------------------------------------------
    // Loop over the incoherent MC (sample == 1)
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sampleId != 1) continue;
        if (rcBoth != 1) continue;

        // Same reconstructed selection as read_minitree.C
        if (rcSameVertex != 1 || kpVtxNPrim != 2) continue;
        if (nPrimSum != 2 || nPrimVertices != nStoredVertices) continue;
        if (bbcEast != 0 || bbcWest != 0) continue;
        if (kpNHitsFit < nHitsFitMin || kmNHitsFit < nHitsFitMin) continue;
        if (std::abs(kpVz - vzCentre) > vzHalfWidth) continue;
        if (std::hypot(kpVx, kpVy) > vrMax) continue;
        if (std::abs(rcY) >= pairYMax) continue;
        if (rcMass <= massLow || rcMass >= massHigh) continue;
        if (rcPt <= pairPtMin || rcPt >= pairPtMax) continue;

        // Event weight times the generated pT shape (normalisation cancels in the ratio)
        double weight = w * mcPt * std::exp(-ptShapeB * mcPt * mcPt);

        allPtHist->Fill(rcPt, weight);
        allYHist->Fill(rcY, weight);
        allPtYHist->Fill(rcPt, rcY, weight);

        passPtHist->Fill(rcPt, weight * pidP);
        passYHist->Fill(rcY, weight * pidP);
        passPtYHist->Fill(rcPt, rcY, weight * pidP);

        sumAll += weight;
        sumPass += weight * pidP;
    }

    // ---------------------------------------------------------------------------------
    // Efficiency = pass / all. The errors are from the MC statistics only.
    // ---------------------------------------------------------------------------------
    TH1D *effPtHist = (TH1D *)passPtHist->Clone("effPtHist");
    effPtHist->Divide(passPtHist, allPtHist, 1, 1, "B");
    effPtHist->SetTitle(";Pair p_{T} [GeV/c];PID efficiency");

    TH1D *effYHist = (TH1D *)passYHist->Clone("effYHist");
    effYHist->Divide(passYHist, allYHist, 1, 1, "B");
    effYHist->SetTitle(";Pair y;PID efficiency");

    TH2D *effPtYHist = (TH2D *)passPtYHist->Clone("effPtYHist");
    effPtYHist->Divide(passPtYHist, allPtYHist, 1, 1, "B");
    effPtYHist->SetTitle(";Pair p_{T} [GeV/c];Pair y;PID efficiency");

    printf("PID efficiency, all bins together: %.4f\n", sumPass / sumAll);
    printf("\npair pT [GeV/c]    PID efficiency\n");
    for (int b = 1; b <= nPtBins; b++)
        printf("%.3f - %.3f     %.4f\n", ptEdges[b - 1], ptEdges[b], effPtHist->GetBinContent(b));
    printf("\npair y             PID efficiency\n");
    for (int b = 1; b <= nYBins; b++)
        printf("%5.2f to %5.2f     %.4f\n", yEdges[b - 1], yEdges[b], effYHist->GetBinContent(b));

    // ---------------------------------------------------------------------------------
    // Plots
    // ---------------------------------------------------------------------------------
    gSystem->mkdir("plots", true);
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".3f");

    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.032);

    TCanvas *canvas = new TCanvas("canvas", "", 800, 600);
    canvas->SetLeftMargin(0.13);
    canvas->SetRightMargin(0.04);
    canvas->SetTopMargin(0.05);

    // versus pair pT
    effPtHist->SetMinimum(0.50);
    effPtHist->SetMaximum(1.10);
    effPtHist->SetMarkerStyle(20);
    effPtHist->SetLineColor(kBlue + 1);
    effPtHist->SetMarkerColor(kBlue + 1);
    effPtHist->Draw("E1");
    text.DrawLatex(0.17, 0.89, "Incoherent #phi #rightarrow K^{+}K^{-} MC, reconstructed pairs after all cuts except PID");
    text.DrawLatex(0.17, 0.84, "PID: #chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15, #chi^{2}_{ee} #geq 10, #chi^{2}_{ee} #geq 2#chi^{2}_{KK}; TOF kaon donors");
    text.DrawLatex(0.17, 0.79, Form("eff = #Sigma w #upoint pid_p / #Sigma w; |y| < %.1f; all bins: %.4f", pairYMax, sumPass / sumAll));
    canvas->Print("plots/pid_eff_pt.pdf");
    canvas->Print("plots/pid_eff_pt.png");

    // versus pair rapidity
    effYHist->SetMinimum(0.50);
    effYHist->SetMaximum(1.10);
    effYHist->SetMarkerStyle(20);
    effYHist->SetLineColor(kBlue + 1);
    effYHist->SetMarkerColor(kBlue + 1);
    effYHist->Draw("E1");
    text.DrawLatex(0.17, 0.89, "Incoherent #phi #rightarrow K^{+}K^{-} MC, reconstructed pairs after all cuts except PID");
    text.DrawLatex(0.17, 0.84, "PID: #chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15, #chi^{2}_{ee} #geq 10, #chi^{2}_{ee} #geq 2#chi^{2}_{KK}; TOF kaon donors");
    text.DrawLatex(0.17, 0.79, Form("eff = #Sigma w #upoint pid_p / #Sigma w; %.1f < p_{T} < %.1f GeV/c; all bins: %.4f", pairPtMin, pairPtMax, sumPass / sumAll));
    canvas->Print("plots/pid_eff_y.pdf");
    canvas->Print("plots/pid_eff_y.png");

    // 2D, with the value written in each cell
    TCanvas *canvas2D = new TCanvas("canvas2D", "", 900, 650);
    canvas2D->SetLeftMargin(0.11);
    canvas2D->SetRightMargin(0.15);
    canvas2D->SetTopMargin(0.12);
    effPtYHist->SetMinimum(0.0);
    effPtYHist->SetMaximum(1.0);
    effPtYHist->SetMarkerSize(1.3);
    effPtYHist->Draw("colz text");
    text.DrawLatex(0.11, 0.95, "Incoherent #phi #rightarrow K^{+}K^{-} MC, reconstructed pairs after all cuts except PID");
    text.DrawLatex(0.11, 0.90, "eff = #Sigma w #upoint pid_p / #Sigma w; #chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15, #chi^{2}_{ee} #geq 10, #chi^{2}_{ee} #geq 2#chi^{2}_{KK}");
    canvas2D->Print("plots/pid_eff_pt_y.pdf");
    canvas2D->Print("plots/pid_eff_pt_y.png");

    // ---------------------------------------------------------------------------------
    // Output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open("plots/pid_eff.root", "RECREATE");
    allPtHist->Write();
    passPtHist->Write();
    effPtHist->Write();
    allYHist->Write();
    passYHist->Write();
    effYHist->Write();
    allPtYHist->Write();
    passPtYHist->Write();
    effPtYHist->Write();
    outFile->Close();
}
