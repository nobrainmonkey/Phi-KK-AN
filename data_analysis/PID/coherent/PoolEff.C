// Run from data_analysis/PID/coherent/ (after PoolMap.C):
//     root -l -b -q PoolEff.C
//
// Coherent PID efficiency, method 2 (cross-check), step 2 of 2: the efficiency against pair pT
// and pair rapidity, from the coherent MC and the TOF kaon map of PoolMap.C.
//
//     eff_PID(bin) = sum(weight * P) / sum(weight)
// over the reconstructed MC pairs that pass the coherent selection (same cuts, bins and pT
// weight as mc_analysis/step1_coherent/read_minitree.C). P = P(p1, p2) from the map, at the
// two reconstructed kaon momenta. A momentum below the first filled box of the map uses that box.
//
// This is NOT hooked into the MC analysis: it only makes the plots and the numbers.
// Output: pool/pool_eff_pt.pdf/.png, pool/pool_eff_y.pdf/.png, pool/pool_eff_pt_y.pdf/.png,
//         pool/pool_eff.root, pool/pool_eff.txt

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

void PoolEff()
{
    TH1::SetDefaultSumw2(kTRUE);

    // ---------------------------------------------------------------------------------
    // Cuts and bins: copied from mc_analysis/step1_coherent/read_minitree.C
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04; // GeV/c^2
    const double pairPtMax = 0.1;                 // GeV/c, coherent

    const int nPtBins = 4;
    double ptEdges[nPtBins + 1] = {0, 0.03, 0.05, 0.065, 0.10}; // GeV/c
    const int nYBins = 3;
    double yEdges[nYBins + 1] = {-0.5, -0.25, 0.25, 0.5};

    // Generated pT shape: pT * exp(-b pT^2) * [1 - c * exp(-pT^2 / (2 s^2))], coherent rho fit
    const double ptShapeB = 410.6;   // [(GeV/c)^-2]
    const double ptShapeC = 0.914;
    const double ptShapeS = 0.02053; // [GeV/c]

    // ---------------------------------------------------------------------------------
    // Inputs: the MC minitree and the map
    // ---------------------------------------------------------------------------------
    TFile *mapFile = TFile::Open("pool/pool_map.root");
    TH2D *pMap = (TH2D *)mapFile->Get("hTrackDrawP");
    // The map is empty below the first momentum box with enough donors: find that bin once
    int firstFilledBin = 1;
    while (pMap->GetBinContent(firstFilledBin, firstFilledBin) == 0) firstFilledBin++;

    TFile *file = TFile::Open("../../../mc_analysis/efficiencies/minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");

    Int_t sampleId = 0;
    Float_t w, mcPt;
    Int_t bbcEast, bbcWest;
    Int_t nPrimVertices, nStoredVertices, nPrimSum;
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;
    Int_t kpNHitsFit, kmNHitsFit;
    Float_t kpVx, kpVy, kpVz;
    Float_t rcMass, rcPt, rcY;
    Float_t kpPt, kpEta, kmPt, kmEta;

    tree->SetBranchStatus("*", 0);
    for (const char *br : {"sample", "w", "mc_pt", "bbc_east", "bbc_west",
                           "n_prim_vertices", "n_stored_vertices", "n_prim_sum",
                           "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim",
                           "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz",
                           "rc_mass", "rc_pt", "rc_y", "rc_kp_pt", "rc_kp_eta", "rc_km_pt", "rc_km_eta"})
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
    tree->SetBranchAddress("rc_kp_pt", &kpPt);
    tree->SetBranchAddress("rc_kp_eta", &kpEta);
    tree->SetBranchAddress("rc_km_pt", &kmPt);
    tree->SetBranchAddress("rc_km_eta", &kmEta);

    // ---------------------------------------------------------------------------------
    // Histograms: selected pairs without PID ("all") and weighted with P ("pass")
    // ---------------------------------------------------------------------------------
    TH1D *allPtHist = new TH1D("allPtHist", ";Pair p_{T} [GeV/c];Weighted pairs", nPtBins, ptEdges);
    TH1D *passPtHist = new TH1D("passPtHist", ";Pair p_{T} [GeV/c];Weighted pairs", nPtBins, ptEdges);
    TH1D *allYHist = new TH1D("allYHist", ";Pair y;Weighted pairs", nYBins, yEdges);
    TH1D *passYHist = new TH1D("passYHist", ";Pair y;Weighted pairs", nYBins, yEdges);
    TH2D *allPtYHist = new TH2D("allPtYHist", ";Pair p_{T} [GeV/c];Pair y", nPtBins, ptEdges, nYBins, yEdges);
    TH2D *passPtYHist = new TH2D("passPtYHist", ";Pair p_{T} [GeV/c];Pair y", nPtBins, ptEdges, nYBins, yEdges);

    double sumAll = 0, sumPass = 0;

    // ---------------------------------------------------------------------------------
    // Loop over the coherent MC (sample == 0)
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sampleId != 0) continue;
        if (rcBoth != 1) continue;

        // Same reconstructed selection as step1_coherent/read_minitree.C
        if (rcSameVertex != 1 || kpVtxNPrim != 2) continue;
        if (nPrimSum != 2 || nPrimVertices != nStoredVertices) continue;
        if (bbcEast != 0 || bbcWest != 0) continue;
        if (kpNHitsFit < nHitsFitMin || kmNHitsFit < nHitsFitMin) continue;
        if (std::abs(kpVz - vzCentre) > vzHalfWidth) continue;
        if (std::hypot(kpVx, kpVy) > vrMax) continue;
        if (std::abs(rcY) >= pairYMax) continue;
        if (rcMass <= massLow || rcMass >= massHigh) continue;
        if (rcPt > pairPtMax) continue;

        // Event weight times the generated pT shape (the normalisation cancels in the ratio)
        double dip = 1 - ptShapeC * std::exp(-mcPt * mcPt / (2 * ptShapeS * ptShapeS));
        double weight = w * mcPt * std::exp(-ptShapeB * mcPt * mcPt) * dip;

        // PID pass probability from the map, at the two reconstructed kaon momenta
        double kpP = kpPt * std::cosh(kpEta);
        double kmP = kmPt * std::cosh(kmEta);
        int kpBin = pMap->GetXaxis()->FindBin(kpP);
        int kmBin = pMap->GetYaxis()->FindBin(kmP);
        if (kpBin < firstFilledBin) kpBin = firstFilledBin;
        if (kpBin > pMap->GetNbinsX()) kpBin = pMap->GetNbinsX();
        if (kmBin < firstFilledBin) kmBin = firstFilledBin;
        if (kmBin > pMap->GetNbinsY()) kmBin = pMap->GetNbinsY();
        double pidP = pMap->GetBinContent(kpBin, kmBin);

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

    gSystem->mkdir("pool", true);
    FILE *out = fopen("pool/pool_eff.txt", "w");
    fprintf(out, "# Coherent PID efficiency from the TOF kaon map (chi2_KK <= 15), coherent MC, rho pT weight\n");
    fprintf(out, "all bins together: %.4f\n", sumPass / sumAll);
    fprintf(out, "\npair pT [GeV/c]    PID efficiency\n");
    for (int b = 1; b <= nPtBins; b++) fprintf(out, "%.3f - %.3f     %.4f\n", ptEdges[b - 1], ptEdges[b], effPtHist->GetBinContent(b));
    fprintf(out, "\npair y             PID efficiency\n");
    for (int b = 1; b <= nYBins; b++) fprintf(out, "%5.2f to %5.2f     %.4f\n", yEdges[b - 1], yEdges[b], effYHist->GetBinContent(b));
    fclose(out);
    printf("coherent PID efficiency from the TOF kaon map, all bins together: %.4f\n", sumPass / sumAll);

    // ---------------------------------------------------------------------------------
    // Plots
    // ---------------------------------------------------------------------------------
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
    effPtHist->SetMinimum(0.95);
    effPtHist->SetMaximum(1.02);
    effPtHist->SetMarkerStyle(20);
    effPtHist->SetLineColor(kBlue + 1);
    effPtHist->SetMarkerColor(kBlue + 1);
    effPtHist->Draw("E1");
    text.DrawLatex(0.17, 0.89, "Coherent #phi #rightarrow K^{+}K^{-} MC, reconstructed pairs after all cuts except PID");
    text.DrawLatex(0.17, 0.84, "PID: #chi^{2}_{KK} #leq 15, from TOF kaon donors at each kaon's p (cross-check)");
    text.DrawLatex(0.17, 0.79, Form("eff = #Sigma w #upoint P / #Sigma w; |y| < %.1f; all bins: %.4f", pairYMax, sumPass / sumAll));
    canvas->Print("pool/pool_eff_pt.pdf");
    canvas->Print("pool/pool_eff_pt.png");

    // versus pair rapidity
    effYHist->SetMinimum(0.95);
    effYHist->SetMaximum(1.02);
    effYHist->SetMarkerStyle(20);
    effYHist->SetLineColor(kBlue + 1);
    effYHist->SetMarkerColor(kBlue + 1);
    effYHist->Draw("E1");
    text.DrawLatex(0.17, 0.89, "Coherent #phi #rightarrow K^{+}K^{-} MC, reconstructed pairs after all cuts except PID");
    text.DrawLatex(0.17, 0.84, "PID: #chi^{2}_{KK} #leq 15, from TOF kaon donors at each kaon's p (cross-check)");
    text.DrawLatex(0.17, 0.79, Form("eff = #Sigma w #upoint P / #Sigma w; p_{T} #leq %.1f GeV/c; all bins: %.4f", pairPtMax, sumPass / sumAll));
    canvas->Print("pool/pool_eff_y.pdf");
    canvas->Print("pool/pool_eff_y.png");

    // 2D, with the value written in each cell
    TCanvas *canvas2D = new TCanvas("canvas2D", "", 900, 650);
    canvas2D->SetLeftMargin(0.11);
    canvas2D->SetRightMargin(0.15);
    canvas2D->SetTopMargin(0.12);
    effPtYHist->SetMinimum(0.95);
    effPtYHist->SetMaximum(1.0);
    effPtYHist->SetMarkerSize(1.5);
    effPtYHist->Draw("colz text");
    text.DrawLatex(0.11, 0.95, "Coherent #phi #rightarrow K^{+}K^{-} MC, reconstructed pairs after all cuts except PID");
    text.DrawLatex(0.11, 0.90, "PID efficiency = #Sigma w #upoint P / #Sigma w; #chi^{2}_{KK} #leq 15, TOF kaon donors (cross-check)");
    canvas2D->Print("pool/pool_eff_pt_y.pdf");
    canvas2D->Print("pool/pool_eff_pt_y.png");

    TFile *outFile = TFile::Open("pool/pool_eff.root", "RECREATE");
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
