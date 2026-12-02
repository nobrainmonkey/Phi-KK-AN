// Run from mc_analysis/step2_incoherent/, after b_rho_fit.C:
//     root -l -b -q b_pt_weight_scan.C          12 data bins of 50 MeV/c (0.3-0.9) -> b_pt_weight_scan.pdf/.png/.root
//     root -l -b -q 'b_pt_weight_scan.C(0)'     the 7 analysis bins                -> b_pt_weight_scan_analysis_bins.pdf/.png/.root
//     root -l -b -q 'b_pt_weight_scan.C(6)'     any other number of equal bins between 0.3 and 0.9 GeV/c
//
// Exact mirror of step1_coherent/b_pt_weight_scan.C for incoherent phi -> K+K- (0.3 < pT < 0.9 GeV/c).
// Finds the slope b of the generated incoherent pT shape
//     dN/dpT ~ pT * exp(-b * pT^2)
// for which the reconstructed incoherent phi MC matches the data pT distribution best.
// Saves best_b, b_low, b_high as TParameter<double> in b_pt_weight_scan*.root.
//
// PID: every reconstructed MC pair is weighted with pid_p (probability to pass chi2_KK <= 10 and
// chi2_pipi >= 15, friend tree ../../data_analysis/PID/incoherent/pid_friend.root), as in read_minitree.C,
// because the data it is compared with have the PID cuts.

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TLine.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>

void b_pt_weight_scan(int nUniformBins = 12)
{
    // ---------------------------------------------------------------------------------
    // Cuts (incoherent selection, as read_minitree.C)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04; // GeV/c^2
    const double pairPtMin = 0.3, pairPtMax = 0.9; // GeV/c, incoherent

    // ---------------------------------------------------------------------------------
    // Bins of reconstructed pT: nUniformBins = 0 -> the 7 analysis bins
    // ---------------------------------------------------------------------------------
    const int maxPtBins = 50;
    int nPtBins = 0;
    double ptEdges[maxPtBins + 1];
    if (nUniformBins == 0) {
        nPtBins = 7;
        double ana[8] = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
        for (int e = 0; e <= nPtBins; e++) ptEdges[e] = ana[e];
    } else {
        nPtBins = nUniformBins;
        if (nPtBins > maxPtBins) nPtBins = maxPtBins;
        for (int e = 0; e <= nPtBins; e++) ptEdges[e] = pairPtMin + (pairPtMax - pairPtMin) * e / nPtBins;
    }
    const char *tag = nUniformBins == 0 ? "_analysis_bins" : (nUniformBins == 12 ? "" : Form("_%dbins", nUniformBins));

    // ---------------------------------------------------------------------------------
    // Grid of b values: 0.00, 0.05, 0.10, ..., 8.00 (GeV/c)^-2
    // ---------------------------------------------------------------------------------
    const int nB = 161;
    const double bStep = 0.05;
    double bValue[nB];
    for (int kB = 0; kB < nB; kB++) bValue[kB] = kB * bStep;

    // ---------------------------------------------------------------------------------
    // Data: sums of w per pT bin, inside and outside the mass window
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *dataWin = new TH1D("data_w_window", ";pair p_{T} [GeV/c];sum of w", nPtBins, ptEdges);
    TH1D *dataOut = new TH1D("data_w_outside", ";pair p_{T} [GeV/c];sum of w", nPtBins, ptEdges);
    dataWin->Sumw2();
    dataOut->Sumw2();

    TFile *dataSkim = TFile::Open("../../data_analysis/intime_incoherent.root");
    TTree *dataTree = (TTree *)dataSkim->Get("uls");
    Double_t dataPairPt, dataW;
    Int_t dataInWindow;
    dataTree->SetBranchAddress("pair_pt", &dataPairPt);
    dataTree->SetBranchAddress("w", &dataW);
    dataTree->SetBranchAddress("in_window", &dataInWindow);
    for (Long64_t i = 0; i < dataTree->GetEntries(); i++) {
        dataTree->GetEntry(i);
        if (dataInWindow == 1) dataWin->Fill(dataPairPt, dataW);
        else dataOut->Fill(dataPairPt, dataW);
    }

    TFile *yieldFile = TFile::Open("../../data_analysis/mass_fit_yield/output_2d/incoherent/yield_2d_incoherent.root");
    double R = ((TParameter<double> *)yieldFile->Get("R_exppower"))->GetVal();

    gROOT->cd();
    TH1D *dataPt = new TH1D("data_pt", ";pair p_{T} [GeV/c];pairs per bin", nPtBins, ptEdges);
    double sumWWin = 0, sumW2Win = 0, totalSignal = 0;
    for (int bin = 1; bin <= nPtBins; bin++) {
        double wWin = dataWin->GetBinContent(bin), w2Win = dataWin->GetBinError(bin) * dataWin->GetBinError(bin);
        double wOut = dataOut->GetBinContent(bin), w2Out = dataOut->GetBinError(bin) * dataOut->GetBinError(bin);
        dataPt->SetBinContent(bin, wWin - R * wOut);
        dataPt->SetBinError(bin, std::sqrt(w2Win + R * R * w2Out));
        sumWWin += wWin;
        sumW2Win += w2Win;
        totalSignal += wWin - R * wOut;
    }
    double k = sumW2Win / sumWWin;

    // ---------------------------------------------------------------------------------
    // Incoherent rho from b_rho_fit.C: slope b and measured pT histogram
    // ---------------------------------------------------------------------------------
    TFile *rhoFile = TFile::Open("b_rho_fit.root");
    double rhoB = ((TParameter<double> *)rhoFile->Get("rho_b"))->GetVal();
    gROOT->cd();
    TH1D *rhoHist = (TH1D *)rhoFile->Get("rho_pt_y05_tof")->Clone("rho_pt_histogram");

    // ---------------------------------------------------------------------------------
    // Minitree (sample == 1: incoherent)
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../efficiencies/minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");
    tree->AddFriend("pid", "../../data_analysis/PID/incoherent/pid_friend.root"); // PID pass probability pid_p
    Float_t pidP = 1;

    Int_t sample, bbcEast, bbcWest, nPrimVertices, nStoredVertices, nPrimSum;
    Int_t rcBoth, rcSameVertex, kpVtxNPrim, kpNHitsFit, kmNHitsFit;
    Float_t w, mcPt, kpVx, kpVy, kpVz, rcMass, rcPt, rcY;

    tree->SetBranchStatus("*", 0);
    for (const char *br : {"sample", "w", "mc_pt", "bbc_east", "bbc_west",
                           "n_prim_vertices", "n_stored_vertices", "n_prim_sum",
                           "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim",
                           "rc_kp_nhits_fit", "rc_km_nhits_fit",
                           "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_mass", "rc_pt", "rc_y"})
        tree->SetBranchStatus(br, 1);

    tree->SetBranchAddress("sample", &sample);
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
    tree->SetBranchStatus("pid_p", 1);
    tree->SetBranchAddress("pid_p", &pidP);

    double rcSum[nB][maxPtBins];
    double rcFlat[maxPtBins];
    double rcRhoHist[maxPtBins];
    for (int bin = 0; bin < nPtBins; bin++) {
        rcFlat[bin] = 0;
        rcRhoHist[bin] = 0;
        for (int kB = 0; kB < nB; kB++) rcSum[kB][bin] = 0;
    }

    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++) {
        tree->GetEntry(i);
        if (sample != 1) continue; // incoherent sample only

        bool passBoth       = rcBoth == 1;
        bool passSameVertex = rcSameVertex == 1;
        bool passVertexMult = kpVtxNPrim == 2;
        bool passNPrim      = nPrimSum == 2 && nPrimVertices == nStoredVertices;
        bool passBbc        = bbcEast == 0 && bbcWest == 0;
        bool passHits       = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;
        bool passVz         = std::abs(kpVz - vzCentre) <= vzHalfWidth;
        bool passVr         = std::hypot(kpVx, kpVy) <= vrMax;
        bool passY          = std::abs(rcY) < pairYMax;
        bool passMass       = rcMass > massLow && rcMass < massHigh;
        bool passPt         = rcPt > pairPtMin && rcPt < pairPtMax;

        if (!passBoth) continue;
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        int bin = dataPt->FindBin(rcPt) - 1;
        if (bin < 0 || bin >= nPtBins) continue;

        // all reconstructed sums carry the PID pass probability of the pair
        rcFlat[bin] += w * pidP;

        double rhoHistWeight = rhoHist->Interpolate(mcPt);
        if (rhoHistWeight < 0) rhoHistWeight = 0;
        rcRhoHist[bin] += w * rhoHistWeight * pidP;

        for (int kB = 0; kB < nB; kB++) {
            double ptWeight = mcPt * std::exp(-bValue[kB] * mcPt * mcPt);
            rcSum[kB][bin] += w * ptWeight * pidP;
        }
    }

    // ---------------------------------------------------------------------------------
    // chi2 of every b against data
    // ---------------------------------------------------------------------------------
    double chi2[nB], norm[nB];
    for (int kB = 0; kB < nB; kB++) {
        double totalMC = 0;
        for (int bin = 0; bin < nPtBins; bin++) totalMC += rcSum[kB][bin];
        norm[kB] = totalSignal / totalMC;

        chi2[kB] = 0;
        for (int bin = 0; bin < nPtBins; bin++) {
            double signal   = dataPt->GetBinContent(bin + 1);
            double expected = norm[kB] * rcSum[kB][bin];
            double wOut     = dataOut->GetBinContent(bin + 1);
            double w2Out    = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
            double variance = k * (expected + R * wOut) + R * R * w2Out;
            chi2[kB] += (signal - expected) * (signal - expected) / variance;
        }
    }

    double totalFlat = 0;
    for (int bin = 0; bin < nPtBins; bin++) totalFlat += rcFlat[bin];
    double normFlat = totalSignal / totalFlat, chi2Flat = 0;
    for (int bin = 0; bin < nPtBins; bin++) {
        double signal   = dataPt->GetBinContent(bin + 1);
        double expected = normFlat * rcFlat[bin];
        double wOut     = dataOut->GetBinContent(bin + 1);
        double w2Out    = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2Flat += (signal - expected) * (signal - expected) / variance;
    }

    double totalRhoHist = 0;
    for (int bin = 0; bin < nPtBins; bin++) totalRhoHist += rcRhoHist[bin];
    double normRhoHist = totalSignal / totalRhoHist, chi2RhoHist = 0;
    for (int bin = 0; bin < nPtBins; bin++) {
        double signal   = dataPt->GetBinContent(bin + 1);
        double expected = normRhoHist * rcRhoHist[bin];
        double wOut     = dataOut->GetBinContent(bin + 1);
        double w2Out    = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2RhoHist += (signal - expected) * (signal - expected) / variance;
    }

    // Best b (parabola refinement) and Delta chi2 = 1 interval
    int best = 0;
    for (int kB = 0; kB < nB; kB++)
        if (chi2[kB] < chi2[best]) best = kB;

    double bBest = bValue[best], chi2Best = chi2[best];
    if (best > 0 && best < nB - 1) {
        double yLeft = chi2[best - 1], yMid = chi2[best], yRight = chi2[best + 1];
        double curvature = yLeft - 2 * yMid + yRight;
        if (curvature > 0) {
            double shift = 0.5 * (yLeft - yRight) / curvature;
            bBest    = bValue[best] + shift * bStep;
            chi2Best = yMid - 0.25 * (yLeft - yRight) * shift;
        }
    }

    double bLow = -1, bHigh = -1;
    for (int kB = best; kB > 0; kB--) {
        if (chi2[kB - 1] < chi2Best + 1) continue;
        bLow = bValue[kB] - bStep * (chi2Best + 1 - chi2[kB]) / (chi2[kB - 1] - chi2[kB]);
        break;
    }
    for (int kB = best; kB < nB - 1; kB++) {
        if (chi2[kB + 1] < chi2Best + 1) continue;
        bHigh = bValue[kB] + bStep * (chi2Best + 1 - chi2[kB]) / (chi2[kB + 1] - chi2[kB]);
        break;
    }

    int kRho = int(rhoB / bStep + 0.5);
    if (kRho < 0) kRho = 0;
    if (kRho > nB - 1) kRho = nB - 1;

    const int ndf = nPtBins - 2;
    printf("\nincoherent phi: scan of b in dN/dpT ~ pT exp(-b pT^2), %d bins of reconstructed pT\n", nPtBins);
    printf("data: R = %.4f, k = %.3f, total signal = %.2f pairs\n", R, k, totalSignal);
    printf("best b = %.4f (GeV/c)^-2, chi2/ndf = %.2f/%d, p = %.2f\n", bBest, chi2Best, ndf, TMath::Prob(chi2Best, ndf));
    printf("chi2 < minimum + 1 from b = %.4f to %.4f\n", bLow, bHigh);
    printf("at the rho value b = %.3f (grid %.2f): chi2/ndf = %.2f/%d, p = %.2f\n",
           rhoB, bValue[kRho], chi2[kRho], nPtBins - 1, TMath::Prob(chi2[kRho], nPtBins - 1));
    printf("references: no pT weight: chi2/ndf = %.2f/%d;  rho pT histogram: chi2/ndf = %.2f/%d\n",
           chi2Flat, nPtBins - 1, chi2RhoHist, nPtBins - 1);

    // ---------------------------------------------------------------------------------
    // Plot: chi2 against b (left); data and reconstructed MC per pT bin (right)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 550);
    canvas->Divide(2, 1);

    canvas->cd(1);
    gPad->SetLeftMargin(0.12);
    TGraph *scan = new TGraph(nB, bValue, chi2);
    scan->SetName("chi2_vs_b");
    scan->SetTitle(Form("incoherent #phi, %d p_{T} bins: #chi^{2} of rc against data;b [(GeV/c)^{-2}];#chi^{2}", nPtBins));
    scan->SetMarkerStyle(20);
    scan->SetMarkerSize(0.5);
    scan->Draw("ALP");
    TLine *oneSigma = new TLine(bValue[0], chi2Best + 1, bValue[nB - 1], chi2Best + 1);
    oneSigma->SetLineStyle(2);
    oneSigma->Draw();
    TLine *rhoLine = new TLine(rhoB, 0, rhoB, chi2Best + 8);
    rhoLine->SetLineColor(kBlue);
    rhoLine->SetLineStyle(2);
    rhoLine->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);
    text.DrawLatex(0.24, 0.85, "dN/dp_{T} #propto p_{T} e^{-b p_{T}^{2}}");
    text.DrawLatex(0.24, 0.78, Form("best b = %.2f (GeV/c)^{-2}, #chi^{2}/ndf = %.2f/%d", bBest, chi2Best, ndf));
    if (bLow >= 0 && bHigh >= 0)
        text.DrawLatex(0.24, 0.71, Form("#chi^{2}_{min} + 1: %.2f to %.2f", bLow, bHigh));
    text.SetTextColor(kBlue);
    text.DrawLatex(0.24, 0.64, Form("dashed: b of the #rho = %.2f", rhoB));
    text.SetTextColor(kBlack);

    canvas->cd(2);
    gPad->SetLeftMargin(0.12);
    TH1D *mcBest    = (TH1D *)dataPt->Clone("rc_pt_best_b");
    TH1D *mcRhoB    = (TH1D *)dataPt->Clone("rc_pt_rho_b");
    TH1D *mcFlat    = (TH1D *)dataPt->Clone("rc_pt_no_weight");
    TH1D *mcRhoHist = (TH1D *)dataPt->Clone("rc_pt_rho_histogram");
    for (int bin = 0; bin < nPtBins; bin++) {
        mcBest->SetBinContent(bin + 1, norm[best] * rcSum[best][bin]);    mcBest->SetBinError(bin + 1, 0);
        mcRhoB->SetBinContent(bin + 1, norm[kRho] * rcSum[kRho][bin]);    mcRhoB->SetBinError(bin + 1, 0);
        mcFlat->SetBinContent(bin + 1, normFlat * rcFlat[bin]);           mcFlat->SetBinError(bin + 1, 0);
        mcRhoHist->SetBinContent(bin + 1, normRhoHist * rcRhoHist[bin]);  mcRhoHist->SetBinError(bin + 1, 0);
    }
    dataPt->SetTitle("incoherent #phi: pairs per reconstructed p_{T} bin;pair p_{T} [GeV/c];pairs per bin");
    dataPt->SetMarkerStyle(20);
    dataPt->SetLineColor(kBlack);
    dataPt->SetMinimum(0);
    dataPt->SetMaximum(1.9 * dataPt->GetMaximum());
    dataPt->Draw("E");
    mcFlat->SetLineColor(kGray + 1);    mcFlat->SetLineStyle(3);    mcFlat->Draw("HIST SAME");
    mcRhoHist->SetLineColor(kGreen + 2); mcRhoHist->SetLineStyle(7); mcRhoHist->Draw("HIST SAME");
    mcRhoB->SetLineColor(kBlue);        mcRhoB->SetLineStyle(2);    mcRhoB->SetLineWidth(2); mcRhoB->Draw("HIST SAME");
    mcBest->SetLineColor(kRed);         mcBest->SetLineWidth(2);    mcBest->Draw("HIST SAME");
    dataPt->Draw("E SAME");

    TLegend *legend = new TLegend(0.35, 0.66, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(dataPt, "data, background subtracted", "lp");
    legend->AddEntry(mcBest, Form("rc, best b = %.2f: #chi^{2} = %.2f", bBest, chi2Best), "l");
    legend->AddEntry(mcRhoB, Form("rc, b of the #rho = %.2f: #chi^{2} = %.2f", rhoB, chi2[kRho]), "l");
    legend->AddEntry(mcRhoHist, Form("rc, #rho p_{T} histogram: #chi^{2} = %.2f", chi2RhoHist), "l");
    legend->AddEntry(mcFlat, Form("rc, no p_{T} weight: #chi^{2} = %.2f", chi2Flat), "l");
    legend->Draw();

    canvas->Print(Form("b_pt_weight_scan%s.pdf", tag));
    canvas->Print(Form("b_pt_weight_scan%s.png", tag));

    TFile *out = new TFile(Form("b_pt_weight_scan%s.root", tag), "RECREATE");
    scan->Write();
    dataPt->Write();
    dataWin->Write();
    dataOut->Write();
    mcBest->Write();
    mcRhoB->Write();
    mcFlat->Write();
    mcRhoHist->Write();
    rhoHist->Write();
    TParameter<double>("best_b", bBest).Write();
    TParameter<double>("b_low",  bLow).Write();
    TParameter<double>("b_high", bHigh).Write();
    TParameter<double>("rho_b",  rhoB).Write();
    out->Close();
}
