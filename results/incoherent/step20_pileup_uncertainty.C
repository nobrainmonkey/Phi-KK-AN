// Run from results/incoherent/:   root -l -b -q 'step20_pileup_uncertainty.C("nominal")'
//
// STEP 20. Uncertainty of the pileup weight (step 3) on the yields. Nothing here changes the
// cross section; the step produces the numbers of the systematic uncertainty "pileup weight".
//
// The pileup weight is the in-time fraction of same-half pairs in bins of |vz - pileupVzCentre|,
// measured with rho0 (step 3). Three things are done:
//
//   A. Statistics of the map. Every bin of the map has a statistical error. 500 toy maps are
//      made, each bin moved independently by a Gaussian of its error (the bins use different rho
//      pairs). The yield S = W_win - R W_out of every pT bin, y bin and of the whole sample is
//      recomputed with every toy map (R kept at its nominal value). The RMS over the toys,
//      divided by the nominal yield, is the relative uncertainty.
//
//   B. Bias of the method. Pairs with a track crossing the central membrane, or with one track
//      in each TPC half, must be in time, so the method of step 3 should give 1 for them
//      (histogram in_time_other). Its error-weighted mean over the vz bins, c, is the closure of
//      the method. If the method reads low by the same factor for the same-half pairs, the true
//      weights are w / c. The yields are recomputed with w / c (not above 1); the relative change
//      is the uncertainty of the method. It is quoted as an uncertainty, not applied as a correction.
//
//   C. Check with the phi candidates themselves. The map is measured with pions and applied to
//      kaons; this cannot be tested inside step 3. If the weight is right, the vz distribution
//      of the weighted, sideband-subtracted phi candidates follows the in-time luminous region
//      of step 7 (the efficiency is taken as flat in vz inside the window). The comparison is
//      made with and without the weight: chi2 and a plot. It is a check, not a number in the
//      uncertainty; with few pairs it has little power.
//
// Reads
//   output/<variation>/pileup_weight/pileup_weight.root   w_same_half, in_time_other (step 3)
//   output/<variation>/data_skim/skim.root                tree uls (step 4)
//   output/<variation>/yield_2d/yield_2d.root             R_nominal (step 5)
//   output/<variation>/vz_efficiency/vz_efficiency.root   lum_mu1, lum_sigma1, lum_mu2, lum_sigma2, lum_w2 (step 7)
// Writes, in output/<variation>/pileup_uncertainty/
//   pileup_uncertainty.txt    every number
//   pileup_uncertainty.root   TH1D rel_map_stat_pt, rel_map_stat_y, rel_method_pt, rel_method_y (relative
//                             uncertainties per bin); TParameter rel_map_stat_total, rel_method_total,
//                             closure, closure_err, vz_chi2_weighted, vz_chi2_unweighted, vz_ndf
//   pileup_closure.pdf/.png   B: the closure of the method against |vz - pileupVzCentre|
//   pileup_vz_check.pdf/.png  C: vz of the phi candidates against the luminous region
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TStyle.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include "cuts.h"
#include "inputs.h"

void step20_pileup_uncertainty(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pileup_uncertainty");
    TString base = "output/" + variation + "/";
    gStyle->SetOptStat(0);

    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open(base + "pileup_weight/pileup_weight.root");
    TH1D *map = (TH1D *)weightFile->Get("w_same_half");
    TH1D *closureHist = (TH1D *)weightFile->Get("in_time_other");
    int nMapBins = map->GetNbinsX();

    TFile *yieldFile = TFile::Open(base + "yield_2d/yield_2d.root");
    double R = ((TParameter<double> *)yieldFile->Get("R_nominal"))->GetVal();

    TFile *vzFile = TFile::Open(base + "vz_efficiency/vz_efficiency.root");
    double lumMu1 = ((TParameter<double> *)vzFile->Get("lum_mu1"))->GetVal();
    double lumSigma1 = ((TParameter<double> *)vzFile->Get("lum_sigma1"))->GetVal();
    double lumMu2 = ((TParameter<double> *)vzFile->Get("lum_mu2"))->GetVal();
    double lumSigma2 = ((TParameter<double> *)vzFile->Get("lum_sigma2"))->GetVal();
    double lumW2 = ((TParameter<double> *)vzFile->Get("lum_w2"))->GetVal();

    // The pairs of the skim: what is needed to recompute their weight and their place in the bins.
    TFile *skim = TFile::Open(base + "data_skim/skim.root");
    TTree *tree = (TTree *)skim->Get("uls");
    Double_t mass, pt, y, w, vz;
    Int_t sameHalf, inWindow;
    tree->SetBranchAddress("mass", &mass);
    tree->SetBranchAddress("pair_pt", &pt);
    tree->SetBranchAddress("pair_y", &y);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("vz", &vz);
    tree->SetBranchAddress("same_half", &sameHalf);
    tree->SetBranchAddress("in_window", &inWindow);
    std::vector<int> pairPtBin, pairYBin, pairMapBin, pairInWindow, pairSameHalf;
    std::vector<double> pairVz, pairW;
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        int ptBin = -1, yBin = -1;
        for (int k = 0; k < nPtBins; k++)
            if (pt >= ptEdges[k] && pt < ptEdges[k + 1]) ptBin = k;
        for (int k = 0; k < nYBins; k++)
            if (y >= yEdges[k] && y < yEdges[k + 1]) yBin = k;
        if (ptBin < 0 || yBin < 0) continue;
        pairPtBin.push_back(ptBin);
        pairYBin.push_back(yBin);
        pairMapBin.push_back(map->FindBin(std::abs(vz - pileupVzCentre)));
        pairInWindow.push_back(inWindow);
        pairSameHalf.push_back(sameHalf);
        pairVz.push_back(vz);
        pairW.push_back(w);
    }
    int nPairs = pairW.size();
    gROOT->cd();

    FILE *out = fopen(outDir + "pileup_uncertainty.txt", "w");
    fprintf(out, "# Uncertainty of the pileup weight on the yields, %s, variation %s\n", sampleName, variation.Data());
    fprintf(out, "# yield S = W_win - R W_out with R = %.4f; %d pairs\n", R, nPairs);

    // ---------------------------------------------------------------------------------
    // Nominal yields with the map of step 3 (the same numbers as step 5)
    // ---------------------------------------------------------------------------------
    double nominalPt[10] = {0}, nominalY[10] = {0}, nominalTotal = 0;
    double nWindow = 0, nWindowSameHalf = 0, sumWSameHalf = 0;
    for (int i = 0; i < nPairs; i++)
    {
        double weight = pairSameHalf[i] ? map->GetBinContent(pairMapBin[i]) : 1;
        double sign = pairInWindow[i] ? 1 : -R; // window: +w, outside: -R w
        nominalPt[pairPtBin[i]] += sign * weight;
        nominalY[pairYBin[i]] += sign * weight;
        nominalTotal += sign * weight;
        if (pairInWindow[i])
        {
            nWindow++;
            if (pairSameHalf[i])
            {
                nWindowSameHalf++;
                sumWSameHalf += weight;
            }
        }
    }
    fprintf(out, "pairs in the mass window: %.0f, of which same-half: %.0f (%.0f%%), mean weight of those %.3f\n", nWindow, nWindowSameHalf, 100 * nWindowSameHalf / nWindow,
            sumWSameHalf / nWindowSameHalf);
    fprintf(out, "nominal yield: %.2f pairs\n", nominalTotal);

    // ---------------------------------------------------------------------------------
    // A. Statistics of the map: toy maps, every bin moved independently within its error
    // ---------------------------------------------------------------------------------
    const int nToys = 500;
    TRandom3 random(20261202); // fixed seed: the same numbers in every run
    double sumPt[10] = {0}, sum2Pt[10] = {0}, sumY[10] = {0}, sum2Y[10] = {0}, sumTotal = 0, sum2Total = 0;
    for (int t = 0; t < nToys; t++)
    {
        double toyMap[30];
        for (int b = 1; b <= nMapBins; b++) toyMap[b] = random.Gaus(map->GetBinContent(b), map->GetBinError(b));
        double toyPt[10] = {0}, toyY[10] = {0}, toyTotal = 0;
        for (int i = 0; i < nPairs; i++)
        {
            double weight = pairSameHalf[i] ? toyMap[pairMapBin[i]] : 1;
            double sign = pairInWindow[i] ? 1 : -R;
            toyPt[pairPtBin[i]] += sign * weight;
            toyY[pairYBin[i]] += sign * weight;
            toyTotal += sign * weight;
        }
        for (int k = 0; k < nPtBins; k++)
        {
            sumPt[k] += toyPt[k];
            sum2Pt[k] += toyPt[k] * toyPt[k];
        }
        for (int k = 0; k < nYBins; k++)
        {
            sumY[k] += toyY[k];
            sum2Y[k] += toyY[k] * toyY[k];
        }
        sumTotal += toyTotal;
        sum2Total += toyTotal * toyTotal;
    }
    TH1D *relStatPt = new TH1D("rel_map_stat_pt", ";pair p_{T} [GeV/c];relative uncertainty", nPtBins, ptEdges);
    TH1D *relStatY = new TH1D("rel_map_stat_y", ";pair y;relative uncertainty", nYBins, yEdges);
    for (int k = 0; k < nPtBins; k++)
    {
        double mean = sumPt[k] / nToys;
        relStatPt->SetBinContent(k + 1, std::sqrt(std::max(0.0, sum2Pt[k] / nToys - mean * mean)) / nominalPt[k]);
    }
    for (int k = 0; k < nYBins; k++)
    {
        double mean = sumY[k] / nToys;
        relStatY->SetBinContent(k + 1, std::sqrt(std::max(0.0, sum2Y[k] / nToys - mean * mean)) / nominalY[k]);
    }
    double meanTotal = sumTotal / nToys;
    double relStatTotal = std::sqrt(std::max(0.0, sum2Total / nToys - meanTotal * meanTotal)) / nominalTotal;

    // ---------------------------------------------------------------------------------
    // B. Bias of the method: closure c from the pairs that must be in time, yields with w / c
    // ---------------------------------------------------------------------------------
    double sumClosure = 0, sumClosureWeight = 0;
    for (int b = 1; b <= closureHist->GetNbinsX(); b++)
    {
        double error = closureHist->GetBinError(b);
        if (error <= 0) continue;
        sumClosure += closureHist->GetBinContent(b) / (error * error);
        sumClosureWeight += 1 / (error * error);
    }
    double closure = sumClosure / sumClosureWeight;
    double closureErr = 1 / std::sqrt(sumClosureWeight);

    double methodPt[10] = {0}, methodY[10] = {0}, methodTotal = 0;
    for (int i = 0; i < nPairs; i++)
    {
        double weight = 1;
        if (pairSameHalf[i]) weight = std::min(1.0, map->GetBinContent(pairMapBin[i]) / closure);
        double sign = pairInWindow[i] ? 1 : -R;
        methodPt[pairPtBin[i]] += sign * weight;
        methodY[pairYBin[i]] += sign * weight;
        methodTotal += sign * weight;
    }
    TH1D *relMethodPt = new TH1D("rel_method_pt", ";pair p_{T} [GeV/c];relative uncertainty", nPtBins, ptEdges);
    TH1D *relMethodY = new TH1D("rel_method_y", ";pair y;relative uncertainty", nYBins, yEdges);
    for (int k = 0; k < nPtBins; k++) relMethodPt->SetBinContent(k + 1, std::abs(methodPt[k] / nominalPt[k] - 1));
    for (int k = 0; k < nYBins; k++) relMethodY->SetBinContent(k + 1, std::abs(methodY[k] / nominalY[k] - 1));
    double relMethodTotal = std::abs(methodTotal / nominalTotal - 1);

    fprintf(out, "\nA. statistics of the map (%d toy maps, bins independent)   B. bias of the method (weights divided by the closure)\n", nToys);
    fprintf(out, "closure of the method (in_time_other, error-weighted mean over the vz bins): %.4f +- %.4f, %.1f sigma from 1\n", closure, closureErr,
            std::abs(closure - 1) / closureErr);
    fprintf(out, "%-18s %10s %12s %12s\n", "bin", "yield", "A: map stat", "B: method");
    for (int k = 0; k < nPtBins; k++)
        fprintf(out, "pT %5.3f-%5.3f     %10.2f %11.2f%% %11.2f%%\n", ptEdges[k], ptEdges[k + 1], nominalPt[k], 100 * relStatPt->GetBinContent(k + 1), 100 * relMethodPt->GetBinContent(k + 1));
    for (int k = 0; k < nYBins; k++)
        fprintf(out, "y  %5.2f to %5.2f   %10.2f %11.2f%% %11.2f%%\n", yEdges[k], yEdges[k + 1], nominalY[k], 100 * relStatY->GetBinContent(k + 1), 100 * relMethodY->GetBinContent(k + 1));
    fprintf(out, "%-18s %10.2f %11.2f%% %11.2f%%\n", "all pairs", nominalTotal, 100 * relStatTotal, 100 * relMethodTotal);
    printf("pileup weight: closure %.4f +- %.4f; on the total yield: map statistics %.2f%%, method %.2f%%\n", closure, closureErr, 100 * relStatTotal, 100 * relMethodTotal);

    // ---------------------------------------------------------------------------------
    // C. vz of the phi candidates (sideband subtracted) against the in-time luminous region
    // ---------------------------------------------------------------------------------
    const int nVzBins = 9;
    double vzLow = cutVzCentre - cutVzHalfWidth, vzHigh = cutVzCentre + cutVzHalfWidth;
    TH1D *vzWeighted = new TH1D("vz_weighted", ";v_{z} [cm];#phi candidates, sideband subtracted", nVzBins, vzLow, vzHigh);
    TH1D *vzUnweighted = new TH1D("vz_unweighted", "", nVzBins, vzLow, vzHigh);
    vzWeighted->Sumw2();
    vzUnweighted->Sumw2();
    for (int i = 0; i < nPairs; i++)
    {
        double sign = pairInWindow[i] ? 1 : -R;
        vzWeighted->Fill(pairVz[i], sign * pairW[i]);
        vzUnweighted->Fill(pairVz[i], sign);
    }
    // luminous region: double Gaussian, integrated over every bin
    TF1 *luminous = new TF1("luminous", "(1-[4])*TMath::Gaus(x,[0],[1],1)+[4]*TMath::Gaus(x,[2],[3],1)", vzLow, vzHigh);
    luminous->SetParameters(lumMu1, lumSigma1, lumMu2, lumSigma2, lumW2);
    double shape[nVzBins], shapeSum = 0;
    for (int b = 1; b <= nVzBins; b++)
    {
        shape[b - 1] = luminous->Integral(vzWeighted->GetBinLowEdge(b), vzWeighted->GetBinLowEdge(b + 1));
        shapeSum += shape[b - 1];
    }
    TH1D *expectedWeighted = (TH1D *)vzWeighted->Clone("expected_weighted");
    TH1D *expectedUnweighted = (TH1D *)vzWeighted->Clone("expected_unweighted");
    double chi2Weighted = 0, chi2Unweighted = 0;
    for (int b = 1; b <= nVzBins; b++)
    {
        // the luminous region normalised to the total of each histogram
        double expW = vzWeighted->Integral() * shape[b - 1] / shapeSum;
        double expU = vzUnweighted->Integral() * shape[b - 1] / shapeSum;
        expectedWeighted->SetBinContent(b, expW);
        expectedWeighted->SetBinError(b, 0);
        expectedUnweighted->SetBinContent(b, expU);
        expectedUnweighted->SetBinError(b, 0);
        if (vzWeighted->GetBinError(b) > 0) chi2Weighted += std::pow((vzWeighted->GetBinContent(b) - expW) / vzWeighted->GetBinError(b), 2);
        if (vzUnweighted->GetBinError(b) > 0) chi2Unweighted += std::pow((vzUnweighted->GetBinContent(b) - expU) / vzUnweighted->GetBinError(b), 2);
    }
    int vzNdf = nVzBins - 1; // one normalisation
    fprintf(out, "\nC. vz of the phi candidates against the in-time luminous region (%d bins, normalised to the same total)\n", nVzBins);
    fprintf(out, "with the pileup weight:    chi2/ndf = %.1f/%d\n", chi2Weighted, vzNdf);
    fprintf(out, "without the pileup weight: chi2/ndf = %.1f/%d\n", chi2Unweighted, vzNdf);
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Plots
    // ---------------------------------------------------------------------------------
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);

    TCanvas *cClosure = new TCanvas("cClosure", "", 800, 600);
    cClosure->SetLeftMargin(0.13);
    cClosure->SetBottomMargin(0.12);
    closureHist->SetTitle(Form(";|v_{z} - (%g)| [cm];in-time fraction from the method", pileupVzCentre));
    closureHist->SetMarkerStyle(20);
    closureHist->SetLineColor(kBlack);
    closureHist->GetYaxis()->SetRangeUser(0.7, 1.2);
    closureHist->Draw("E1");
    double xLow = closureHist->GetXaxis()->GetXmin(), xHigh = closureHist->GetXaxis()->GetXmax();
    TLine *one = new TLine(xLow, 1, xHigh, 1);
    one->SetLineStyle(2);
    one->Draw();
    TLine *meanLine = new TLine(xLow, closure, xHigh, closure);
    meanLine->SetLineColor(kRed + 1);
    meanLine->SetLineWidth(2);
    meanLine->Draw();
    text.DrawLatex(0.13, 0.92, "Pairs that must be in time (crossing or opposite-half): method closure");
    text.DrawLatex(0.17, 0.82, Form("mean = %.3f #pm %.3f", closure, closureErr));
    cClosure->Print(outDir + "pileup_closure.pdf");
    cClosure->Print(outDir + "pileup_closure.png");

    TCanvas *cVz = new TCanvas("cVz", "", 1500, 600);
    cVz->Divide(2, 1);
    TH1D *dataHist[2] = {vzWeighted, vzUnweighted};
    TH1D *expectedHist[2] = {expectedWeighted, expectedUnweighted};
    double chi2[2] = {chi2Weighted, chi2Unweighted};
    const char *label[2] = {"with the pileup weight", "without the pileup weight"};
    for (int pad = 0; pad < 2; pad++)
    {
        cVz->cd(pad + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetBottomMargin(0.12);
        dataHist[pad]->SetTitle(";v_{z} [cm];#phi candidates, sideband subtracted");
        dataHist[pad]->SetMarkerStyle(20);
        dataHist[pad]->SetLineColor(kBlack);
        dataHist[pad]->SetMinimum(std::min(0.0, 1.3 * dataHist[pad]->GetMinimum()));
        dataHist[pad]->SetMaximum(1.6 * dataHist[pad]->GetMaximum());
        dataHist[pad]->Draw("E1");
        expectedHist[pad]->SetLineColor(kRed + 1);
        expectedHist[pad]->SetLineWidth(2);
        expectedHist[pad]->Draw("HIST SAME");
        dataHist[pad]->Draw("E1 SAME");
        TLegend *legend = new TLegend(0.16, 0.76, 0.88, 0.88);
        legend->SetBorderSize(0);
        legend->AddEntry(dataHist[pad], Form("%s #phi candidates, %s", sampleName, label[pad]), "pe");
        legend->AddEntry(expectedHist[pad], Form("in-time luminous region (step 7), #chi^{2}/ndf = %.1f/%d", chi2[pad], vzNdf), "l");
        legend->Draw();
    }
    cVz->Print(outDir + "pileup_vz_check.pdf");
    cVz->Print(outDir + "pileup_vz_check.png");

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "pileup_uncertainty.root", "RECREATE");
    relStatPt->Write();
    relStatY->Write();
    relMethodPt->Write();
    relMethodY->Write();
    vzWeighted->Write();
    vzUnweighted->Write();
    expectedWeighted->Write();
    expectedUnweighted->Write();
    TParameter<double>("rel_map_stat_total", relStatTotal).Write();
    TParameter<double>("rel_method_total", relMethodTotal).Write();
    TParameter<double>("closure", closure).Write();
    TParameter<double>("closure_err", closureErr).Write();
    TParameter<double>("vz_chi2_weighted", chi2Weighted).Write();
    TParameter<double>("vz_chi2_unweighted", chi2Unweighted).Write();
    TParameter<int>("vz_ndf", vzNdf).Write();
    outFile->Close();
}
