// root -l -b -q 'step15_pt_shape.C("nominal")'
// Diagnostic only. The nominal shape stays fixed at step 14.
#include "McPairs.h"
// Vary just the incoherent slope in the combined input, keeping the coherent
// term and both amplitudes fixed. Both reference curves use the actual weights.
// With two bins the normalization and a slope leave no goodness-of-fit ndf.
// A missing delta-chi2 crossing is stored as -1. Only the best_b variant uses this slope.
#include "CombinedPt.h"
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


void step15_pt_shape(TString variation="nominal")
{
    setCuts(variation);
    TString out = outputDir(variation, "pt_shape") + "pt_shape";
    TString dataPath = "output/" + variation + "/";
    CombinedPt shape;
    shape.load(variation);
    // Grid of b values: 0.00, 0.05, 0.10, ..., 50.00 (GeV/c)^-2
    // ---------------------------------------------------------------------------------
    const int nB = 1001;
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

    TFile *dataSkim = TFile::Open(dataPath+"data_skim/skim.root");
    TTree *dataTree = (TTree *)dataSkim->Get("uls");
    Double_t dataPairPt, dataW;
    Int_t dataInWindow;
    dataTree->SetBranchAddress("pair_pt", &dataPairPt);
    dataTree->SetBranchAddress("w", &dataW);
    dataTree->SetBranchAddress("in_window", &dataInWindow);
    for (Long64_t i = 0; i < dataTree->GetEntries(); i++) {
        dataTree->GetEntry(i);
        if (dataInWindow == 1) dataWin->Fill(std::nextafter(dataPairPt,0.), dataW);
        else dataOut->Fill(std::nextafter(dataPairPt,0.), dataW);
    }

    TFile *yieldFile = TFile::Open(dataPath+"yield_2d/yield_2d.root");
    double R = ((TParameter<double> *)yieldFile->Get("R_nominal"))->GetVal();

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


    double rcSum[nB][nPtBins]={}, rcFlat[nPtBins]={}, rcCombined[nPtBins]={};
    Long64_t nSelected = 0;
    forEachMcPair(variation, [&](const McPair &pair) {
        if (!pair.selected) return;
        ++nSelected;
        const double pt = pair.pt, flat = pair.weight * pair.pid;
        const double combined = flat * shape.weight(pt);
        int bin = dataPt->FindFixBin(pair.recoPt)-1;
        if(bin<0 || bin>=nPtBins) throw std::runtime_error("Pair outside reco bins");
        rcFlat[bin]+=flat;
        rcCombined[bin]+=combined;
        const double scale=flat*2*pt*shape.par[4]/shape.mean;
        const double fixed=combined-scale*std::exp(-shape.par[5]*pt*pt);
        for(int j=0;j<nB;j++) rcSum[j][bin]+=fixed+scale*std::exp(-bValue[j]*pt*pt);
    });
    auto raw = yieldFile->Get<TH1D>("proj_pt_sub");
    for (int i=1; i<=nPtBins; ++i)
        if (!raw || std::abs(raw->GetBinContent(i)-dataPt->GetBinContent(i))>1.e-9)
            throw std::runtime_error("Signal differs from step 5");
    if (!(totalSignal>0 && nSelected>0)) throw std::runtime_error("Empty slope scan");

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

    double totalCombined = 0;
    for (int bin = 0; bin < nPtBins; bin++) totalCombined += rcCombined[bin];
    double normCombined = totalSignal / totalCombined, chi2Combined = 0;
    for (int bin = 0; bin < nPtBins; bin++) {
        double signal   = dataPt->GetBinContent(bin + 1);
        double expected = normCombined * rcCombined[bin];
        double wOut     = dataOut->GetBinContent(bin + 1);
        double w2Out    = dataOut->GetBinError(bin + 1) * dataOut->GetBinError(bin + 1);
        double variance = k * (expected + R * wOut) + R * R * w2Out;
        chi2Combined += (signal - expected) * (signal - expected) / variance;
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
            // The interpolating parabola can dip just below zero near an exact match.
            chi2Best = std::max(0., yMid - 0.25 * (yLeft - yRight) * shift);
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


    FILE *summary = fopen(out + ".txt", "w");
    fprintf(summary, "# pT shape of the %s phi, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "data: fixed R = %.8f, k = %.3f, total signal = %.2f pairs\n", R, k, totalSignal);
    fprintf(summary, "MC: %lld selected pairs\n", nSelected);
    fprintf(summary, "Combined b_inc = %.8f, chi2/ndf = %.6f/1, flat chi2/ndf = %.6f/1\n", shape.par[5], chi2Combined, chi2Flat);
    fprintf(summary, "best_b = %.10f, b_low = %.10f, b_high = %.10f, chi2 = %.6f, ndf = 0\n", bBest,bLow,bHigh,chi2Best);
    fprintf(summary, "\npair pT [GeV/c]     data signal          rc at the best grid b (normalized to the data)\n");
    for (int i=0; i<nPtBins; ++i)
        fprintf(summary, "(%.7f, %.7f]   %7.2f +- %5.2f     %7.2f\n", ptEdges[i], ptEdges[i+1],
                dataPt->GetBinContent(i+1), dataPt->GetBinError(i+1), norm[best]*rcSum[best][i]);
    fclose(summary);
    printf("%s: combined chi2 %.5f, flat %.5f, reference ndf %d; scan minimum %.4f at b %.3f, crossings %.3f %.3f\n",
        out.Data(),chi2Combined,chi2Flat,nPtBins-1,chi2Best,bBest,bLow,bHigh);
    gROOT->cd();
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 550);
    canvas->Divide(2, 1);

    canvas->cd(1);
    gPad->SetLeftMargin(0.12);
    TGraph *scan = new TGraph(nB, bValue, chi2);
    scan->SetName("chi2_vs_b");
    scan->SetTitle(Form("Intermediate #phi, %d p_{T} bins: #chi^{2} of rc against data;b [(GeV/c)^{-2}];#chi^{2}", nPtBins));
    scan->SetMarkerStyle(20);
    scan->SetMarkerSize(0.5);
    scan->SetMinimum(0); scan->SetMaximum(std::max(chi2Best+1.5, *std::max_element(chi2,chi2+nB))*1.4);
    scan->Draw("ALP");
    TLine *oneSigma = new TLine(bValue[0], chi2Best + 1, bValue[nB - 1], chi2Best + 1);
    oneSigma->SetLineStyle(2);
    oneSigma->Draw();
    auto line=new TLine(shape.par[5],0,shape.par[5],chi2Best+1.2);
    line->SetLineColor(kBlue); line->SetLineStyle(2); line->Draw();
    TLatex label; label.SetNDC(); label.SetTextSize(.036);
    label.DrawLatex(.17,.83,Form("Combined input, b_{inc} = %.3f (GeV/c)^{-2}",shape.par[5]));
    label.DrawLatex(.17,.77,Form("Minimum at b_{inc} = %.2f, #chi^{2} = %.2f",bBest,chi2Best));
    if (bLow >= 0 && bHigh >= 0)
        label.DrawLatex(.17,.71,Form("#Delta#chi^{2} = 1 at b_{inc} = %.2f and %.2f",bLow,bHigh));
    canvas->cd(2); gPad->SetLeftMargin(.12);
    auto mcBest=(TH1D*)dataPt->Clone("rc_pt_best_b");
    auto mcCombined=(TH1D*)dataPt->Clone("rc_pt_combined");
    auto mcFlat=(TH1D*)dataPt->Clone("rc_pt_no_weight");
    for(int i=0;i<nPtBins;i++) {
        mcBest->SetBinContent(i+1,norm[best]*rcSum[best][i]);
        mcCombined->SetBinContent(i+1,normCombined*rcCombined[i]);
        mcFlat->SetBinContent(i+1,normFlat*rcFlat[i]);
        for(auto h:{mcBest,mcCombined,mcFlat}) h->SetBinError(i+1,0);
    }
    dataPt->SetTitle("Intermediate #phi;reconstructed pair p_{T} [GeV/c];Pairs per bin");
    dataPt->SetMarkerStyle(20); dataPt->SetLineColor(kBlack);
    dataPt->SetMinimum(std::min(0.,dataPt->GetMinimum()-1));
    dataPt->SetMaximum(2.3*dataPt->GetMaximum()); dataPt->Draw("E");
    mcFlat->SetLineColor(kGreen+2); mcFlat->SetLineStyle(7);
    mcCombined->SetLineColor(kBlue); mcCombined->SetLineStyle(2);
    mcBest->SetLineColor(kRed);
    for(auto h:{mcBest,mcCombined,mcFlat}) { h->SetLineWidth(2); h->Draw("HIST SAME"); }
    dataPt->Draw("E SAME");
    auto leg=new TLegend(.16,.64,.85,.88); leg->SetBorderSize(0); leg->SetFillStyle(0);
    leg->AddEntry(dataPt,"Data, background subtracted","pe");
    leg->AddEntry(mcCombined,Form("Combined, #chi^{2} = %.2f",chi2Combined),"l");
    leg->AddEntry(mcFlat,Form("Flat p_{T}, #chi^{2} = %.2f",chi2Flat),"l");
    leg->AddEntry(mcBest,"Slope scan minimum (diagnostic)","l"); leg->Draw();
    canvas->Print(out+".pdf"); canvas->Print(out+".png");
    TFile file(out+".root","RECREATE");
    scan->Write();
    for(auto h:{dataPt,dataWin,dataOut,mcCombined,mcFlat,mcBest}) h->Write();
    TParameter<double>("best_b",bBest).Write(); TParameter<double>("b_low",bLow).Write();
    TParameter<double>("b_high",bHigh).Write(); TParameter<double>("combined_b",shape.par[5]).Write();
    TParameter<double>("chi2_combined",chi2Combined).Write(); TParameter<double>("chi2_flat",chi2Flat).Write();
}
