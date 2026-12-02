// Run from mc_analysis/step1_coherent/, after read_minitree.C:
//     root -l -b -q bin_by_bin.C
//     root -l -b -q 'bin_by_bin.C("read_minitree.root", "bin_by_bin_flat_pt")'   MC without pT weight, for comparison
//
// Bin-by-bin correction of the coherent phi yields, in 1-D: pair pT and pair rapidity.
//
//     corrected yield (bin) = S (bin) / [ rc / mc ] (bin)
//
// S        data: background-subtracted, pileup-weighted pairs per bin, the projections of the 2-D
//          cells (proj_pt_sub, proj_y_sub) from data_analysis/mass_fit_yield/yield_2d.C
// rc / mc  MC:   selected pairs in the bin of RECONSTRUCTED pT (or y), over generated pairs in the
//          bin of generated pT (or y); effBinByBinPtHist, effBinByBinYHist from read_minitree.C.
//          It contains the efficiency of the whole selection and the net migration between bins.
//
// The corrected yield is the number of phi -> K+K- produced with |Vz + 5| <= 45 cm in
//     pT bin: |y| < 0.5          y bin: pT <= 0.1 GeV/c
// It is NOT corrected for: kaon PID, trigger, the Vz cut, luminosity, branching ratio.
//
// Errors: the data error and the MC statistical error, added in quadrature (the MC one is below 1%).
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include <cmath>
#include <cstdio>

void bin_by_bin(const char *mcFileName = "read_minitree_ptweight.root", const char *outName = "bin_by_bin")
{
    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open("../../data_analysis/mass_fit_yield/output_2d/coherent/yield_2d_coherent.root");
    TH1D *dataPt = (TH1D *)dataFile->Get("proj_pt_sub"); // S per pT bin
    TH1D *dataY = (TH1D *)dataFile->Get("proj_y_sub");   // S per y bin

    TFile *mcFile = TFile::Open(mcFileName);
    TH1D *effPt = (TH1D *)mcFile->Get("effBinByBinPtHist"); // rc / mc per pT bin
    TH1D *effY = (TH1D *)mcFile->Get("effBinByBinYHist");   // rc / mc per y bin

    const int nPtBins = dataPt->GetNbinsX();
    const int nYBins = dataY->GetNbinsX();
    if (effPt->GetNbinsX() != nPtBins || effY->GetNbinsX() != nYBins)
    {
        printf("data and MC have different bins, stop\n");
        return;
    }

    // ---------------------------------------------------------------------------------
    // Output histograms: corrected pairs per bin, and divided by the bin width
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *corrPt = (TH1D *)dataPt->Clone("corrected_pt");
    corrPt->SetTitle("corrected yield;pair p_{T} [GeV/c];#phi per bin");
    TH1D *corrY = (TH1D *)dataY->Clone("corrected_y");
    corrY->SetTitle("corrected yield;pair y;#phi per bin");
    TH1D *dNdPt = (TH1D *)dataPt->Clone("dN_dpt");
    dNdPt->SetTitle("corrected yield, |y| < 0.5;pair p_{T} [GeV/c];dN/dp_{T} [(GeV/c)^{-1}]");
    TH1D *dNdY = (TH1D *)dataY->Clone("dN_dy");
    dNdY->SetTitle("corrected yield, p_{T} #leq 0.1 GeV/c;pair y;dN/dy");

    // ---------------------------------------------------------------------------------
    // pair pT
    // ---------------------------------------------------------------------------------
    printf("\ncoherent phi, bin-by-bin correction, MC: %s\n", mcFileName);
    printf("\npair pT [GeV/c]      S (data)          rc / mc       corrected phi       dN/dpT [1/(GeV/c)]\n");
    double totalPt = 0, totalPtError2 = 0, totalDataPt = 0;
    for (int bin = 1; bin <= nPtBins; bin++)
    {
        double signal = dataPt->GetBinContent(bin), signalError = dataPt->GetBinError(bin);
        double eff = effPt->GetBinContent(bin), effError = effPt->GetBinError(bin);
        double width = dataPt->GetBinWidth(bin);

        double corrected = signal / eff;
        double errorFromData = signalError / eff;
        double errorFromMC = corrected * effError / eff;
        double correctedError = std::sqrt(errorFromData * errorFromData + errorFromMC * errorFromMC);

        corrPt->SetBinContent(bin, corrected);
        corrPt->SetBinError(bin, correctedError);
        dNdPt->SetBinContent(bin, corrected / width);
        dNdPt->SetBinError(bin, correctedError / width);

        totalPt += corrected;
        totalPtError2 += correctedError * correctedError;
        totalDataPt += signal;

        printf("%.3f - %.3f    %6.2f +- %5.2f    %.5f    %7.0f +- %5.0f    %8.0f +- %6.0f\n", dataPt->GetBinLowEdge(bin),
               dataPt->GetBinLowEdge(bin + 1), signal, signalError, eff, corrected, correctedError, corrected / width, correctedError / width);
    }
    printf("sum              %6.2f                          %7.0f +- %5.0f\n", totalDataPt, totalPt, std::sqrt(totalPtError2));

    // ---------------------------------------------------------------------------------
    // pair rapidity
    // ---------------------------------------------------------------------------------
    printf("\npair y               S (data)          rc / mc       corrected phi       dN/dy\n");
    double totalY = 0, totalYError2 = 0, totalDataY = 0;
    for (int bin = 1; bin <= nYBins; bin++)
    {
        double signal = dataY->GetBinContent(bin), signalError = dataY->GetBinError(bin);
        double eff = effY->GetBinContent(bin), effError = effY->GetBinError(bin);
        double width = dataY->GetBinWidth(bin);

        double corrected = signal / eff;
        double errorFromData = signalError / eff;
        double errorFromMC = corrected * effError / eff;
        double correctedError = std::sqrt(errorFromData * errorFromData + errorFromMC * errorFromMC);

        corrY->SetBinContent(bin, corrected);
        corrY->SetBinError(bin, correctedError);
        dNdY->SetBinContent(bin, corrected / width);
        dNdY->SetBinError(bin, correctedError / width);

        totalY += corrected;
        totalYError2 += correctedError * correctedError;
        totalDataY += signal;

        printf("%5.2f to %5.2f    %6.2f +- %5.2f    %.5f    %7.0f +- %5.0f    %8.0f +- %6.0f\n", dataY->GetBinLowEdge(bin),
               dataY->GetBinLowEdge(bin + 1), signal, signalError, eff, corrected, correctedError, corrected / width, correctedError / width);
    }
    printf("sum              %6.2f                          %7.0f +- %5.0f\n", totalDataY, totalY, std::sqrt(totalYError2));

    // ---------------------------------------------------------------------------------
    // Plot: data S, rc / mc, corrected yield;  top row pT, bottom row rapidity
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1500, 900);
    canvas->Divide(3, 2);

    canvas->cd(1);
    gPad->SetLeftMargin(0.14);
    dataPt->SetTitle("data, background subtracted;pair p_{T} [GeV/c];pairs per bin");
    dataPt->SetMarkerStyle(20);
    dataPt->SetLineColor(kBlack);
    dataPt->SetMinimum(0);
    dataPt->Draw("E");

    canvas->cd(2);
    gPad->SetLeftMargin(0.14);
    effPt->SetTitle("MC, rc / mc;pair p_{T} [GeV/c];rc / mc");
    effPt->SetMarkerStyle(20);
    effPt->SetLineColor(kBlue);
    effPt->SetMarkerColor(kBlue);
    effPt->SetMinimum(0);
    effPt->Draw("E");

    canvas->cd(3);
    gPad->SetLeftMargin(0.14);
    dNdPt->SetMarkerStyle(20);
    dNdPt->SetLineColor(kRed);
    dNdPt->SetMarkerColor(kRed);
    dNdPt->SetMinimum(0);
    dNdPt->Draw("E");

    canvas->cd(4);
    gPad->SetLeftMargin(0.14);
    dataY->SetTitle("data, background subtracted;pair y;pairs per bin");
    dataY->SetMarkerStyle(20);
    dataY->SetLineColor(kBlack);
    dataY->SetMinimum(0);
    dataY->Draw("E");

    canvas->cd(5);
    gPad->SetLeftMargin(0.14);
    effY->SetTitle("MC, rc / mc;pair y;rc / mc");
    effY->SetMarkerStyle(20);
    effY->SetLineColor(kBlue);
    effY->SetMarkerColor(kBlue);
    effY->SetMinimum(0);
    effY->Draw("E");

    canvas->cd(6);
    gPad->SetLeftMargin(0.14);
    dNdY->SetMarkerStyle(20);
    dNdY->SetLineColor(kRed);
    dNdY->SetMarkerColor(kRed);
    dNdY->SetMinimum(0);
    dNdY->Draw("E");

    canvas->Print(Form("%s.pdf", outName));
    canvas->Print(Form("%s.png", outName));

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("%s.root", outName), "RECREATE");
    corrPt->Write();
    corrY->Write();
    dNdPt->Write();
    dNdY->Write();
    dataPt->Write("data_pt");
    dataY->Write("data_y");
    effPt->Write("rc_over_mc_pt");
    effY->Write("rc_over_mc_y");
    out->Close();
}
