// Run in mc_analysis/step3_intermediate after compare_pt.C:
//   root -l -b -q bin_by_bin.C
//   root -l -b -q 'bin_by_bin.C("nominal","flat")'
//   root -l -b -q 'bin_by_bin.C("equal_pt2","combined")'
//   root -l -b -q 'bin_by_bin.C("equal_pt2","flat")'
// As in step2_incoherent, use step 5 sideband yields S divided by rc/mc.
// This includes the PID pass probability. No additional scale factors.
// compare_pt.root supplies the same pT ratios with the weighted overlap
// covariance for their MC errors. The one rapidity bin is an integrated check.
#include "TString.h"
#include "TParameter.h"
#include <stdexcept>
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void bin_by_bin(TString variation = "nominal", TString model = "combined")
{
    const bool bestB = model == "best_b";
    if ((variation != "nominal" && variation != "equal_pt2") || (!bestB && model != "combined" && model != "flat"))
        throw std::invalid_argument("Choose nominal/equal_pt2 and combined/flat/best_b");
    TString folder = variation == "equal_pt2" ? "equal_pt2/" : "";
    TString mcFileName = folder + (bestB ? "read_minitree_best_b.root" : model == "flat" ? "read_minitree.root" : "read_minitree_combined.root");
    TString outName = folder + (bestB ? "bin_by_bin_best_b" : model == "flat" ? "bin_by_bin_flat_pt" : "bin_by_bin");
    TFile dataFile("../../results/intermediate/output/" + variation + "/yield_2d/yield_2d.root");
    TFile mcFile(mcFileName);
    TFile ratios(bestB ? "compare_pt_best_b.root" : "compare_pt.root");
    TH1D *dataPt = dataFile.Get<TH1D>("proj_pt_sub");
    TH1D *dataY = dataFile.Get<TH1D>("proj_y_sub");
    TH1D *effPt = ratios.Get<TH1D>(variation + "/" + model + "/rc_over_mc_pt");
    TH1D *rawEff = mcFile.Get<TH1D>("effBinByBinPtHist");
    TH1D *effY = mcFile.Get<TH1D>("effBinByBinYHist");
    if (!dataPt || !dataY || !effPt || !rawEff || !effY) throw std::runtime_error("Missing bin-by-bin inputs");
    for (int i = 1; i <= dataPt->GetNbinsX(); i++) {
        if (std::abs(dataPt->GetBinLowEdge(i)-effPt->GetBinLowEdge(i)) > 1e-12 ||
            std::abs(dataPt->GetBinWidth(i)-effPt->GetBinWidth(i)) > 1e-12 ||
            std::abs(rawEff->GetBinContent(i)-effPt->GetBinContent(i)) > 1e-12 ||
            !(effPt->GetBinContent(i) > 0)) throw std::runtime_error("Mismatched pT bins or efficiencies");
    }
    const int nPtBins = dataPt->GetNbinsX();
    const int nYBins  = dataY->GetNbinsX();
    if (effPt->GetNbinsX() != nPtBins || effY->GetNbinsX() != nYBins)
    {
        printf("data and MC have different bins, stop\n");
        return;
    }

    // ---------------------------------------------------------------------------------
    // Output histograms
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *corrPt = (TH1D *)dataPt->Clone("corrected_pt");
    corrPt->SetTitle("corrected yield;pair p_{T} [GeV/c];#phi per bin");
    TH1D *corrY = (TH1D *)dataY->Clone("corrected_y");
    corrY->SetTitle("corrected yield;pair y;#phi per bin");
    TH1D *dNdPt = (TH1D *)dataPt->Clone("dN_dpt");
    dNdPt->SetTitle("corrected yield, |y| < 0.5;pair p_{T} [GeV/c];dN/dp_{T} [(GeV/c)^{-1}]");
    TH1D *dNdY = (TH1D *)dataY->Clone("dN_dy");
    dNdY->SetTitle("corrected yield, 0.1 < p_{T} #leq 0.3 GeV/c;pair y;dN/dy");

    // ---------------------------------------------------------------------------------
    // pair pT
    // ---------------------------------------------------------------------------------
    printf("\nintermediate phi, bin-by-bin correction, MC: %s\n", mcFileName.Data());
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

        printf("%.3f - %.3f    %6.2f +- %5.2f    %.5f    %7.1f +- %5.1f    %8.1f +- %6.1f\n",
               dataPt->GetBinLowEdge(bin), dataPt->GetBinLowEdge(bin + 1),
               signal, signalError, eff, corrected, correctedError, corrected / width, correctedError / width);
    }
    // The same R is used for the two pT bins. Include its off-diagonal term in the sum.
    auto wout = dataFile.Get<TH1D>("proj_pt_wout");
    double sigmaR = dataFile.Get<TParameter<double>>("R_sigma")->GetVal();
    double covData = wout->GetBinContent(1)*wout->GetBinContent(2)*sigmaR*sigmaR;
    totalPtError2 += 2*covData/(effPt->GetBinContent(1)*effPt->GetBinContent(2));
    printf("sum              %6.2f                          %7.1f +- %5.1f\n", totalDataPt, totalPt, std::sqrt(totalPtError2));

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

        printf("%5.2f to %5.2f    %6.2f +- %5.2f    %.5f    %7.1f +- %5.1f    %8.1f +- %6.1f\n",
               dataY->GetBinLowEdge(bin), dataY->GetBinLowEdge(bin + 1),
               signal, signalError, eff, corrected, correctedError, corrected / width, correctedError / width);
    }
    printf("sum              %6.2f                          %7.1f +- %5.1f\n", totalDataY, totalY, std::sqrt(totalYError2));

    // ---------------------------------------------------------------------------------
    // Plot: data S, rc / mc, corrected yield; top row pT, bottom row rapidity
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1500, bestB ? 460 : 900);
    canvas->Divide(3, bestB ? 1 : 2);

    canvas->cd(1); gPad->SetLeftMargin(0.14);
    dataPt->SetTitle("data, background subtracted;pair p_{T} [GeV/c];pairs per bin");
    dataPt->SetMarkerStyle(20); dataPt->SetLineColor(kBlack); dataPt->SetMinimum(0); dataPt->Draw("E");

    canvas->cd(2); gPad->SetLeftMargin(0.14);
    effPt->SetTitle("MC, rc / mc;pair p_{T} [GeV/c];rc / mc");
    effPt->SetMarkerStyle(20); effPt->SetLineColor(kBlue); effPt->SetMarkerColor(kBlue); effPt->SetMinimum(0); effPt->Draw("E");

    canvas->cd(3); gPad->SetLeftMargin(0.14);
    dNdPt->SetMarkerStyle(20); dNdPt->SetLineColor(kRed); dNdPt->SetMarkerColor(kRed); dNdPt->SetMinimum(0); dNdPt->Draw("E");

    if (!bestB) {
        canvas->cd(4); gPad->SetLeftMargin(0.14);
        dataY->SetTitle("data, background subtracted;pair y;pairs per bin");
        dataY->SetMarkerStyle(20); dataY->SetLineColor(kBlack); dataY->SetMinimum(0); dataY->Draw("E");

        canvas->cd(5); gPad->SetLeftMargin(0.14);
        effY->SetTitle("MC, rc / mc;pair y;rc / mc");
        effY->SetMarkerStyle(20); effY->SetLineColor(kBlue); effY->SetMarkerColor(kBlue); effY->SetMinimum(0); effY->Draw("E");

        canvas->cd(6); gPad->SetLeftMargin(0.14);
        dNdY->SetMarkerStyle(20); dNdY->SetLineColor(kRed); dNdY->SetMarkerColor(kRed); dNdY->SetMinimum(0); dNdY->Draw("E");

    }
    canvas->Print(Form("%s.pdf", outName.Data()));
    canvas->Print(Form("%s.png", outName.Data()));

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("%s.root", outName.Data()), "RECREATE");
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
