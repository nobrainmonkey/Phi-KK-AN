// Run from mc_analysis/step1_coherent/, after read_minitree.C, bin_by_bin.C, and unfolding/unfolding.C:
//     root -l -b -q bin_by_bin_2d.C
//     root -l -b -q 'bin_by_bin_2d.C("read_minitree.root", "bin_by_bin_2d_flat_pt")'
//
// 2-D bin-by-bin correction of coherent phi yields:
//     N(pT, y) = S(y, pT) / [rc / mc](pT, y)
// then projected onto 1-D pair pT and pair rapidity y (no 2-D unfolding).
//
// Note axis convention:
//     data yield_2d_sub      : X = pair y (3 bins),  Y = pair pT (4 bins)
//     MC   effBinByBinPtYHist: X = pair pT (4 bins), Y = pair y (3 bins)

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void bin_by_bin_2d(const char *mcFileName = "read_minitree_ptweight.root",
                   const char *outName = "bin_by_bin_2d")
{
    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open("../../data_analysis/mass_fit_yield/output_2d/coherent/yield_2d_coherent.root");
    TH2D *data2d = (TH2D *)dataFile->Get("yield_2d_sub"); // X = y, Y = pT

    TFile *mcFile = TFile::Open(mcFileName);
    TH2D *eff2d = (TH2D *)mcFile->Get("effBinByBinPtYHist"); // X = pT, Y = y

    TFile *bbb1dFile = TFile::Open("bin_by_bin.root");
    TH1D *bbb1d_dNdPt = bbb1dFile ? (TH1D *)bbb1dFile->Get("dN_dpt") : nullptr;
    TH1D *bbb1d_dNdY  = bbb1dFile ? (TH1D *)bbb1dFile->Get("dN_dy")  : nullptr;

    TFile *unfFile = TFile::Open("unfolding/unfolding.root");
    TH1D *unf_dNdPt = unfFile ? (TH1D *)unfFile->Get("dN_dpt") : nullptr;
    TH1D *unf_dNdY  = unfFile ? (TH1D *)unfFile->Get("dN_dy")  : nullptr;

    const int nPt = eff2d->GetNbinsX();
    const int nY  = eff2d->GetNbinsY();
    if (data2d->GetNbinsY() != nPt || data2d->GetNbinsX() != nY) {
        printf("2D bin mismatch between data (%d x %d) and MC (%d x %d)\n",
               data2d->GetNbinsX(), data2d->GetNbinsY(), nPt, nY);
        return;
    }

    // ---------------------------------------------------------------------------------
    // Book 2-D corrected map and 1-D projections
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH2D *corr2d = (TH2D *)eff2d->Clone("corrected_2d");
    corr2d->SetTitle("Coherent 2-D bin-by-bin yield;pair p_{T} [GeV/c];pair y");
    corr2d->Reset();

    TH1D *corrPt = (TH1D *)eff2d->ProjectionX("corrected_pt");
    corrPt->SetTitle("2-D bin-by-bin yield;pair p_{T} [GeV/c];#phi per bin");
    corrPt->Reset();
    TH1D *dNdPt = (TH1D *)corrPt->Clone("dN_dpt");
    dNdPt->SetTitle("Coherent dN/dp_{T} (|y| < 0.5);pair p_{T} [GeV/c];dN/dp_{T} [(GeV/c)^{-1}]");

    TH1D *corrY = (TH1D *)eff2d->ProjectionY("corrected_y");
    corrY->SetTitle("2-D bin-by-bin yield;pair y;#phi per bin");
    corrY->Reset();
    TH1D *dNdY = (TH1D *)corrY->Clone("dN_dy");
    dNdY->SetTitle("Coherent dN/dy (p_{T} #leq 0.1 GeV/c);pair y;dN/dy");

    // ---------------------------------------------------------------------------------
    // Cell-by-cell 2-D division: N(ipt, iy) = S(iy, ipt) / eff(ipt, iy)
    // ---------------------------------------------------------------------------------
    printf("\nCoherent 2-D bin-by-bin correction, MC: %s\n", mcFileName);
    printf("\n2-D cells: (pT bin, y bin)   S (data)       rc/mc(2D)    corrected phi\n");
    for (int ipt = 1; ipt <= nPt; ipt++) {
        for (int iy = 1; iy <= nY; iy++) {
            double s    = data2d->GetBinContent(iy, ipt);
            double sErr = data2d->GetBinError(iy, ipt);
            double eff  = eff2d->GetBinContent(ipt, iy);
            double eErr = eff2d->GetBinError(ipt, iy);

            double val = (eff > 0) ? s / eff : 0.0;
            double errD = (eff > 0) ? sErr / eff : 0.0;
            double errM = (eff > 0) ? val * eErr / eff : 0.0;
            double err  = std::sqrt(errD * errD + errM * errM);

            corr2d->SetBinContent(ipt, iy, val);
            corr2d->SetBinError(ipt, iy, err);

            printf("  [%.3f,%.3f] x [%5.2f,%5.2f]  %5.2f +- %4.2f   %.5f    %6.1f +- %5.1f\n",
                   eff2d->GetXaxis()->GetBinLowEdge(ipt), eff2d->GetXaxis()->GetBinUpEdge(ipt),
                   eff2d->GetYaxis()->GetBinLowEdge(iy),  eff2d->GetYaxis()->GetBinUpEdge(iy),
                   s, sErr, eff, val, err);
        }
    }

    // ---------------------------------------------------------------------------------
    // Project 2-D corrected yield onto pT and y
    // ---------------------------------------------------------------------------------
    double totalPt = 0, totalPtVar = 0;
    printf("\nProjected pair pT (2-D bin-by-bin vs 1-D bin-by-bin vs 1-D unfolding):\n");
    printf("pT [GeV/c]        2D BBB yield       2D dN/dpT          1D BBB dN/dpT      1D Unf dN/dpT\n");
    for (int ipt = 1; ipt <= nPt; ipt++) {
        double sum = 0, var = 0;
        for (int iy = 1; iy <= nY; iy++) {
            sum += corr2d->GetBinContent(ipt, iy);
            var += std::pow(corr2d->GetBinError(ipt, iy), 2);
        }
        double err = std::sqrt(var);
        double w   = corrPt->GetBinWidth(ipt);
        corrPt->SetBinContent(ipt, sum);
        corrPt->SetBinError(ipt, err);
        dNdPt->SetBinContent(ipt, sum / w);
        dNdPt->SetBinError(ipt, err / w);
        totalPt    += sum;
        totalPtVar += var;

        printf("%.3f - %.3f   %6.1f +- %5.1f   %7.0f +- %5.0f",
               corrPt->GetBinLowEdge(ipt), corrPt->GetBinLowEdge(ipt + 1), sum, err, sum / w, err / w);
        if (bbb1d_dNdPt) printf("   %7.0f +- %5.0f", bbb1d_dNdPt->GetBinContent(ipt), bbb1d_dNdPt->GetBinError(ipt));
        if (unf_dNdPt)   printf("   %7.0f +- %5.0f", unf_dNdPt->GetBinContent(ipt),   unf_dNdPt->GetBinError(ipt));
        printf("\n");
    }
    printf("Sum             %6.1f +- %5.1f\n", totalPt, std::sqrt(totalPtVar));

    double totalY = 0, totalYVar = 0;
    printf("\nProjected pair y (2-D bin-by-bin vs 1-D bin-by-bin vs 1-D unfolding):\n");
    printf("y                 2D BBB yield       2D dN/dy           1D BBB dN/dy       1D Unf dN/dy\n");
    for (int iy = 1; iy <= nY; iy++) {
        double sum = 0, var = 0;
        for (int ipt = 1; ipt <= nPt; ipt++) {
            sum += corr2d->GetBinContent(ipt, iy);
            var += std::pow(corr2d->GetBinError(ipt, iy), 2);
        }
        double err = std::sqrt(var);
        double w   = corrY->GetBinWidth(iy);
        corrY->SetBinContent(iy, sum);
        corrY->SetBinError(iy, err);
        dNdY->SetBinContent(iy, sum / w);
        dNdY->SetBinError(iy, err / w);
        totalY    += sum;
        totalYVar += var;

        printf("%5.2f to %5.2f   %6.1f +- %5.1f   %7.0f +- %5.0f",
               corrY->GetBinLowEdge(iy), corrY->GetBinLowEdge(iy + 1), sum, err, sum / w, err / w);
        if (bbb1d_dNdY) printf("   %7.0f +- %5.0f", bbb1d_dNdY->GetBinContent(iy), bbb1d_dNdY->GetBinError(iy));
        if (unf_dNdY)   printf("   %7.0f +- %5.0f", unf_dNdY->GetBinContent(iy),   unf_dNdY->GetBinError(iy));
        printf("\n");
    }
    printf("Sum             %6.1f +- %5.1f\n", totalY, std::sqrt(totalYVar));

    // ---------------------------------------------------------------------------------
    // Plot 2x2: 2D efficiency, 2D corrected yield, 1D dN/dpT comparison, 1D dN/dy comparison
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".3g");
    TCanvas *c = new TCanvas("c2d", "Coherent 2D bin-by-bin", 1300, 920);
    c->Divide(2, 2);

    c->cd(1); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.16);
    TH2D *effDraw = (TH2D *)eff2d->Clone("effDraw");
    effDraw->SetTitle("Coherent 2-D MC rc/mc;pair p_{T} [GeV/c];pair y");
    effDraw->SetMarkerSize(1.5);
    effDraw->Draw("COLZ TEXT");

    c->cd(2); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.16);
    corr2d->SetMarkerSize(1.5);
    corr2d->Draw("COLZ TEXT");

    // Bottom-left: dN/dpT comparison
    c->cd(3); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04);
    TH1D *fPt = new TH1D("fPt2d", "Coherent dN/dp_{T} (|y| < 0.5);pair p_{T} [GeV/c];dN / dp_{T} [10^{3} (GeV/c)^{-1}]", 10, 0.0, 0.105);
    fPt->SetMinimum(0); fPt->SetMaximum(175);
    fPt->Draw();

    TGraphErrors *gPt2D = new TGraphErrors(nPt);
    TGraphErrors *gPt1D = new TGraphErrors(nPt);
    TGraphErrors *gPtUn = new TGraphErrors(nPt);
    for (int b = 1; b <= nPt; b++) {
        double x = dNdPt->GetBinCenter(b), dx = 0.0020;
        gPt2D->SetPoint(b - 1, x,      dNdPt->GetBinContent(b) / 1000.0);
        gPt2D->SetPointError(b - 1, 0, dNdPt->GetBinError(b)   / 1000.0);
        if (bbb1d_dNdPt) {
            gPt1D->SetPoint(b - 1, x - dx, bbb1d_dNdPt->GetBinContent(b) / 1000.0);
            gPt1D->SetPointError(b - 1, 0, bbb1d_dNdPt->GetBinError(b)   / 1000.0);
        }
        if (unf_dNdPt) {
            gPtUn->SetPoint(b - 1, x + dx, unf_dNdPt->GetBinContent(b) / 1000.0);
            gPtUn->SetPointError(b - 1, 0, unf_dNdPt->GetBinError(b)   / 1000.0);
        }
    }
    gPt1D->SetMarkerStyle(20); gPt1D->SetMarkerColor(kBlack);     gPt1D->SetLineColor(kBlack);     gPt1D->SetLineWidth(2);
    gPt2D->SetMarkerStyle(22); gPt2D->SetMarkerColor(kGreen + 2); gPt2D->SetLineColor(kGreen + 2); gPt2D->SetLineWidth(2); gPt2D->SetMarkerSize(1.2);
    gPtUn->SetMarkerStyle(21); gPtUn->SetMarkerColor(kRed + 1);   gPtUn->SetLineColor(kRed + 1);   gPtUn->SetLineWidth(2);
    if (bbb1d_dNdPt) gPt1D->Draw("P SAME");
    gPt2D->Draw("P SAME");
    if (unf_dNdPt)   gPtUn->Draw("P SAME");

    TLegend *legPt = new TLegend(0.18, 0.70, 0.68, 0.88);
    legPt->SetBorderSize(0); legPt->SetFillStyle(0); legPt->SetTextSize(0.038);
    if (bbb1d_dNdPt) legPt->AddEntry(gPt1D, "1-D bin-by-bin (rc/mc)", "pe");
    legPt->AddEntry(gPt2D, "2-D bin-by-bin (rc/mc)", "pe");
    if (unf_dNdPt)   legPt->AddEntry(gPtUn, "1-D unfolding (Iter 3)", "pe");
    legPt->Draw();

    // Bottom-right: dN/dy comparison
    c->cd(4); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04);
    TH1D *fY = new TH1D("fY2d", "Coherent dN/dy (p_{T} #leq 0.1 GeV/c);pair y;dN / dy [10^{3}]", 10, -0.55, 0.55);
    fY->SetMinimum(0); fY->SetMaximum(12);
    fY->Draw();

    TGraphErrors *gY2D = new TGraphErrors(nY);
    TGraphErrors *gY1D = new TGraphErrors(nY);
    TGraphErrors *gYUn = new TGraphErrors(nY);
    for (int b = 1; b <= nY; b++) {
        double x = dNdY->GetBinCenter(b), dx = 0.025;
        gY2D->SetPoint(b - 1, x,      dNdY->GetBinContent(b) / 1000.0);
        gY2D->SetPointError(b - 1, 0, dNdY->GetBinError(b)   / 1000.0);
        if (bbb1d_dNdY) {
            gY1D->SetPoint(b - 1, x - dx, bbb1d_dNdY->GetBinContent(b) / 1000.0);
            gY1D->SetPointError(b - 1, 0, bbb1d_dNdY->GetBinError(b)   / 1000.0);
        }
        if (unf_dNdY) {
            gYUn->SetPoint(b - 1, x + dx, unf_dNdY->GetBinContent(b) / 1000.0);
            gYUn->SetPointError(b - 1, 0, unf_dNdY->GetBinError(b)   / 1000.0);
        }
    }
    gY1D->SetMarkerStyle(20); gY1D->SetMarkerColor(kBlack);     gY1D->SetLineColor(kBlack);     gY1D->SetLineWidth(2);
    gY2D->SetMarkerStyle(22); gY2D->SetMarkerColor(kGreen + 2); gY2D->SetLineColor(kGreen + 2); gY2D->SetLineWidth(2); gY2D->SetMarkerSize(1.2);
    gYUn->SetMarkerStyle(21); gYUn->SetMarkerColor(kRed + 1);   gYUn->SetLineColor(kRed + 1);   gYUn->SetLineWidth(2);
    if (bbb1d_dNdY) gY1D->Draw("P SAME");
    gY2D->Draw("P SAME");
    if (unf_dNdY)   gYUn->Draw("P SAME");

    TLegend *legY = new TLegend(0.18, 0.70, 0.68, 0.88);
    legY->SetBorderSize(0); legY->SetFillStyle(0); legY->SetTextSize(0.038);
    if (bbb1d_dNdY) legY->AddEntry(gY1D, "1-D bin-by-bin (rc/mc)", "pe");
    legY->AddEntry(gY2D, "2-D bin-by-bin (rc/mc)", "pe");
    if (unf_dNdY)   legY->AddEntry(gYUn, "1-D unfolding (Iter 3)", "pe");
    legY->Draw();

    c->Print(Form("%s.pdf", outName));
    c->Print(Form("%s.png", outName));

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("%s.root", outName), "RECREATE");
    corr2d->Write();
    corrPt->Write();
    corrY->Write();
    dNdPt->Write();
    dNdY->Write();
    eff2d->Write("rc_over_mc_2d");
    data2d->Write("data_2d");
    out->Close();
}
