// Run from mc_analysis/event_weight/ after mc_skimmer.C:  root -l -b -q fill_zdc_weight.C
// 2-D event weight for the MC (coherent and incoherent samples) in (fill, ZDC coincidence rate):
// w(fill, R) = data(fill, R) / MC(fill, R), both normalized to unit integral.
// Data: all zdcmb events, hAllEventZDCCoincidenceRateVsFill (10 Hz bins), rebinned.
// MC: every generated event of the MC tuple (fill and rate of the zero-bias event).
// Both samples cover the same six fills. Cells with MC but no data get w = 0.
// Use: w = w_fill_zdc->GetBinContent(w_fill_zdc->FindBin(fill, zdcRate)).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>

void fill_zdc_weight(const char *mcFile = "../mc_event_tuple.root",
                     const char *dataFile = "../../data/phi-kk-mudst.root")
{
    const int nFill = 6;
    int fills[nFill] = {24423, 24430, 24438, 24440, 24442, 24443};
    // x: one bin per fill (same axis as the data histogram); y: 100 Hz bins.
    int nFillBins = 100;
    double fillMin = 24400, fillMax = 24500;
    int nRate = 54;
    double rateMin = 1300, rateMax = 6700; // Hz

    // Data, rebinned to 100 Hz in rate.
    TFile *data = TFile::Open(dataFile);
    TH2D *hAll = (TH2D *)data->Get("hAllEventZDCCoincidenceRateVsFill");
    gROOT->cd();
    TH2D *hData = new TH2D("fill_zdc_data", ";Fill;ZDC coincidence rate [Hz]", nFillBins, fillMin, fillMax, nRate, rateMin, rateMax);
    double dataOutside = 0;
    for (int ix = 1; ix <= hAll->GetNbinsX(); ix++)
        for (int iy = 1; iy <= hAll->GetNbinsY(); iy++)
        {
            double n = hAll->GetBinContent(ix, iy);
            if (n <= 0) continue;
            int bx = hData->GetXaxis()->FindBin(hAll->GetXaxis()->GetBinCenter(ix));
            int by = hData->GetYaxis()->FindBin(hAll->GetYaxis()->GetBinCenter(iy));
            if (bx < 1 || bx > nFillBins || by < 1 || by > nRate)
            {
                dataOutside += n;
                continue;
            }
            hData->SetBinContent(bx, by, hData->GetBinContent(bx, by) + n);
        }
    // Poisson errors (SetBinContent does not track them).
    for (int bx = 1; bx <= nFillBins; bx++)
        for (int by = 1; by <= nRate; by++)
            hData->SetBinError(bx, by, std::sqrt(hData->GetBinContent(bx, by)));
    printf("data events %.0f, outside the binning: %.0f\n", hAll->Integral(), dataOutside);

    // MC: every generated event.
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    gROOT->cd();
    TH2D *hMC = new TH2D("fill_zdc_mc", ";Fill;ZDC coincidence rate [Hz]", nFillBins, fillMin, fillMax, nRate, rateMin, rateMax);
    hMC->Sumw2();
    eventTree->Project("fill_zdc_mc", "zdcRate:fill");
    printf("MC events %lld, outside the binning: %.0f\n", eventTree->GetEntries(), eventTree->GetEntries() - hMC->Integral());

    hData->Scale(1. / hData->Integral());
    hMC->Scale(1. / hMC->Integral());
    TH2D *hWeight = (TH2D *)hData->Clone("w_fill_zdc");
    hWeight->Divide(hMC);
    hWeight->SetTitle(";Fill;ZDC coincidence rate [Hz]");

    // Diagnostics: data in cells without MC (not represented), MC in cells without
    // data (w = 0), and the effective MC fraction n_eff / N = (sum w)^2 / (N sum w^2).
    double dataNoMC = 0, mcNoData = 0, sumW = 0, sumW2 = 0, wMin = 1e9, wMax = 0;
    for (int bx = 1; bx <= nFillBins; bx++)
        for (int by = 1; by <= nRate; by++)
        {
            double d = hData->GetBinContent(bx, by), m = hMC->GetBinContent(bx, by);
            if (d > 0 && m == 0) dataNoMC += d;
            if (m > 0 && d == 0) mcNoData += m;
            if (m == 0) continue;
            double w = hWeight->GetBinContent(bx, by);
            sumW += m * w;
            sumW2 += m * w * w;
            if (d > 0 && w < wMin) wMin = w;
            if (w > wMax) wMax = w;
        }
    printf("data in cells without MC: %.3f%%, MC in cells without data: %.3f%%\n", 100 * dataNoMC, 100 * mcNoData);
    printf("weights %.3f - %.3f, n_eff / N = %.3f\n", wMin, wMax, sumW * sumW / sumW2);

    TFile *out = new TFile("fill_zdc_weight.root", "RECREATE");
    hData->Write();
    hMC->Write();
    hWeight->Write();
    out->Close();

    // The weight map.
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    TCanvas *c = new TCanvas("c", "", 900, 700);
    c->SetRightMargin(0.15);
    hWeight->GetXaxis()->SetRangeUser(24420, 24446);
    hWeight->GetYaxis()->SetRangeUser(1300, 5000);
    hWeight->GetZaxis()->SetTitle("w = data / MC");
    hWeight->SetMinimum(0);
    hWeight->SetMaximum(3);
    hWeight->Draw("COLZ");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.032);
    text.DrawLatex(0.12, 0.93, "w(fill, R_{ZDC}) = data / MC, both normalized; 100 Hz rate bins");
    c->Print("fill_zdc_weight.pdf");

    // Rate per fill, data vs MC (normalized over all fills, so the
    // integrals give the fill fractions).
    TCanvas *c2 = new TCanvas("c2", "", 1200, 800);
    c2->Divide(3, 2);
    for (int k = 0; k < nFill; k++)
    {
        c2->cd(k + 1);
        int bx = hData->GetXaxis()->FindBin(fills[k]);
        TH1D *pData = hData->ProjectionY(Form("data_%d", fills[k]), bx, bx);
        TH1D *pMC = hMC->ProjectionY(Form("mc_%d", fills[k]), bx, bx);
        pData->SetTitle(Form("fill %d;ZDC coincidence rate [Hz];fraction / 100 Hz", fills[k]));
        pData->SetMarkerStyle(20);
        pData->SetMarkerSize(0.6);
        pData->SetLineColor(kBlack);
        pMC->SetLineColor(kRed);
        int first = pData->FindFirstBinAbove(0), last = pData->FindLastBinAbove(0);
        pData->GetXaxis()->SetRange(std::max(1, first - 3), std::min(nRate, last + 3));
        pData->SetMaximum(1.3 * std::max(pData->GetMaximum(), pMC->GetMaximum()));
        pData->Draw("E");
        pMC->Draw("HIST SAME");
        TLegend *leg = new TLegend(0.15, 0.72, 0.6, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(pData, Form("data %.1f%%", 100 * pData->Integral()), "lp");
        leg->AddEntry(pMC, Form("MC %.1f%%", 100 * pMC->Integral()), "l");
        leg->Draw();
    }
    c2->Print("fill_zdc_weight_fills.pdf");
}
