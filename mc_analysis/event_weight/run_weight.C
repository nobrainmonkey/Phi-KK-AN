// Run from mc_analysis/event_weight/ after mc_skimmer.C:  root -l -b -q run_weight.C
// Run weights for the MC (coherent and incoherent samples), both normalized data / MC:
//   w_run(run)          one bin per run;
//   w_run_zdc(run, R)   one bin per run x 100 Hz in ZDC coincidence rate. Within a run
//                       the zdcmb data follow the rate, the zero-bias MC follows time.
// MC: the zero-bias run that mc_skimmer.C recovered from the ZDC scalers (`run`; for the
// UPCDst files the friend trees in ../zb_run/). Events with run = -999 are not in the
// good-run data and get w = 0.
// Data: zdcmb events per run and rate, from the zdc_rate_table of the data file.
// Use: w = w_run->GetBinContent(w_run->FindBin(run)), or
//      w = w_run_zdc->GetBinContent(w_run_zdc->FindBin(run, zdcRate)).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>
#include <map>

void run_weight(const char *mcFile = "../mc_event_tuple.root",
                const char *dataFile = "../../data/phi-kk-mudst.root")
{
    // Data events per run.
    TFile *data = TFile::Open(dataFile);
    TTree *table = (TTree *)data->Get("zdc_rate_table");
    Int_t tRun = 0, tFill = 0;
    Double_t tEast = 0, tWest = 0, tCoinc = 0;
    ULong64_t tN = 0;
    table->SetBranchAddress("run_number", &tRun);
    table->SetBranchAddress("fill_number", &tFill);
    table->SetBranchAddress("zdc_east_rate", &tEast);
    table->SetBranchAddress("zdc_west_rate", &tWest);
    table->SetBranchAddress("zdc_coincidence_rate", &tCoinc);
    table->SetBranchAddress("n_events", &tN);
    std::map<int, double> dataRun;
    std::map<int, int> fillOfRun;
    for (Long64_t i = 0; i < table->GetEntries(); i++)
    {
        table->GetEntry(i);
        dataRun[tRun] += tN;
        fillOfRun[tRun] = tFill;
    }
    int runMin = dataRun.begin()->first, runMax = dataRun.rbegin()->first;
    printf("zdc_rate_table: %lld rows, %zu runs (%d - %d)\n", table->GetEntries(), dataRun.size(), runMin, runMax);

    // 2-D in (run, ZDC coincidence rate): one bin per run number, 100 Hz in rate.
    int nRunBins = runMax - runMin + 1;
    int nRate = 54;
    double rateMin = 1300, rateMax = 6700; // Hz
    gROOT->cd();
    TH2D *hData2 = new TH2D("run_zdc_data", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5, nRate, rateMin, rateMax);
    TH2D *hMC2 = new TH2D("run_zdc_mc", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5, nRate, rateMin, rateMax);
    for (Long64_t i = 0; i < table->GetEntries(); i++)
    {
        table->GetEntry(i);
        int b = hData2->FindBin(tRun, tCoinc);
        hData2->SetBinContent(b, hData2->GetBinContent(b) + tN);
    }
    for (int b = 0; b < hData2->GetNcells(); b++) hData2->SetBinError(b, std::sqrt(hData2->GetBinContent(b)));

    // MC: events per zero-bias run.
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    Int_t mcRunNumber = 0;
    Float_t coinc = 0;
    eventTree->SetBranchStatus("*", 0);
    for (const char *b : {"run", "zdcRate"})
        eventTree->SetBranchStatus(b, 1);
    eventTree->SetBranchAddress("run", &mcRunNumber);
    eventTree->SetBranchAddress("zdcRate", &coinc);
    std::map<int, double> mcRun;
    Long64_t nMC = eventTree->GetEntries(), noRun = 0;
    for (Long64_t i = 0; i < nMC; i++)
    {
        eventTree->GetEntry(i);
        if (mcRunNumber == -999)
        {
            noRun++;
            continue;
        }
        mcRun[mcRunNumber]++;
        hMC2->Fill(mcRunNumber, coinc);
    }
    printf("MC events %lld, reading not in the table (w = 0): %lld (%.2f%%)\n", nMC, noRun, 100. * noRun / nMC);

    // One bin per run number, for the lookup.
    gROOT->cd();
    TH1D *hData = new TH1D("run_data", ";Run;Normalized", nRunBins, runMin - 0.5, runMax + 0.5);
    TH1D *hMC = new TH1D("run_mc", ";Run;Normalized", nRunBins, runMin - 0.5, runMax + 0.5);
    for (auto &r : dataRun)
    {
        int b = hData->FindBin(r.first);
        hData->SetBinContent(b, r.second);
        hData->SetBinError(b, std::sqrt(r.second));
        double m = mcRun.count(r.first) ? mcRun[r.first] : 0;
        hMC->SetBinContent(b, m);
        hMC->SetBinError(b, std::sqrt(m));
    }
    hData->Scale(1. / hData->Integral());
    hMC->Scale(1. / hMC->Integral());
    TH1D *hWeight = (TH1D *)hData->Clone("w_run");
    hWeight->Divide(hMC);
    hWeight->GetYaxis()->SetTitle("w_{run} = data / MC");

    // Per-run table and n_eff / N = (sum w)^2 / (N sum w^2) over the matched MC.
    printf("run        fill   data %%   MC %%    w\n");
    double sumW = 0, sumW2 = 0;
    for (auto &r : dataRun)
    {
        int b = hData->FindBin(r.first);
        double d = hData->GetBinContent(b), m = hMC->GetBinContent(b), w = hWeight->GetBinContent(b);
        printf("%d  %d  %6.2f  %6.2f  %.3f +- %.3f%s\n", r.first, fillOfRun[r.first], 100 * d, 100 * m, w,
               hWeight->GetBinError(b), m == 0 ? "   <- no MC" : "");
        sumW += m * w;
        sumW2 += m * w * w;
    }
    printf("w(run): n_eff / N = %.3f\n", sumW * sumW / sumW2);

    // 2-D weight w(run, R) and its diagnostics.
    hData2->Scale(1. / hData2->Integral());
    hMC2->Scale(1. / hMC2->Integral());
    TH2D *hWeight2 = (TH2D *)hData2->Clone("w_run_zdc");
    hWeight2->Divide(hMC2);
    double dataNoMC = 0, mcNoData = 0, sumW2d = 0, sumW2d2 = 0;
    for (int b = 0; b < hData2->GetNcells(); b++)
    {
        double d = hData2->GetBinContent(b), m = hMC2->GetBinContent(b), w = hWeight2->GetBinContent(b);
        if (d > 0 && m == 0) dataNoMC += d;
        if (m > 0 && d == 0) mcNoData += m;
        sumW2d += m * w;
        sumW2d2 += m * w * w;
    }
    printf("w(run, R): data in cells without MC %.3f%%, MC in cells without data %.3f%%, n_eff / N = %.3f\n",
           100 * dataNoMC, 100 * mcNoData, sumW2d * sumW2d / sumW2d2);

    TFile *out = new TFile("run_weight.root", "RECREATE");
    hData->Write();
    hMC->Write();
    hWeight->Write();
    hData2->Write();
    hMC2->Write();
    hWeight2->Write();
    out->Close();

    // Plot with one bin per run, labelled by run number.
    int nRuns = dataRun.size();
    TH1D *pData = new TH1D("run_data_plot", ";;fraction of events", nRuns, 0, nRuns);
    TH1D *pMC = new TH1D("run_mc_plot", ";;fraction of events", nRuns, 0, nRuns);
    TH1D *pW = new TH1D("run_w_plot", ";;w_{run} = data / MC", nRuns, 0, nRuns);
    int i = 0;
    for (auto &r : dataRun)
    {
        i++;
        int b = hData->FindBin(r.first);
        pData->SetBinContent(i, hData->GetBinContent(b));
        pData->SetBinError(i, hData->GetBinError(b));
        pMC->SetBinContent(i, hMC->GetBinContent(b));
        pW->SetBinContent(i, hWeight->GetBinContent(b));
        pW->SetBinError(i, hWeight->GetBinError(b));
        pW->GetXaxis()->SetBinLabel(i, Form("%d (%d)", r.first, fillOfRun[r.first]));
    }
    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("c", "", 1000, 800);
    TPad *top = new TPad("top", "", 0, 0.45, 1, 1);
    TPad *bottom = new TPad("bottom", "", 0, 0, 1, 0.45);
    top->SetBottomMargin(0.02);
    bottom->SetTopMargin(0.02);
    bottom->SetBottomMargin(0.35);
    top->Draw();
    bottom->Draw();
    top->cd();
    pData->SetMarkerStyle(20);
    pData->SetLineColor(kBlack);
    pMC->SetLineColor(kRed);
    pData->GetXaxis()->SetLabelSize(0);
    pData->SetMaximum(1.3 * std::max(pData->GetMaximum(), pMC->GetMaximum()));
    pData->SetMinimum(0);
    pData->Draw("E");
    pMC->Draw("HIST SAME");
    TLegend *leg = new TLegend(0.6, 0.75, 0.88, 0.9);
    leg->SetBorderSize(0);
    leg->AddEntry(pData, "Data, all zdcmb events", "lp");
    leg->AddEntry(pMC, "MC, all events", "l");
    leg->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.045);
    text.DrawLatex(0.12, 0.92, "MC run from the ZDC scalers (fill, East, West, coincidence)");
    bottom->cd();
    pW->SetMarkerStyle(20);
    pW->SetLineColor(kBlack);
    pW->GetXaxis()->LabelsOption("v");
    pW->GetXaxis()->SetLabelSize(0.045);
    pW->GetYaxis()->SetTitleSize(0.06);
    pW->GetYaxis()->SetTitleOffset(0.6);
    pW->GetYaxis()->SetLabelSize(0.05);
    pW->SetMinimum(0);
    pW->Draw("E");
    c->Print("run_weight.pdf");

    // 2-D weight map, one column per run; only cells that hold data.
    TH2D *pW2 = new TH2D("run_zdc_w_plot", ";;ZDC coincidence rate [Hz]", nRuns, 0, nRuns, nRate, rateMin, rateMax);
    i = 0;
    for (auto &r : dataRun)
    {
        i++;
        int bx = hData2->GetXaxis()->FindBin(r.first);
        for (int by = 1; by <= nRate; by++)
            if (hData2->GetBinContent(bx, by) > 0) pW2->SetBinContent(i, by, hWeight2->GetBinContent(bx, by));
        pW2->GetXaxis()->SetBinLabel(i, Form("%d (%d)", r.first, fillOfRun[r.first]));
    }
    gStyle->SetPalette(kBird);
    TCanvas *c2 = new TCanvas("c2", "", 1000, 750);
    c2->SetBottomMargin(0.24);
    c2->SetRightMargin(0.14);
    pW2->GetXaxis()->LabelsOption("v");
    pW2->GetXaxis()->SetLabelSize(0.028);
    pW2->GetZaxis()->SetTitle("w(run, R) = data / MC");
    pW2->SetMinimum(0);
    pW2->SetMaximum(3.2);
    pW2->Draw("COLZ");
    TLatex text2;
    text2.SetNDC();
    text2.SetTextSize(0.032);
    text2.DrawLatex(0.10, 0.93, "both normalized; one bin per run (fill) #times 100 Hz; all good-run zdcmb events");
    c2->Print("run_zdc_weight.pdf");
}
