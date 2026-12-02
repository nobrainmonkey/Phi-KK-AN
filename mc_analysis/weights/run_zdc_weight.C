// Run from mc_analysis/weights/ after ../mc_skimmer.C:   root -l -b -q run_zdc_weight.C
//
// Event weight of the MC in (zero-bias run, ZDC coincidence rate R):
//
//     w_run_zdc(run, R) = [ N_data(run, R) / N_data ] / [ N_MC(run, R) / N_MC ]
//
// Data: all good-run zdcmb events, from zdc_rate_table in the data file. Each row is a
//       group of events with the same run and ZDC scaler reading; n_events is its size.
// MC:   every generated event of all samples (coherent and incoherent), from the tuple
//       ../mc_event_tuple.root. `run` is the zero-bias run found by mc_skimmer.C,
//       -999 if the event is not in the good-run data (such events get w = 0).
// Bins: one bin per run number, times 100 Hz bins in R over 1300-6700 Hz.
//
// Output:
//   run_zdc_weight.root   w_run_zdc, plus the normalized data and MC (run, R) histograms
//   run_zdc_weight.pdf    the weight map, one column per run
//   run_zdc_closure.pdf   weighted MC / data versus R, fill and run,
//                         for the coherent and the incoherent samples separately
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>
#include <map>

void run_zdc_weight(const char *mcFile = "../mc_event_tuple.root", const char *dataFile = "../../data/phi-kk-mudst.root")
{
    // ---------------------------------------------------------------------------------
    // Binning
    // ---------------------------------------------------------------------------------
    const int nRateBins = 54;
    const double rateMin = 1300, rateMax = 6700; // Hz, 100 Hz bins

    // ---------------------------------------------------------------------------------
    // Data table: read it once to find the runs, their fills, and the run range
    // ---------------------------------------------------------------------------------
    TFile *data = TFile::Open(dataFile);
    TTree *table = (TTree *)data->Get("zdc_rate_table");
    Int_t tableRun = 0, tableFill = 0;
    Double_t tableRate = 0;
    ULong64_t tableEvents = 0;
    table->SetBranchAddress("run_number", &tableRun);
    table->SetBranchAddress("fill_number", &tableFill);
    table->SetBranchAddress("zdc_coincidence_rate", &tableRate);
    table->SetBranchAddress("n_events", &tableEvents);

    std::map<int, int> fillOfRun; // run -> fill
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        fillOfRun[tableRun] = tableFill;
    }
    int runMin = fillOfRun.begin()->first;
    int runMax = fillOfRun.rbegin()->first;
    int nRunBins = runMax - runMin + 1; // one bin per run number

    // Index of each run and each fill, for the closure plots (runs and fills in order).
    std::map<int, int> runIndex, fillIndex;
    for (auto &entry : fillOfRun)
    {
        int run = entry.first;
        int fill = entry.second;
        int nextRunIndex = runIndex.size();
        runIndex[run] = nextRunIndex;
        if (fillIndex.count(fill) == 0)
        {
            int nextFillIndex = fillIndex.size();
            fillIndex[fill] = nextFillIndex;
        }
    }
    int nRuns = runIndex.size();
    int nFills = fillIndex.size();
    printf("data: %lld table rows, %d runs (%d - %d) in %d fills\n", table->GetEntries(), nRuns, runMin, runMax, nFills);

    // ---------------------------------------------------------------------------------
    // Histograms
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH2D *dataRunRate = new TH2D("data_run_rate", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5,
                                 nRateBins, rateMin, rateMax);
    TH2D *mcRunRate = new TH2D("mc_run_rate", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5,
                               nRateBins, rateMin, rateMax);
    TH2D *weight = new TH2D("w_run_zdc", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5, nRateBins,
                            rateMin, rateMax);

    // Closure histograms: data, and MC per sample (0 coherent, 1 incoherent), unweighted and weighted.
    TH1D *dataRate = new TH1D("data_rate", "", nRateBins, rateMin, rateMax);
    TH1D *dataFill = new TH1D("data_fill", "", nFills, 0, nFills);
    TH1D *dataRun = new TH1D("data_run", "", nRuns, 0, nRuns);
    TH1D *mcRate[2][2], *mcFill[2][2], *mcRun[2][2]; // [sample][0 unweighted, 1 weighted]
    for (int sample = 0; sample < 2; sample++)
    {
        for (int weighted = 0; weighted < 2; weighted++)
        {
            mcRate[sample][weighted] = new TH1D(Form("mc_rate_%d_%d", sample, weighted), "", nRateBins, rateMin, rateMax);
            mcFill[sample][weighted] = new TH1D(Form("mc_fill_%d_%d", sample, weighted), "", nFills, 0, nFills);
            mcRun[sample][weighted] = new TH1D(Form("mc_run_%d_%d", sample, weighted), "", nRuns, 0, nRuns);
        }
    }

    // ---------------------------------------------------------------------------------
    // Data: loop over the table rows, each row counts n_events events
    // ---------------------------------------------------------------------------------
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        dataRunRate->Fill(tableRun, tableRate, tableEvents);
        dataRate->Fill(tableRate, tableEvents);
        dataFill->Fill(fillIndex[tableFill], tableEvents);
        dataRun->Fill(runIndex[tableRun], tableEvents);
    }

    // ---------------------------------------------------------------------------------
    // MC: loop over all generated events
    // ---------------------------------------------------------------------------------
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    Int_t eventRun = 0, eventFill = 0, eventSample = 0;
    Float_t eventRate = 0;
    eventTree->SetBranchStatus("*", 0); // read only the branches used below
    eventTree->SetBranchStatus("run", 1);
    eventTree->SetBranchStatus("fill", 1);
    eventTree->SetBranchStatus("zdcRate", 1);
    eventTree->SetBranchStatus("sample", 1);
    eventTree->SetBranchAddress("run", &eventRun);
    eventTree->SetBranchAddress("fill", &eventFill);
    eventTree->SetBranchAddress("zdcRate", &eventRate);
    eventTree->SetBranchAddress("sample", &eventSample);

    Long64_t nMC = eventTree->GetEntries();
    Long64_t nMCWithoutRun = 0;
    for (Long64_t i = 0; i < nMC; i++)
    {
        eventTree->GetEntry(i);
        if (eventRun == -999)
        {
            nMCWithoutRun++;
            continue;
        }
        mcRunRate->Fill(eventRun, eventRate);
    }
    printf("MC: %lld events, %lld (%.2f%%) not in the good-run data (w = 0)\n", nMC, nMCWithoutRun, 100. * nMCWithoutRun / nMC);

    // ---------------------------------------------------------------------------------
    // Weight in every (run, R) bin
    // ---------------------------------------------------------------------------------
    double dataTotal = dataRunRate->Integral();
    double mcTotal = mcRunRate->Integral();
    double dataWithoutMC = 0; // data fraction in bins without MC (not represented by the MC)
    for (int ix = 1; ix <= nRunBins; ix++)
    {
        for (int iy = 1; iy <= nRateBins; iy++)
        {
            double nData = dataRunRate->GetBinContent(ix, iy);
            double nMCBin = mcRunRate->GetBinContent(ix, iy);
            if (nMCBin == 0)
            {
                dataWithoutMC += nData / dataTotal;
                continue; // weight stays 0
            }
            double w = (nData / dataTotal) / (nMCBin / mcTotal);
            weight->SetBinContent(ix, iy, w);
            if (nData > 0) weight->SetBinError(ix, iy, w * std::sqrt(1 / nData + 1 / nMCBin));
        }
    }
    printf("data in (run, R) bins without MC: %.3f%%\n", 100 * dataWithoutMC);

    // ---------------------------------------------------------------------------------
    // Closure: loop over the MC again and fill weighted and unweighted histograms
    // ---------------------------------------------------------------------------------
    double sumW = 0, sumW2 = 0;
    for (Long64_t i = 0; i < nMC; i++)
    {
        eventTree->GetEntry(i);
        if (eventRun == -999) continue;
        double w = weight->GetBinContent(weight->FindBin(eventRun, eventRate));
        sumW += w;
        sumW2 += w * w;

        int iFill = fillIndex[eventFill];
        int iRun = runIndex[eventRun];
        mcRate[eventSample][0]->Fill(eventRate);
        mcFill[eventSample][0]->Fill(iFill);
        mcRun[eventSample][0]->Fill(iRun);
        mcRate[eventSample][1]->Fill(eventRate, w);
        mcFill[eventSample][1]->Fill(iFill, w);
        mcRun[eventSample][1]->Fill(iRun, w);
    }
    printf("effective sample size n_eff / N = (sum w)^2 / (N sum w^2) = %.3f\n", sumW * sumW / (nMC * sumW2));

    // Normalize everything to unit area; the misplaced fraction is (1/2) sum |MC - data|.
    dataRate->Scale(1. / dataRate->Integral());
    dataFill->Scale(1. / dataFill->Integral());
    dataRun->Scale(1. / dataRun->Integral());
    const char *sampleName[2] = {"coherent", "incoherent"};
    TH1D *dataHist[3] = {dataRate, dataFill, dataRun};
    TH1D *ratio[3][2][2]; // [variable][sample][weighted]
    double misplaced[3][2][2];
    for (int sample = 0; sample < 2; sample++)
    {
        for (int weighted = 0; weighted < 2; weighted++)
        {
            TH1D *mcHist[3] = {mcRate[sample][weighted], mcFill[sample][weighted], mcRun[sample][weighted]};
            for (int v = 0; v < 3; v++)
            {
                mcHist[v]->Scale(1. / mcHist[v]->Integral());
                misplaced[v][sample][weighted] = 0;
                ratio[v][sample][weighted] = (TH1D *)mcHist[v]->Clone(Form("ratio_%d_%d_%d", v, sample, weighted));
                for (int b = 1; b <= mcHist[v]->GetNbinsX(); b++)
                {
                    double m = mcHist[v]->GetBinContent(b);
                    double d = dataHist[v]->GetBinContent(b);
                    misplaced[v][sample][weighted] += 0.5 * std::abs(m - d);
                    ratio[v][sample][weighted]->SetBinContent(b, d > 0 ? m / d : 0);
                    ratio[v][sample][weighted]->SetBinError(b, 0);
                }
            }
            printf("%-10s %-10s misplaced vs data: rate %.2f%%, fill %.2f%%, run %.2f%%\n", sampleName[sample],
                   weighted ? "weighted" : "unweighted", 100 * misplaced[0][sample][weighted],
                   100 * misplaced[1][sample][weighted], 100 * misplaced[2][sample][weighted]);
        }
    }

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    dataRunRate->Scale(1. / dataTotal);
    mcRunRate->Scale(1. / mcTotal);
    TFile *out = new TFile("run_zdc_weight.root", "RECREATE");
    weight->Write();
    dataRunRate->Write();
    mcRunRate->Write();
    out->Close();

    // ---------------------------------------------------------------------------------
    // Plot 1: the weight map, one column per run, only bins that hold data
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    TH2D *map = new TH2D("map", ";;ZDC coincidence rate [Hz]", nRuns, 0, nRuns, nRateBins, rateMin, rateMax);
    for (auto &entry : runIndex)
    {
        int run = entry.first;
        int column = entry.second + 1;
        int ix = weight->GetXaxis()->FindBin(run);
        for (int iy = 1; iy <= nRateBins; iy++)
        {
            if (dataRunRate->GetBinContent(ix, iy) > 0) map->SetBinContent(column, iy, weight->GetBinContent(ix, iy));
        }
        map->GetXaxis()->SetBinLabel(column, Form("%d (%d)", run, fillOfRun[run]));
    }
    TCanvas *cMap = new TCanvas("c_map", "", 1000, 750);
    cMap->SetBottomMargin(0.24);
    cMap->SetRightMargin(0.14);
    map->GetXaxis()->LabelsOption("v");
    map->GetXaxis()->SetLabelSize(0.028);
    map->GetZaxis()->SetTitle("w_{run,zdc} = data / MC");
    map->SetMinimum(0);
    map->SetMaximum(3.2);
    map->Draw("COLZ");
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.032);
    text.DrawLatex(0.10, 0.93, "both normalized; one bin per run (fill) #times 100 Hz; all good-run zdcmb events");
    cMap->Print("run_zdc_weight.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 2: closure, MC / data versus R, fill and run
    // ---------------------------------------------------------------------------------
    TCanvas *cClosure = new TCanvas("c_closure", "", 900, 1100);
    cClosure->Divide(1, 3);
    const char *varName[3] = {"ZDC rate", "fill", "run"};
    const char *xTitle[3] = {"ZDC coincidence rate [Hz]", "", ""};
    int color[2] = {kBlue, kRed};
    for (int v = 0; v < 3; v++)
    {
        cClosure->cd(v + 1);
        gPad->SetBottomMargin(v == 0 ? 0.12 : 0.2);
        TLegend *leg = new TLegend(0.12, 0.68, 0.88, 0.89);
        leg->SetNColumns(2);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetHeader(Form("MC / data, %s; misplaced events in the legend", varName[v]));
        bool first = true;
        for (int sample = 0; sample < 2; sample++)
        {
            for (int weighted = 0; weighted < 2; weighted++)
            {
                TH1D *r = ratio[v][sample][weighted];
                r->SetTitle(Form(";%s;MC / data", xTitle[v]));
                r->SetLineColor(color[sample]);
                r->SetMarkerColor(color[sample]);
                r->SetMarkerStyle(weighted ? 20 : 24);
                r->SetMarkerSize(0.6);
                r->SetLineStyle(weighted ? 1 : 2);
                r->SetMinimum(0.4);
                r->SetMaximum(1.9);
                r->GetXaxis()->SetLabelSize(0.06);
                r->GetXaxis()->SetTitleSize(0.06);
                r->GetYaxis()->SetLabelSize(0.06);
                r->GetYaxis()->SetTitleSize(0.06);
                r->GetYaxis()->SetTitleOffset(0.6);
                if (v == 0) r->GetXaxis()->SetRangeUser(1300, 5000);
                if (v == 1)
                {
                    for (auto &entry : fillIndex) r->GetXaxis()->SetBinLabel(entry.second + 1, Form("fill %d", entry.first));
                }
                if (v == 2)
                {
                    for (auto &entry : runIndex) r->GetXaxis()->SetBinLabel(entry.second + 1, Form("%d", entry.first));
                    r->GetXaxis()->LabelsOption("v");
                    r->GetXaxis()->SetLabelSize(0.05);
                }
                r->Draw(first ? "P" : "P SAME");
                first = false;
                leg->AddEntry(r, Form("%s, %s: %.1f%%", sampleName[sample], weighted ? "w_{run,zdc}" : "no weight",
                                      100 * misplaced[v][sample][weighted]),
                              "p");
            }
        }
        TLine *one = new TLine(ratio[v][0][0]->GetXaxis()->GetBinLowEdge(ratio[v][0][0]->GetXaxis()->GetFirst()), 1,
                               ratio[v][0][0]->GetXaxis()->GetBinUpEdge(ratio[v][0][0]->GetXaxis()->GetLast()), 1);
        one->SetLineStyle(2);
        one->Draw();
        leg->Draw();
    }
    cClosure->Print("run_zdc_closure.pdf");
}
