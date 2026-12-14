// Run from results/intermediate/:   root -l -b -q 'step11_mc_event_weights.C("nominal")'
//
// STEP 11. Event weights of the MC. The embedding does not have the run mix, the ZDC rates or
// the vertex distribution of the data, so every MC event gets
//
//     w = w_run_zdc(run, R) * w_vz(true vz)
//
// 1. w_run_zdc(run, R) = [ N_data(run, R) / N_data ] / [ N_MC(run, R) / N_MC ]
//    Data: all good-run zdcmb events, from zdc_rate_table. Each row is a group of events with
//          the same run and ZDC scaler reading; n_events is its size.
//    MC:   every generated event of this sample set, from the minitree. `run` is the zero-bias
//          run of the event, -999 if it is not in the good-run data (such events get w = 0).
//    Bins: one bin per run number, times 100 Hz bins in the ZDC coincidence rate R.
//
// 2. w_vz(z) = f_lum(z) / g_MC(z), both normalized to unit area
//    f_lum: the in-time luminous region, the double Gaussian of step 7.
//    g_MC:  the generated z. Every MC file is generated with a Gaussian of mean -5.45 cm and
//           width 18.6 or 40 cm; the sample set mixes the two widths in proportion to their
//           numbers of events:
//               g_MC(z) = f_narrow G(z; -5.45, 18.6) + (1 - f_narrow) G(z; -5.45, 40)
//    Dividing by the mixture (not by each file's own Gaussian) keeps the 18.6 cm events from
//    getting large weights in the tails, where the 40 cm events are.
//
// Reads
//   output/<variation>/data_skim/skim.root               zdc_rate_table (step 4)
//   output/<variation>/vz_efficiency/vz_efficiency.root  lum_mu1, lum_sigma1, lum_mu2, lum_sigma2, lum_w2 (step 7)
//   minitreeFile                                         tree mc: run, zdc_rate, mc_vz, sigma_vz (step 1)
// Writes, in output/<variation>/mc_event_weights/
//   mc_event_weights.root   TH2D w_run_zdc (x = run, y = R), data_run_rate, mc_run_rate (normalized);
//                           TH1D w_vz in 0.1 cm bins (for lookup); TParameter f_narrow
//   run_zdc_weight.pdf      the weight map, one column per run
//   run_zdc_closure.pdf     weighted MC / data versus R, fill and run
//   vz_weight.pdf           generated z, the luminous region, and the weight
//   vz_closure.pdf          weighted MC / luminous region versus z
//   mc_event_weights.txt    the numbers
//
// How the weights are looked up for an event (the MC efficiency step does exactly this):
//     wRunZdc = run == -999 ? 0 : w_run_zdc->GetBinContent(w_run_zdc->FindBin(run, zdcRate));
//     wVz     = w_vz->Interpolate(mcVz);
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TMath.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>
#include "cuts.h"
#include "inputs.h"

// In-time luminous region: double Gaussian, area fraction lumW2 in the wide one. Set from step 7.
double lumMu1 = 0, lumSigma1 = 0; // cm
double lumMu2 = 0, lumSigma2 = 0; // cm
double lumW2 = 0;

// Generator: Gaussian vertex around -5.45 cm, width 18.6 or 40 cm.
const double genMean = -5.45;                          // cm
const double genSigmaNarrow = 18.6, genSigmaWide = 40; // cm

// Gaussian normalized to unit area.
double Gaussian(double z, double mean, double sigma)
{
    double u = (z - mean) / sigma;
    return std::exp(-0.5 * u * u) / (sigma * std::sqrt(2 * TMath::Pi()));
}

// f_lum(z): in-time luminous region, unit area.
double LuminousRegion(double z)
{
    return (1 - lumW2) * Gaussian(z, lumMu1, lumSigma1) + lumW2 * Gaussian(z, lumMu2, lumSigma2);
}

// g_MC(z): generated z of the sample set, with a fraction fNarrow of its events at 18.6 cm.
double GeneratedVz(double z, double fNarrow)
{
    return fNarrow * Gaussian(z, genMean, genSigmaNarrow) + (1 - fNarrow) * Gaussian(z, genMean, genSigmaWide);
}

// w_vz(z)
double VzWeight(double z, double fNarrow)
{
    return LuminousRegion(z) / GeneratedVz(z, fNarrow);
}

void step11_mc_event_weights(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "mc_event_weights");
    FILE *summary = fopen(outDir + "mc_event_weights.txt", "w");
    fprintf(summary, "# MC event weights, %s, variation %s\n", sampleName, variation.Data());

    // Vertex window of the analysis, for the closure numbers and the lines on the plots.
    const double windowLow = cutVzCentre - cutVzHalfWidth, windowHigh = cutVzCentre + cutVzHalfWidth; // cm

    // ---------------------------------------------------------------------------------
    // Luminous region from step 7
    // ---------------------------------------------------------------------------------
    TFile *vzFile = TFile::Open("output/" + variation + "/vz_efficiency/vz_efficiency.root");
    lumMu1 = ((TParameter<double> *)vzFile->Get("lum_mu1"))->GetVal();
    lumSigma1 = ((TParameter<double> *)vzFile->Get("lum_sigma1"))->GetVal();
    lumMu2 = ((TParameter<double> *)vzFile->Get("lum_mu2"))->GetVal();
    lumSigma2 = ((TParameter<double> *)vzFile->Get("lum_sigma2"))->GetVal();
    lumW2 = ((TParameter<double> *)vzFile->Get("lum_w2"))->GetVal();
    printf("luminous region: mu1 = %.3f, sigma1 = %.3f, mu2 = %.3f, sigma2 = %.3f cm, w2 = %.4f\n", lumMu1, lumSigma1, lumMu2, lumSigma2, lumW2);
    fprintf(summary, "luminous region: mu1 = %.3f, sigma1 = %.3f, mu2 = %.3f, sigma2 = %.3f cm, w2 = %.4f\n", lumMu1, lumSigma1, lumMu2, lumSigma2, lumW2);

    // =====================================================================================
    // PART 1: w_run_zdc
    // =====================================================================================
    const int nRateBins = 54;
    const double rateMin = 1300, rateMax = 6700; // Hz, 100 Hz bins

    // ---------------------------------------------------------------------------------
    // Data table: read it once to find the runs, their fills, and the run range
    // ---------------------------------------------------------------------------------
    TFile *data = TFile::Open("output/" + variation + "/data_skim/skim.root");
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
    TH2D *dataRunRate = new TH2D("data_run_rate", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5, nRateBins, rateMin, rateMax);
    TH2D *mcRunRate = new TH2D("mc_run_rate", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5, nRateBins, rateMin, rateMax);
    TH2D *weight = new TH2D("w_run_zdc", ";Run;ZDC coincidence rate [Hz]", nRunBins, runMin - 0.5, runMax + 0.5, nRateBins, rateMin, rateMax);

    // Closure histograms: data, and MC unweighted [0] and weighted [1].
    TH1D *dataRate = new TH1D("data_rate", "", nRateBins, rateMin, rateMax);
    TH1D *dataFill = new TH1D("data_fill", "", nFills, 0, nFills);
    TH1D *dataRun = new TH1D("data_run", "", nRuns, 0, nRuns);
    TH1D *mcRate[2], *mcFill[2], *mcRun[2];
    for (int weighted = 0; weighted < 2; weighted++)
    {
        mcRate[weighted] = new TH1D(Form("mc_rate_%d", weighted), "", nRateBins, rateMin, rateMax);
        mcFill[weighted] = new TH1D(Form("mc_fill_%d", weighted), "", nFills, 0, nFills);
        mcRun[weighted] = new TH1D(Form("mc_run_%d", weighted), "", nRuns, 0, nRuns);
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
    // MC: loop over all generated events of the minitree
    // ---------------------------------------------------------------------------------
    TFile *mc = TFile::Open(minitreeFile);
    TTree *mcTree = (TTree *)mc->Get("mc");
    Int_t mcRunNumber = 0;
    Float_t mcZdcRate = 0, mcTrueVz = 0, mcSigmaVz = 0;
    mcTree->SetBranchStatus("*", 0); // read only the branches used below
    mcTree->SetBranchStatus("run", 1);
    mcTree->SetBranchStatus("zdc_rate", 1);
    mcTree->SetBranchStatus("mc_vz", 1);
    mcTree->SetBranchStatus("sigma_vz", 1);
    mcTree->SetBranchAddress("run", &mcRunNumber);
    mcTree->SetBranchAddress("zdc_rate", &mcZdcRate);
    mcTree->SetBranchAddress("mc_vz", &mcTrueVz);
    mcTree->SetBranchAddress("sigma_vz", &mcSigmaVz);

    Long64_t nMC = mcTree->GetEntries();
    Long64_t nMCWithoutRun = 0;
    double nNarrow = 0; // events generated with the 18.6 cm vertex width (for part 2)
    for (Long64_t i = 0; i < nMC; i++)
    {
        mcTree->GetEntry(i);
        if (std::abs(mcSigmaVz - genSigmaNarrow) < 0.1) nNarrow++;
        if (mcRunNumber == -999)
        {
            nMCWithoutRun++;
            continue;
        }
        mcRunRate->Fill(mcRunNumber, mcZdcRate);
    }
    printf("MC: %lld events, %lld (%.2f%%) not in the good-run data (w = 0)\n", nMC, nMCWithoutRun, 100. * nMCWithoutRun / nMC);
    fprintf(summary, "MC: %lld events, %lld (%.2f%%) not in the good-run data (w = 0)\n", nMC, nMCWithoutRun, 100. * nMCWithoutRun / nMC);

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
    fprintf(summary, "data in (run, R) bins without MC: %.3f%%\n", 100 * dataWithoutMC);

    // =====================================================================================
    // PART 2: w_vz
    // =====================================================================================
    double fNarrow = nNarrow / nMC;
    printf("%.0f of %lld events at 18.6 cm: f_narrow = %.4f\n", nNarrow, nMC, fNarrow);
    fprintf(summary, "%.0f of %lld events at 18.6 cm: f_narrow = %.4f\n", nNarrow, nMC, fNarrow);

    const int nZBins = 200;
    const double zMin = -100, zMax = 100; // cm, 1 cm bins
    TH1D *generated = new TH1D("generated", ";generated V_{z} [cm];normalized / cm", nZBins, zMin, zMax);
    TH1D *weighted = new TH1D("weighted", ";generated V_{z} [cm];normalized / cm", nZBins, zMin, zMax);
    weighted->Sumw2();

    // ---------------------------------------------------------------------------------
    // Second loop over the MC: closure histograms of both weights
    // ---------------------------------------------------------------------------------
    double sumW = 0, sumW2 = 0;                          // run-zdc weight, all events
    double sumWWindow = 0, sumW2Window = 0, nWindow = 0; // vz weight, inside the vertex window
    for (Long64_t i = 0; i < nMC; i++)
    {
        mcTree->GetEntry(i);

        // vz weight
        double wVz = VzWeight(mcTrueVz, fNarrow);
        generated->Fill(mcTrueVz);
        weighted->Fill(mcTrueVz, wVz);
        if (mcTrueVz >= windowLow && mcTrueVz <= windowHigh)
        {
            nWindow++;
            sumWWindow += wVz;
            sumW2Window += wVz * wVz;
        }

        // run-zdc weight
        if (mcRunNumber == -999) continue;
        double w = weight->GetBinContent(weight->FindBin(mcRunNumber, mcZdcRate));
        sumW += w;
        sumW2 += w * w;
        int iFill = fillIndex[fillOfRun[mcRunNumber]];
        int iRun = runIndex[mcRunNumber];
        mcRate[0]->Fill(mcZdcRate);
        mcFill[0]->Fill(iFill);
        mcRun[0]->Fill(iRun);
        mcRate[1]->Fill(mcZdcRate, w);
        mcFill[1]->Fill(iFill, w);
        mcRun[1]->Fill(iRun, w);
    }
    printf("w_run_zdc: effective sample size n_eff / N = (sum w)^2 / (N sum w^2) = %.3f\n", sumW * sumW / (nMC * sumW2));
    fprintf(summary, "w_run_zdc: effective sample size n_eff / N = %.3f\n", sumW * sumW / (nMC * sumW2));

    // ---------------------------------------------------------------------------------
    // Closure of w_run_zdc: normalize to unit area; the misplaced fraction is (1/2) sum |MC - data|
    // ---------------------------------------------------------------------------------
    dataRate->Scale(1. / dataRate->Integral());
    dataFill->Scale(1. / dataFill->Integral());
    dataRun->Scale(1. / dataRun->Integral());
    TH1D *dataHist[3] = {dataRate, dataFill, dataRun};
    TH1D *ratio[3][2]; // [variable][weighted]
    double misplaced[3][2];
    for (int isWeighted = 0; isWeighted < 2; isWeighted++)
    {
        TH1D *mcHist[3] = {mcRate[isWeighted], mcFill[isWeighted], mcRun[isWeighted]};
        for (int v = 0; v < 3; v++)
        {
            mcHist[v]->Scale(1. / mcHist[v]->Integral());
            misplaced[v][isWeighted] = 0;
            ratio[v][isWeighted] = (TH1D *)mcHist[v]->Clone(Form("ratio_%d_%d", v, isWeighted));
            for (int b = 1; b <= mcHist[v]->GetNbinsX(); b++)
            {
                double m = mcHist[v]->GetBinContent(b);
                double d = dataHist[v]->GetBinContent(b);
                misplaced[v][isWeighted] += 0.5 * std::abs(m - d);
                ratio[v][isWeighted]->SetBinContent(b, d > 0 ? m / d : 0);
                ratio[v][isWeighted]->SetBinError(b, 0);
            }
        }
        printf("%-10s misplaced vs data: rate %.2f%%, fill %.2f%%, run %.2f%%\n", isWeighted ? "weighted" : "unweighted",
               100 * misplaced[0][isWeighted], 100 * misplaced[1][isWeighted], 100 * misplaced[2][isWeighted]);
        fprintf(summary, "%-10s misplaced vs data: rate %.2f%%, fill %.2f%%, run %.2f%%\n", isWeighted ? "weighted" : "unweighted",
                100 * misplaced[0][isWeighted], 100 * misplaced[1][isWeighted], 100 * misplaced[2][isWeighted]);
    }

    // ---------------------------------------------------------------------------------
    // Closure of w_vz: weighted MC / luminous region, both normalized over the plotted range
    // ---------------------------------------------------------------------------------
    double lumInRange = 0; // luminous region integrated over the plotted range, bin by bin
    for (int b = 1; b <= nZBins; b++) lumInRange += LuminousRegion(generated->GetBinCenter(b)) * generated->GetBinWidth(b);

    generated->Scale(1. / generated->Integral(), "width");
    weighted->Scale(1. / weighted->Integral(), "width");
    TH1D *closure = (TH1D *)weighted->Clone("closure");
    double maxDeviation = 0;
    for (int b = 1; b <= nZBins; b++)
    {
        double expected = LuminousRegion(weighted->GetBinCenter(b)) / lumInRange;
        double r = weighted->GetBinContent(b) / expected;
        closure->SetBinContent(b, r);
        closure->SetBinError(b, weighted->GetBinError(b) / expected);
        double z = weighted->GetBinCenter(b);
        if (z > windowLow && z < windowHigh && std::abs(r - 1) > maxDeviation) maxDeviation = std::abs(r - 1);
    }
    printf("w_vz inside the window: n_eff / N = %.3f, closure max |weighted MC / f_lum - 1| = %.4f\n",
           sumWWindow * sumWWindow / (nWindow * sumW2Window), maxDeviation);
    printf("w_vz: %.3f at -5 cm, %.3f / %.3f at the window edges %.0f / %.0f cm\n", VzWeight(-5, fNarrow), VzWeight(windowLow, fNarrow),
           VzWeight(windowHigh, fNarrow), windowLow, windowHigh);
    fprintf(summary, "w_vz inside the window: n_eff / N = %.3f, closure max |weighted MC / f_lum - 1| = %.4f\n",
            sumWWindow * sumWWindow / (nWindow * sumW2Window), maxDeviation);
    fprintf(summary, "w_vz: %.3f at -5 cm, %.3f / %.3f at the window edges %.0f / %.0f cm\n", VzWeight(-5, fNarrow), VzWeight(windowLow, fNarrow),
            VzWeight(windowHigh, fNarrow), windowLow, windowHigh);
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Save: both weights. w_vz in 0.1 cm bins over +-200 cm, for lookup.
    // ---------------------------------------------------------------------------------
    dataRunRate->Scale(1. / dataTotal);
    mcRunRate->Scale(1. / mcTotal);
    TFile *out = new TFile(outDir + "mc_event_weights.root", "RECREATE");
    weight->Write();
    dataRunRate->Write();
    mcRunRate->Write();
    TH1D *wVzHist = new TH1D("w_vz", ";generated V_{z} [cm];w_{vz}", 4000, -200, 200);
    for (int b = 1; b <= wVzHist->GetNbinsX(); b++) wVzHist->SetBinContent(b, VzWeight(wVzHist->GetBinCenter(b), fNarrow));
    wVzHist->Write();
    TParameter<double>("f_narrow", fNarrow).Write();
    out->Close();
    gROOT->cd();

    // ---------------------------------------------------------------------------------
    // Plot 1: the run-zdc weight map, one column per run, only bins that hold data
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
    text.DrawLatex(0.10, 0.93, Form("%s MC; both normalized; one bin per run (fill) #times 100 Hz; all good-run zdcmb events", sampleName));
    cMap->Print(outDir + "run_zdc_weight.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 2: closure of w_run_zdc, MC / data versus R, fill and run
    // ---------------------------------------------------------------------------------
    TCanvas *cClosure = new TCanvas("c_closure", "", 900, 1100);
    cClosure->Divide(1, 3);
    const char *varName[3] = {"ZDC rate", "fill", "run"};
    const char *xTitle[3] = {"ZDC coincidence rate [Hz]", "", ""};
    for (int v = 0; v < 3; v++)
    {
        cClosure->cd(v + 1);
        gPad->SetBottomMargin(v == 0 ? 0.12 : 0.2);
        TLegend *leg = new TLegend(0.12, 0.74, 0.88, 0.89);
        leg->SetNColumns(2);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetHeader(Form("%s MC / data, %s; misplaced events in the legend", sampleName, varName[v]));
        for (int isWeighted = 0; isWeighted < 2; isWeighted++)
        {
            TH1D *r = ratio[v][isWeighted];
            r->SetTitle(Form(";%s;MC / data", xTitle[v]));
            r->SetLineColor(kBlue);
            r->SetMarkerColor(kBlue);
            r->SetMarkerStyle(isWeighted ? 20 : 24);
            r->SetMarkerSize(0.6);
            r->SetLineStyle(isWeighted ? 1 : 2);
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
            r->Draw(isWeighted == 0 ? "P" : "P SAME");
            leg->AddEntry(r, Form("%s: %.1f%%", isWeighted ? "w_{run,zdc}" : "no weight", 100 * misplaced[v][isWeighted]), "p");
        }
        TLine *one = new TLine(ratio[v][0]->GetXaxis()->GetBinLowEdge(ratio[v][0]->GetXaxis()->GetFirst()), 1,
                               ratio[v][0]->GetXaxis()->GetBinUpEdge(ratio[v][0]->GetXaxis()->GetLast()), 1);
        one->SetLineStyle(2);
        one->Draw();
        leg->Draw();
    }
    cClosure->Print(outDir + "run_zdc_closure.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 3: generated z, luminous region, weighted MC (top); the vz weight (bottom)
    // ---------------------------------------------------------------------------------
    TH1D *lumCurve = new TH1D("lum_curve", "", nZBins, zMin, zMax);
    for (int b = 1; b <= nZBins; b++) lumCurve->SetBinContent(b, LuminousRegion(lumCurve->GetBinCenter(b)) / lumInRange);
    TH1D *weightCurve = new TH1D("weight_curve", ";generated V_{z} [cm];w_{vz}", nZBins * 5, zMin, zMax);
    for (int b = 1; b <= weightCurve->GetNbinsX(); b++) weightCurve->SetBinContent(b, VzWeight(weightCurve->GetBinCenter(b), fNarrow));

    TCanvas *cVz = new TCanvas("c_vz", "", 800, 900);
    TPad *top = new TPad("top", "", 0, 0.38, 1, 1);
    TPad *bottom = new TPad("bottom", "", 0, 0, 1, 0.38);
    top->SetBottomMargin(0.02);
    bottom->SetTopMargin(0.02);
    bottom->SetBottomMargin(0.22);
    top->Draw();
    bottom->Draw();

    top->cd();
    top->SetLogy();
    TLegend *legVz = new TLegend(0.12, 0.68, 0.58, 0.88);
    legVz->SetBorderSize(0);
    legVz->SetFillStyle(0);
    generated->SetLineColor(kBlue);
    generated->SetMinimum(1e-5);
    generated->SetMaximum(0.1);
    generated->GetXaxis()->SetLabelSize(0);
    generated->Draw("HIST");
    legVz->AddEntry(generated, Form("MC generated, %s (f_{narrow} = %.3f)", sampleName, fNarrow), "l");
    lumCurve->SetLineColor(kRed);
    lumCurve->SetLineWidth(2);
    lumCurve->Draw("HIST L SAME");
    legVz->AddEntry(lumCurve, "f_{lum}: in-time luminous region (TOF di-pions)", "l");
    weighted->SetMarkerStyle(20);
    weighted->SetMarkerSize(0.4);
    weighted->SetMarkerColor(kBlack);
    weighted->SetLineColor(kBlack);
    weighted->Draw("E SAME");
    legVz->AddEntry(weighted, "MC weighted by w_{vz}", "lp");
    legVz->Draw();
    text.SetTextSize(0.033);
    text.SetTextColor(kRed + 1);
    text.DrawLatex(0.62, 0.84, "f_{lum} = (1-w_{2}) G(#mu_{1}, #sigma_{1}) + w_{2} G(#mu_{2}, #sigma_{2})");
    text.DrawLatex(0.62, 0.79, Form("#mu_{1} = %.2f, #sigma_{1} = %.2f cm", lumMu1, lumSigma1));
    text.DrawLatex(0.62, 0.74, Form("#mu_{2} = %.2f, #sigma_{2} = %.1f cm, w_{2} = %.3f", lumMu2, lumSigma2, lumW2));
    text.SetTextColor(kBlack);
    text.DrawLatex(0.10, 0.94, "w_{vz} = f_{lum}(z) / g_{MC}(z),  g_{MC} = f_{narrow} G(-5.45, 18.6) + (1 - f_{narrow}) G(-5.45, 40)");

    bottom->cd();
    weightCurve->SetLineColor(kBlue);
    weightCurve->SetMinimum(0);
    weightCurve->SetMaximum(2);
    weightCurve->GetXaxis()->SetTitleSize(0.08);
    weightCurve->GetXaxis()->SetLabelSize(0.07);
    weightCurve->GetYaxis()->SetTitleSize(0.08);
    weightCurve->GetYaxis()->SetTitleOffset(0.5);
    weightCurve->GetYaxis()->SetLabelSize(0.07);
    weightCurve->Draw("HIST L");
    for (double x : {windowLow, windowHigh})
    {
        TLine *line = new TLine(x, 0, x, 2);
        line->SetLineStyle(2);
        line->SetLineColor(kGray + 2);
        line->Draw();
    }
    cVz->Print(outDir + "vz_weight.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 4: closure of w_vz, weighted MC / luminous region
    // ---------------------------------------------------------------------------------
    TCanvas *cVzClosure = new TCanvas("c_vz_closure", "", 800, 500);
    cVzClosure->SetTopMargin(0.12);
    closure->SetTitle(";generated V_{z} [cm];weighted MC / f_{lum}");
    closure->SetMarkerStyle(20);
    closure->SetMarkerSize(0.5);
    closure->SetMarkerColor(kBlack);
    closure->SetLineColor(kBlack);
    closure->SetMinimum(0.9);
    closure->SetMaximum(1.1);
    closure->Draw("E");
    TLine *oneVz = new TLine(zMin, 1, zMax, 1);
    oneVz->SetLineStyle(2);
    oneVz->Draw();
    for (double x : {windowLow, windowHigh})
    {
        TLine *line = new TLine(x, 0.9, x, 1.1);
        line->SetLineStyle(2);
        line->SetLineColor(kGray + 2);
        line->Draw();
    }
    text.SetTextSize(0.04);
    text.DrawLatex(0.10, 0.92, Form("%s MC weighted / in-time luminous region; dashed: the vertex window", sampleName));
    cVzClosure->Print(outDir + "vz_closure.pdf");
}
