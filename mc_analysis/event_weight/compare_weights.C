// Run from mc_analysis/event_weight/ after zdc_weight.C, fill_zdc_weight.C, run_weight.C:
//   root -l -b -q compare_weights.C
// Closure of the event weights: weighted MC / data in ZDC rate, fill and run, for
// no weight, w(R), w(fill, R), w(run) and w(run, R). Each weight matches its own
// variables by construction; the others show what it leaves out. The mismatch is
// quoted as the fraction of misplaced events, (1/2) sum |MC - data| over normalized
// bins (chi2 is useless at 1e8 events). Last, the effect of each weight on simple
// MC efficiencies from the event tuple.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>
#include <map>


void compare_weights(const char *mcFile = "../mc_event_tuple.root",
                     const char *dataFile = "../../data/phi-kk-mudst.root")
{
    const int nScheme = 5;
    const char *schemeName[nScheme] = {"no weight", "w(R)", "w(fill, R)", "w(run)", "w(run, R)"};
    int schemeColor[nScheme] = {kGray + 1, kBlue, kRed, kGreen + 2, kMagenta + 1};
    const int nFill = 6;
    int fills[nFill] = {24423, 24430, 24438, 24440, 24442, 24443};
    int nRate = 54;
    double rateMin = 1300, rateMax = 6700; // Hz, 100 Hz bins

    TFile *fZdc = TFile::Open("zdc_weight_full.root");
    TFile *fFill = TFile::Open("fill_zdc_weight.root");
    TFile *fRun = TFile::Open("run_weight.root");
    TH1D *wZdc = (TH1D *)fZdc->Get("w_zdc");
    TH2D *wFill = (TH2D *)fFill->Get("w_fill_zdc");
    TH1D *wRun = (TH1D *)fRun->Get("w_run");
    TH2D *wRunZdc = (TH2D *)fRun->Get("w_run_zdc");

    // Data from the ZDC table: rate, fill, run.
    TFile *data = TFile::Open(dataFile);
    TTree *table = (TTree *)data->Get("zdc_rate_table");
    Int_t tRun = 0, tFill = 0;
    Double_t tCoinc = 0;
    ULong64_t tN = 0;
    table->SetBranchAddress("run_number", &tRun);
    table->SetBranchAddress("fill_number", &tFill);
    table->SetBranchAddress("zdc_coincidence_rate", &tCoinc);
    table->SetBranchAddress("n_events", &tN);
    std::map<int, int> runIndex;
    for (Long64_t i = 0; i < table->GetEntries(); i++)
    {
        table->GetEntry(i);
        runIndex[tRun] = 0;
    }
    int nRuns = 0;
    for (auto &r : runIndex) r.second = nRuns++;
    std::map<int, int> fillIndex;
    for (int k = 0; k < nFill; k++) fillIndex[fills[k]] = k;

    gROOT->cd();
    TH1D *dRate = new TH1D("d_rate", "", nRate, rateMin, rateMax);
    TH1D *dFill = new TH1D("d_fill", "", nFill, 0, nFill);
    TH1D *dRun = new TH1D("d_run", "", nRuns, 0, nRuns);
    for (Long64_t i = 0; i < table->GetEntries(); i++)
    {
        table->GetEntry(i);
        dRate->AddBinContent(dRate->FindBin(tCoinc), tN);
        dFill->AddBinContent(fillIndex[tFill] + 1, tN);
        dRun->AddBinContent(runIndex[tRun] + 1, tN);
    }
    for (TH1D *h : {dRate, dFill, dRun})
    {
        for (int b = 1; b <= h->GetNbinsX(); b++) h->SetBinError(b, std::sqrt(h->GetBinContent(b)));
        h->Scale(1. / h->Integral());
    }

    // MC, one set of histograms per weighting, and the efficiency counters:
    // a 2-primary vertex found; BBC veto passed; that vertex is the only one.
    TH1D *mRate[nScheme], *mFill[nScheme], *mRun[nScheme];
    for (int s = 0; s < nScheme; s++)
    {
        mRate[s] = new TH1D(Form("m_rate_%d", s), "", nRate, rateMin, rateMax);
        mFill[s] = new TH1D(Form("m_fill_%d", s), "", nFill, 0, nFill);
        mRun[s] = new TH1D(Form("m_run_%d", s), "", nRuns, 0, nRuns);
        mRate[s]->Sumw2();
        mFill[s]->Sumw2();
        mRun[s]->Sumw2();
    }
    // The same per sample (0 coherent, 1 incoherent), for no weight and w(run, R): the
    // combined weight must also close on each subset used for an efficiency.
    TH1D *sRate[2][2], *sFill[2][2], *sRun[2][2];
    for (int k = 0; k < 2; k++)
        for (int j = 0; j < 2; j++)
        {
            sRate[k][j] = new TH1D(Form("s_rate_%d_%d", k, j), "", nRate, rateMin, rateMax);
            sFill[k][j] = new TH1D(Form("s_fill_%d_%d", k, j), "", nFill, 0, nFill);
            sRun[k][j] = new TH1D(Form("s_run_%d_%d", k, j), "", nRuns, 0, nRuns);
        }
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    Int_t fill = 0, bbcEast = 0, bbcWest = 0, nPrimVertices = 0, nPrimSum = 0, sample = 0, mcRunNumber = 0;
    Float_t coinc = 0, recoVz = 0;
    eventTree->SetBranchStatus("*", 0);
    for (const char *b : {"fill", "run", "zdcRate", "bbcEast", "bbcWest", "recoVz", "nPrimVertices", "nPrimSum", "sample"})
        eventTree->SetBranchStatus(b, 1);
    eventTree->SetBranchAddress("sample", &sample);
    eventTree->SetBranchAddress("fill", &fill);
    eventTree->SetBranchAddress("run", &mcRunNumber);
    eventTree->SetBranchAddress("zdcRate", &coinc);
    eventTree->SetBranchAddress("bbcEast", &bbcEast);
    eventTree->SetBranchAddress("bbcWest", &bbcWest);
    eventTree->SetBranchAddress("recoVz", &recoVz);
    eventTree->SetBranchAddress("nPrimVertices", &nPrimVertices);
    eventTree->SetBranchAddress("nPrimSum", &nPrimSum);
    // Efficiencies per sample (0 coherent, 1 incoherent): the samples have different physics,
    // so a combined efficiency would only reflect their mix.
    double sumW[nScheme] = {}, sumW2[nScheme] = {}, effW[2][nScheme] = {}, sumVtx[2][nScheme] = {}, sumBBC[2][nScheme] = {},
           sumOnly[2][nScheme] = {};
    Long64_t nMC = eventTree->GetEntries();
    for (Long64_t i = 0; i < nMC; i++)
    {
        eventTree->GetEntry(i);
        int run = mcRunNumber == -999 ? -1 : mcRunNumber; // zero-bias run from mc_skimmer.C
        double w[nScheme] = {1, wZdc->GetBinContent(wZdc->FindBin(coinc)), wFill->GetBinContent(wFill->FindBin(fill, coinc)),
                             run < 0 ? 0. : wRun->GetBinContent(wRun->FindBin(run)),
                             run < 0 ? 0. : wRunZdc->GetBinContent(wRunZdc->FindBin(run, coinc))};
        bool hasVtx = recoVz > -999;
        bool passBBC = bbcEast == 0 && bbcWest == 0;
        bool onlyVtx = hasVtx && nPrimVertices == 1 && nPrimSum == 2;
        for (int s = 0; s < nScheme; s++)
        {
            sumW[s] += w[s];
            sumW2[s] += w[s] * w[s];
            effW[sample][s] += w[s];
            if (hasVtx) sumVtx[sample][s] += w[s];
            if (passBBC) sumBBC[sample][s] += w[s];
            if (onlyVtx) sumOnly[sample][s] += w[s];
            mRate[s]->Fill(coinc, w[s]);
            mFill[s]->Fill(fillIndex.count(fill) ? fillIndex[fill] : -1, w[s]);
            if (run >= 0) mRun[s]->Fill(runIndex[run], w[s]);
        }
        for (int j = 0; j < 2; j++)
        {
            double ws = j == 0 ? w[0] : w[4];
            sRate[sample][j]->Fill(coinc, ws);
            sFill[sample][j]->Fill(fillIndex.count(fill) ? fillIndex[fill] : -1, ws);
            if (run >= 0) sRun[sample][j]->Fill(runIndex[run], ws);
        }
    }

    // Ratios to data and misplaced fraction per variable.
    TH1D **mAll[3] = {mRate, mFill, mRun};
    TH1D *dAll[3] = {dRate, dFill, dRun};
    const char *varName[3] = {"ZDC rate", "fill", "run"};
    TH1D *ratio[3][nScheme];
    double misplaced[3][nScheme];
    for (int v = 0; v < 3; v++)
        for (int s = 0; s < nScheme; s++)
        {
            TH1D *m = mAll[v][s];
            m->Scale(1. / m->Integral());
            misplaced[v][s] = 0;
            for (int b = 1; b <= m->GetNbinsX(); b++)
                misplaced[v][s] += 0.5 * std::abs(m->GetBinContent(b) - dAll[v]->GetBinContent(b));
            ratio[v][s] = (TH1D *)m->Clone(Form("ratio_%d_%d", v, s));
            ratio[v][s]->Divide(dAll[v]);
        }
    printf("\nmisplaced fraction of weighted MC vs data [%%]          n_eff / N\n");
    printf("%-12s %9s %9s %9s\n", "", varName[0], varName[1], varName[2]);
    for (int s = 0; s < nScheme; s++)
    {
        printf("%-12s", schemeName[s]);
        for (int v = 0; v < 3; v++) printf(" %9.2f", 100 * misplaced[v][s]);
        printf("    %.3f\n", sumW[s] * sumW[s] / (nMC * sumW2[s]));
    }
    const char *sampleName[2] = {"coherent", "incoherent"};
    printf("\nweighted MC efficiencies per sample [%%]\n");
    printf("%-24s %12s %12s %16s\n", "", "2-prim vtx", "BBC veto", "only vtx | vtx");
    for (int k = 0; k < 2; k++)
        for (int s = 0; s < nScheme; s++)
            printf("%-11s %-12s %12.3f %12.3f %16.3f\n", sampleName[k], schemeName[s], 100 * sumVtx[k][s] / effW[k][s],
                   100 * sumBBC[k][s] / effW[k][s], 100 * sumOnly[k][s] / sumVtx[k][s]);
    printf("\nper sample, misplaced fraction vs data [%%]\n");
    printf("%-24s %9s %9s %9s\n", "", varName[0], varName[1], varName[2]);
    for (int k = 0; k < 2; k++)
        for (int j = 0; j < 2; j++)
        {
            TH1D *sAll[3] = {sRate[k][j], sFill[k][j], sRun[k][j]};
            printf("%-11s %-12s", sampleName[k], j == 0 ? "no weight" : "w(run, R)");
            for (int v = 0; v < 3; v++)
            {
                if (sAll[v]->Integral() <= 0) { printf(" %9s", "-"); continue; }
                sAll[v]->Scale(1. / sAll[v]->Integral());
                double mis = 0;
                for (int b = 1; b <= sAll[v]->GetNbinsX(); b++)
                    mis += 0.5 * std::abs(sAll[v]->GetBinContent(b) - dAll[v]->GetBinContent(b));
                printf(" %9.2f", 100 * mis);
            }
            printf("\n");
        }

    // Three pads: MC / data vs rate, fill, run.
    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("c", "", 900, 1100);
    c->Divide(1, 3);
    const char *xTitle[3] = {"ZDC coincidence rate [Hz]", "", ""};
    for (int v = 0; v < 3; v++)
    {
        c->cd(v + 1);
        gPad->SetBottomMargin(v == 0 ? 0.12 : 0.2);
        TLegend *leg = new TLegend(0.12, 0.68, 0.88, 0.89);
        leg->SetNColumns(3);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetHeader(Form("misplaced events, %s:", varName[v]));
        for (int s = 0; s < nScheme; s++)
        {
            TH1D *r = ratio[v][s];
            r->SetTitle(Form(";%s;MC / data", xTitle[v]));
            r->SetLineColor(schemeColor[s]);
            r->SetMarkerColor(schemeColor[s]);
            r->SetMarkerStyle(20);
            r->SetMarkerSize(0.5);
            r->SetMinimum(0.4);
            r->SetMaximum(1.9);
            r->GetXaxis()->SetLabelSize(0.06);
            r->GetXaxis()->SetTitleSize(0.06);
            r->GetYaxis()->SetLabelSize(0.06);
            r->GetYaxis()->SetTitleSize(0.06);
            r->GetYaxis()->SetTitleOffset(0.6);
            if (v == 0) r->GetXaxis()->SetRangeUser(1300, 5000);
            if (v == 1)
                for (int k = 0; k < nFill; k++) r->GetXaxis()->SetBinLabel(k + 1, Form("fill %d", fills[k]));
            if (v == 2)
            {
                for (auto &rr : runIndex) r->GetXaxis()->SetBinLabel(rr.second + 1, Form("%d", rr.first));
                r->GetXaxis()->LabelsOption("v");
                r->GetXaxis()->SetLabelSize(0.05);
            }
            r->Draw(s == 0 ? "E" : "E SAME");
            leg->AddEntry(r, Form("%s: %.1f%%", schemeName[s], 100 * misplaced[v][s]), "lp");
        }
        TLine *one = new TLine(ratio[v][0]->GetXaxis()->GetBinLowEdge(ratio[v][0]->GetXaxis()->GetFirst()), 1,
                               ratio[v][0]->GetXaxis()->GetBinUpEdge(ratio[v][0]->GetXaxis()->GetLast()), 1);
        one->SetLineStyle(2);
        one->Draw();
        leg->Draw();
    }
    c->Print("compare_weights.pdf");
}
