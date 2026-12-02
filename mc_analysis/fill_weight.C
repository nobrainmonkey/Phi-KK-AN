// Run from mc_analysis/ after mc_skimmer.C:  root -l -b -q fill_weight.C
// Fill weight for the coherent MC: w(fill) = data(fill) / MC(fill), both
// normalized. Data: all zdcmb events per run (hAllEventRunNumber), summed per
// fill with the run-fill map of the UPCDst rho production. MC: the fill of each
// zero-bias event (the MC run number is 1 for every event, so runs can't be used).
// Use: w = w_fill->GetBinContent(w_fill->FindBin(fill)).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TROOT.h"
#include "TMath.h"
#include <map>

void fill_weight(const char *mcFile = "coherent_event_tuple.root",
                 const char *dataFile = "../data/phi-kk-mudst.root",
                 const char *mapFile = "../data/rho_pipi_upcdst.root")
{
    int fillMin = 24400, fillMax = 24500; // one bin per fill
    int nBins = fillMax - fillMin;

    // Run -> fill map.
    TFile *mapInput = TFile::Open(mapFile);
    TTree *runFill = (TTree *)mapInput->Get("lumi_run_fill_data");
    Int_t mapRun = 0, mapFill = 0;
    runFill->SetBranchAddress("run_number", &mapRun);
    runFill->SetBranchAddress("fill_number", &mapFill);
    std::map<int, int> fillOfRun;
    for (Long64_t i = 0; i < runFill->GetEntries(); i++)
    {
        runFill->GetEntry(i);
        fillOfRun[mapRun] = mapFill;
    }

    // Data: events per run (one bin per run), summed per fill.
    TFile *data = TFile::Open(dataFile);
    TH1D *hRun = (TH1D *)data->Get("hAllEventRunNumber");
    gROOT->cd();
    TH1D *hData = new TH1D("fill_data", ";Fill;Normalized", nBins, fillMin, fillMax);
    double noFill = 0;
    for (int b = 1; b <= hRun->GetNbinsX(); b++)
    {
        double n = hRun->GetBinContent(b);
        if (n <= 0) continue;
        int run = (int)TMath::Floor(hRun->GetXaxis()->GetBinLowEdge(b) + 0.5);
        if (fillOfRun.count(run) == 0)
        {
            noFill += n;
            continue;
        }
        hData->AddBinContent(hData->FindBin(fillOfRun[run]), n);
    }
    // AddBinContent does not count entries; set the Poisson errors explicitly.
    for (int b = 1; b <= nBins; b++)
        hData->SetBinError(b, sqrt(hData->GetBinContent(b)));
    printf("data events %.0f, in runs without a fill: %.0f\n", hRun->Integral(), noFill);

    // MC: every generated event of the coherent tuple.
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    gROOT->cd();
    TH1D *hMC = new TH1D("fill_mc", ";Fill;Normalized", nBins, fillMin, fillMax);
    eventTree->Project("fill_mc", "fill");
    printf("MC events %lld, outside fills [%d, %d): %.0f\n", eventTree->GetEntries(), fillMin, fillMax,
           eventTree->GetEntries() - hMC->Integral());

    hData->Scale(1. / hData->Integral());
    hMC->Scale(1. / hMC->Integral());

    TH1D *hWeight = (TH1D *)hData->Clone("w_fill");
    hWeight->Divide(hMC);
    hWeight->GetYaxis()->SetTitle("w_{fill} = data / MC");

    // Fills present in only one of the two get no usable weight.
    int firstFill = nBins, lastFill = 1;
    printf("fill    data     MC       weight\n");
    for (int b = 1; b <= nBins; b++)
    {
        double d = hData->GetBinContent(b), m = hMC->GetBinContent(b);
        if (d == 0 && m == 0) continue;
        if (b < firstFill) firstFill = b;
        if (b > lastFill) lastFill = b;
        printf("%d   %.4f   %.4f   %.3f +- %.3f", fillMin + b - 1, d, m, hWeight->GetBinContent(b), hWeight->GetBinError(b));
        if (m == 0) printf("   <- data fill missing in MC");
        if (d == 0) printf("   <- MC fill not in data, w = 0");
        printf("\n");
    }

    TFile *out = new TFile("fill_weight.root", "RECREATE");
    hData->Write();
    hMC->Write();
    hWeight->Write();
    out->Close();

    // Data and MC (top), weight (bottom), over the populated fills.
    TCanvas *c = new TCanvas("c", "", 800, 800);
    TPad *top = new TPad("top", "", 0, 0.35, 1, 1);
    TPad *bottom = new TPad("bottom", "", 0, 0, 1, 0.35);
    top->Draw();
    bottom->Draw();
    top->cd();
    hData->GetXaxis()->SetRange(firstFill - 2, lastFill + 2);
    hData->SetStats(false);
    hData->SetLineColor(kBlack);
    hData->SetMarkerStyle(20);
    hMC->SetLineColor(kRed);
    hData->Draw("E");
    hMC->Draw("HIST SAME");
    TLegend *leg = new TLegend(0.65, 0.70, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->AddEntry(hData, "Data, all zdcmb events", "lp");
    leg->AddEntry(hMC, "Coherent MC, all events", "l");
    leg->Draw();
    bottom->cd();
    hWeight->GetXaxis()->SetRange(firstFill - 2, lastFill + 2);
    hWeight->SetStats(false);
    hWeight->SetMarkerStyle(20);
    hWeight->Draw("E");
    c->Print("fill_weight.pdf");
}
