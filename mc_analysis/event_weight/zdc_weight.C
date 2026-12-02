// Run from mc_analysis/event_weight/ after mc_skimmer.C:  root -l -b -q zdc_weight.C
// Writes both versions: zdc_weight_full.root/.pdf and zdc_weight_ana.root/.pdf.
// ZDC coincidence-rate weight for the MC (coherent and incoherent samples): w(R) = data(R) / MC(R), both
// normalized. Data: all zdcmb events (luminosity weighted), not the candidates.
// Use: w = w_zdc->GetBinContent(w_zdc->FindBin(zdcRate)); MC events outside the
// binned range land in the under/overflow bins and get w = 0.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TROOT.h"

void make_weight(int version, const char *mcFile, const char *dataFile)
{
    // Version 1, full range: 100 Hz bins over 1.5-4.6 kHz, where nearly all the
    // data are; one bin below, and coarse bins above 4.6 kHz, where the data are
    // sparse (< 0.5 %) and both distributions are spiky (per-run scaler values).
    const int nBins1 = 36;
    double edges1[nBins1 + 1] = {1300, 1500, 1600, 1700, 1800, 1900, 2000, 2100, 2200, 2300,
                                 2400, 2500, 2600, 2700, 2800, 2900, 3000, 3100, 3200, 3300,
                                 3400, 3500, 3600, 3700, 3800, 3900, 4000, 4100, 4200, 4300,
                                 4400, 4500, 4600, 5000, 5500, 6000, 6700}; // Hz
    // Version 2, analysis range: 100 Hz bins up to 5.1 kHz (the highest candidate
    // is at 5.0 kHz); data and MC above it are left out of both normalizations.
    const int nBins2 = 37;
    double edges2[nBins2 + 1] = {1300, 1500, 1600, 1700, 1800, 1900, 2000, 2100, 2200, 2300,
                                 2400, 2500, 2600, 2700, 2800, 2900, 3000, 3100, 3200, 3300,
                                 3400, 3500, 3600, 3700, 3800, 3900, 4000, 4100, 4200, 4300,
                                 4400, 4500, 4600, 4700, 4800, 4900, 5000, 5100}; // Hz
    int nBins = version == 1 ? nBins1 : nBins2;
    double *edges = version == 1 ? edges1 : edges2;
    double rateMin = edges[0], rateMax = edges[nBins];
    const char *tag = version == 1 ? "full" : "ana";
    TString output = Form("zdc_weight_%s.root", tag);

    // Data: all-event histogram (10 Hz bins), rebinned to the weight binning.
    TFile *data = TFile::Open(dataFile);
    TH1D *hAll = (TH1D *)data->Get("hAllEventZDCCoincidenceRate");
    gROOT->cd();
    TH1D *hData = new TH1D("zdc_data", ";ZDC coincidence rate [Hz];Normalized", nBins, edges);
    for (int b = 1; b <= hAll->GetNbinsX(); b++)
    {
        int target = hData->FindBin(hAll->GetBinCenter(b));
        if (target < 1 || target > nBins) continue;
        hData->AddBinContent(target, hAll->GetBinContent(b));
    }
    // AddBinContent does not count entries, so Scale would start the errors from
    // zero; set the Poisson errors explicitly.
    for (int b = 1; b <= nBins; b++)
        hData->SetBinError(b, sqrt(hData->GetBinContent(b)));
    double dataOutside = hAll->Integral() - hData->Integral();
    printf("data events %.0f, outside [%g, %g) Hz: %.0f\n", hAll->Integral(), rateMin, rateMax, dataOutside);

    // MC: every generated event of the MC tuple.
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    gROOT->cd();
    TH1D *hMC = new TH1D("zdc_mc", ";ZDC coincidence rate [Hz];Normalized", nBins, edges);
    eventTree->Project("zdc_mc", "zdcRate");
    printf("MC events %lld, outside [%g, %g) Hz: %.0f\n", eventTree->GetEntries(), rateMin, rateMax,
           eventTree->GetEntries() - hMC->Integral());

    hData->Scale(1. / hData->Integral());
    hMC->Scale(1. / hMC->Integral());

    TH1D *hWeight = (TH1D *)hData->Clone("w_zdc");
    hWeight->Divide(hMC);
    hWeight->GetYaxis()->SetTitle("w_{ZDC} = data / MC");

    TFile *out = new TFile(output, "RECREATE");
    hData->Write();
    hMC->Write();
    hWeight->Write();
    out->Close();

    // Data and MC (top), weight (bottom).
    TCanvas *c = new TCanvas("c", "", 800, 800);
    TPad *top = new TPad("top", "", 0, 0.35, 1, 1);
    TPad *bottom = new TPad("bottom", "", 0, 0, 1, 0.35);
    top->Draw();
    bottom->Draw();
    top->cd();
    // Per unit rate for drawing, since the bins have different widths.
    TH1D *hDataDraw = (TH1D *)hData->Clone("zdc_data_draw");
    TH1D *hMCDraw = (TH1D *)hMC->Clone("zdc_mc_draw");
    hDataDraw->Scale(1., "width");
    hMCDraw->Scale(1., "width");
    hDataDraw->GetYaxis()->SetTitle("Normalized / Hz");
    hDataDraw->SetStats(false);
    hDataDraw->SetLineColor(kBlack);
    hDataDraw->SetMarkerStyle(20);
    hMCDraw->SetLineColor(kRed);
    hDataDraw->Draw("E");
    hMCDraw->Draw("HIST SAME");
    TLegend *leg = new TLegend(0.65, 0.70, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->AddEntry(hDataDraw, "Data, all zdcmb events", "lp");
    leg->AddEntry(hMCDraw, "MC, all events", "l");
    leg->Draw();
    bottom->cd();
    hWeight->SetStats(false);
    hWeight->SetMarkerStyle(20);
    hWeight->Draw("E");
    c->Print(Form("zdc_weight_%s.pdf", tag));

    // Clean up, so the next version can reuse the names.
    delete c;
    delete hData;
    delete hMC;
    delete hWeight;
    delete hDataDraw;
    delete hMCDraw;
    data->Close();
    mc->Close();
}

void zdc_weight(const char *mcFile = "../mc_event_tuple.root",
                const char *dataFile = "../../data/phi-kk-mudst.root")
{
    make_weight(1, mcFile, dataFile); // full range
    make_weight(2, mcFile, dataFile); // analysis range
}
