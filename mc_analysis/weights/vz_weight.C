// Run from mc_analysis/weights/ after ../mc_skimmer.C:   root -l -b -q vz_weight.C
//
// Event weight of the MC in the generated (true) vertex position z:
//
//     w_vz(z) = f_lum(z) / g_MC(z)          both normalized to unit area
//
// f_lum: the in-time luminous region, a double Gaussian fitted to TOF-matched di-pions
//        (plots/events/vz_pion.C, ULS - LS, no Vr cut). The same function gives eps_Vz = 0.960.
// g_MC:  the generated z. Every MC file is generated with a Gaussian of mean -5.45 cm and
//        width 18.6 or 40 cm (mc/README.txt). A sample set (coherent or incoherent) mixes the
//        two widths in proportion to their numbers of events:
//            g_MC(z) = f_narrow G(z; -5.45, 18.6) + (1 - f_narrow) G(z; -5.45, 40)
//        Each sample set has its own f_narrow, counted here from the tuple.
// Dividing by the mixture (not by each file's own Gaussian) keeps the 18.6 cm events from
// getting large weights in the tails, where the 40 cm events are.
//
// Output:
//   vz_weight.root   w_vz_coherent, w_vz_incoherent: the weight in 0.1 cm bins (for lookup),
//                    and f_narrow of each sample set (TParameter)
//   vz_weight.pdf    generated z, the luminous region, and the weights
//   vz_closure.pdf   weighted MC / luminous region versus z, for each sample set
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TMath.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>

// In-time luminous region (TOF-matched di-pions): area fraction w2 in the wide Gaussian.
const double lumMu1 = -5.45, lumSigma1 = 18.47; // cm
const double lumMu2 = -2.95, lumSigma2 = 32.4;  // cm
const double lumW2 = 0.169;

// Generator: Gaussian vertex around -5.45 cm, width 18.6 or 40 cm.
const double genMean = -5.45;                         // cm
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

// g_MC(z): generated z of a sample set with a fraction fNarrow of its events at 18.6 cm.
double GeneratedVz(double z, double fNarrow)
{
    return fNarrow * Gaussian(z, genMean, genSigmaNarrow) + (1 - fNarrow) * Gaussian(z, genMean, genSigmaWide);
}

// w_vz(z) for a sample set.
double VzWeight(double z, double fNarrow)
{
    return LuminousRegion(z) / GeneratedVz(z, fNarrow);
}

void vz_weight(const char *mcFile = "../mc_event_tuple.root")
{
    const double windowLow = -50, windowHigh = 40; // |vz + 5| <= 45 cm
    const char *sampleName[2] = {"coherent", "incoherent"};

    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    Int_t eventSample = 0;
    Float_t eventTrueVz = 0, eventSigmaVz = 0;
    eventTree->SetBranchStatus("*", 0); // read only the branches used below
    eventTree->SetBranchStatus("sample", 1);
    eventTree->SetBranchStatus("trueVz", 1);
    eventTree->SetBranchStatus("sigmaVz", 1);
    eventTree->SetBranchAddress("sample", &eventSample);
    eventTree->SetBranchAddress("trueVz", &eventTrueVz);
    eventTree->SetBranchAddress("sigmaVz", &eventSigmaVz);
    Long64_t nMC = eventTree->GetEntries();

    // ---------------------------------------------------------------------------------
    // Loop 1: fraction of each sample set generated at 18.6 cm
    // ---------------------------------------------------------------------------------
    double nNarrow[2] = {0, 0}, nAll[2] = {0, 0};
    for (Long64_t i = 0; i < nMC; i++)
    {
        eventTree->GetEntry(i);
        nAll[eventSample]++;
        if (std::abs(eventSigmaVz - genSigmaNarrow) < 0.1) nNarrow[eventSample]++;
    }
    double fNarrow[2];
    for (int sample = 0; sample < 2; sample++)
    {
        fNarrow[sample] = nNarrow[sample] / nAll[sample];
        printf("%-10s %.0f events, %.0f at 18.6 cm and %.0f at 40 cm: f_narrow = %.4f\n", sampleName[sample], nAll[sample],
               nNarrow[sample], nAll[sample] - nNarrow[sample], fNarrow[sample]);
    }

    // ---------------------------------------------------------------------------------
    // Loop 2: generated z, unweighted and weighted, per sample set
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    const int nZBins = 200;
    const double zMin = -100, zMax = 100; // cm, 1 cm bins
    TH1D *generated[2], *weighted[2];
    for (int sample = 0; sample < 2; sample++)
    {
        generated[sample] = new TH1D(Form("generated_%d", sample), ";generated V_{z} [cm];normalized / cm", nZBins, zMin, zMax);
        weighted[sample] = new TH1D(Form("weighted_%d", sample), ";generated V_{z} [cm];normalized / cm", nZBins, zMin, zMax);
        weighted[sample]->Sumw2();
    }
    double sumWWindow[2] = {0, 0}, sumW2Window[2] = {0, 0}, nWindow[2] = {0, 0};
    for (Long64_t i = 0; i < nMC; i++)
    {
        eventTree->GetEntry(i);
        double w = VzWeight(eventTrueVz, fNarrow[eventSample]);
        generated[eventSample]->Fill(eventTrueVz);
        weighted[eventSample]->Fill(eventTrueVz, w);
        if (eventTrueVz >= windowLow && eventTrueVz <= windowHigh)
        {
            nWindow[eventSample]++;
            sumWWindow[eventSample] += w;
            sumW2Window[eventSample] += w * w;
        }
    }

    // ---------------------------------------------------------------------------------
    // Closure: weighted MC / luminous region, both normalized over the plotted range
    // ---------------------------------------------------------------------------------
    double lumInRange = 0; // luminous region integrated over the plotted range, bin by bin
    for (int b = 1; b <= nZBins; b++)
        lumInRange += LuminousRegion(generated[0]->GetBinCenter(b)) * generated[0]->GetBinWidth(b);

    TH1D *closure[2];
    for (int sample = 0; sample < 2; sample++)
    {
        generated[sample]->Scale(1. / generated[sample]->Integral(), "width");
        weighted[sample]->Scale(1. / weighted[sample]->Integral(), "width");
        closure[sample] = (TH1D *)weighted[sample]->Clone(Form("closure_%d", sample));
        double maxDeviation = 0;
        for (int b = 1; b <= nZBins; b++)
        {
            double expected = LuminousRegion(weighted[sample]->GetBinCenter(b)) / lumInRange;
            double r = weighted[sample]->GetBinContent(b) / expected;
            closure[sample]->SetBinContent(b, r);
            closure[sample]->SetBinError(b, weighted[sample]->GetBinError(b) / expected);
            double z = weighted[sample]->GetBinCenter(b);
            if (z > windowLow && z < windowHigh && std::abs(r - 1) > maxDeviation) maxDeviation = std::abs(r - 1);
        }
        printf("%-10s inside the window: n_eff / N = %.3f, closure max |weighted MC / f_lum - 1| = %.4f\n", sampleName[sample],
               sumWWindow[sample] * sumWWindow[sample] / (nWindow[sample] * sumW2Window[sample]), maxDeviation);
        printf("%-10s w_vz: %.3f at -5 cm, %.3f / %.3f at -50 / 40 cm, %.3f at -70 cm, %.3f at -100 cm\n", sampleName[sample],
               VzWeight(-5, fNarrow[sample]), VzWeight(windowLow, fNarrow[sample]), VzWeight(windowHigh, fNarrow[sample]),
               VzWeight(-70, fNarrow[sample]), VzWeight(-100, fNarrow[sample]));
    }

    // ---------------------------------------------------------------------------------
    // Save: the weight of each sample set in 0.1 cm bins over +-200 cm, for lookup
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile("vz_weight.root", "RECREATE");
    for (int sample = 0; sample < 2; sample++)
    {
        TH1D *wHist = new TH1D(Form("w_vz_%s", sampleName[sample]), ";generated V_{z} [cm];w_{vz}", 4000, -200, 200);
        for (int b = 1; b <= wHist->GetNbinsX(); b++) wHist->SetBinContent(b, VzWeight(wHist->GetBinCenter(b), fNarrow[sample]));
        wHist->Write();
        TParameter<double>(Form("f_narrow_%s", sampleName[sample]), fNarrow[sample]).Write();
    }
    out->Close();

    // ---------------------------------------------------------------------------------
    // Plot 1: generated z, luminous region, weighted MC (top); weights (bottom)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TH1D *lumCurve = new TH1D("lum_curve", "", nZBins, zMin, zMax);
    TH1D *weightCurve[2];
    for (int sample = 0; sample < 2; sample++) weightCurve[sample] = new TH1D(Form("weight_curve_%d", sample), ";generated V_{z} [cm];w_{vz}", nZBins * 5, zMin, zMax);
    for (int b = 1; b <= nZBins; b++) lumCurve->SetBinContent(b, LuminousRegion(lumCurve->GetBinCenter(b)) / lumInRange);
    for (int sample = 0; sample < 2; sample++)
    {
        for (int b = 1; b <= weightCurve[sample]->GetNbinsX(); b++)
            weightCurve[sample]->SetBinContent(b, VzWeight(weightCurve[sample]->GetBinCenter(b), fNarrow[sample]));
    }

    TCanvas *c = new TCanvas("c", "", 800, 900);
    TPad *top = new TPad("top", "", 0, 0.38, 1, 1);
    TPad *bottom = new TPad("bottom", "", 0, 0, 1, 0.38);
    top->SetBottomMargin(0.02);
    bottom->SetTopMargin(0.02);
    bottom->SetBottomMargin(0.22);
    top->Draw();
    bottom->Draw();

    top->cd();
    top->SetLogy();
    int genColor[2] = {kBlue, kGreen + 2};
    int weightedColor[2] = {kBlack, kMagenta + 1};
    TLegend *leg = new TLegend(0.12, 0.62, 0.58, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    for (int sample = 0; sample < 2; sample++)
    {
        generated[sample]->SetLineColor(genColor[sample]);
        generated[sample]->SetMinimum(1e-5);
        generated[sample]->SetMaximum(0.1);
        generated[sample]->GetXaxis()->SetLabelSize(0);
        generated[sample]->Draw(sample == 0 ? "HIST" : "HIST SAME");
        leg->AddEntry(generated[sample], Form("MC generated, %s (f_{narrow} = %.3f)", sampleName[sample], fNarrow[sample]), "l");
    }
    lumCurve->SetLineColor(kRed);
    lumCurve->SetLineWidth(2);
    lumCurve->Draw("HIST L SAME");
    leg->AddEntry(lumCurve, "f_{lum}: in-time luminous region (TOF di-pions)", "l");
    for (int sample = 0; sample < 2; sample++)
    {
        weighted[sample]->SetMarkerStyle(sample == 0 ? 20 : 24);
        weighted[sample]->SetMarkerSize(0.4);
        weighted[sample]->SetMarkerColor(weightedColor[sample]);
        weighted[sample]->SetLineColor(weightedColor[sample]);
        weighted[sample]->Draw("E SAME");
        leg->AddEntry(weighted[sample], Form("%s weighted by w_{vz}", sampleName[sample]), "lp");
    }
    leg->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.033);
    text.SetTextColor(kRed + 1);
    text.DrawLatex(0.62, 0.84, "f_{lum} = (1-w_{2}) G(#mu_{1}, #sigma_{1}) + w_{2} G(#mu_{2}, #sigma_{2})");
    text.DrawLatex(0.62, 0.79, Form("#mu_{1} = %.2f, #sigma_{1} = %.2f cm", lumMu1, lumSigma1));
    text.DrawLatex(0.62, 0.74, Form("#mu_{2} = %.2f, #sigma_{2} = %.1f cm, w_{2} = %.3f", lumMu2, lumSigma2, lumW2));
    text.SetTextColor(kBlack);
    text.DrawLatex(0.10, 0.94, "w_{vz} = f_{lum}(z) / g_{MC}(z),  g_{MC} = f_{narrow} G(-5.45, 18.6) + (1 - f_{narrow}) G(-5.45, 40)");

    bottom->cd();
    weightCurve[0]->SetLineColor(genColor[0]);
    weightCurve[1]->SetLineColor(genColor[1]);
    weightCurve[1]->SetLineStyle(2);
    weightCurve[0]->SetMinimum(0);
    weightCurve[0]->SetMaximum(2);
    weightCurve[0]->GetXaxis()->SetTitleSize(0.08);
    weightCurve[0]->GetXaxis()->SetLabelSize(0.07);
    weightCurve[0]->GetYaxis()->SetTitleSize(0.08);
    weightCurve[0]->GetYaxis()->SetTitleOffset(0.5);
    weightCurve[0]->GetYaxis()->SetLabelSize(0.07);
    weightCurve[0]->Draw("HIST L");
    weightCurve[1]->Draw("HIST L SAME");
    for (double x : {windowLow, windowHigh})
    {
        TLine *line = new TLine(x, 0, x, 2);
        line->SetLineStyle(2);
        line->SetLineColor(kGray + 2);
        line->Draw();
    }
    TLegend *leg2 = new TLegend(0.68, 0.72, 0.88, 0.94);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetTextSize(0.06);
    leg2->AddEntry(weightCurve[0], "coherent", "l");
    leg2->AddEntry(weightCurve[1], "incoherent", "l");
    leg2->Draw();
    c->Print("vz_weight.pdf");

    // ---------------------------------------------------------------------------------
    // Plot 2: closure, weighted MC / luminous region
    // ---------------------------------------------------------------------------------
    TCanvas *cClosure = new TCanvas("c_closure", "", 800, 500);
    cClosure->SetTopMargin(0.12);
    for (int sample = 0; sample < 2; sample++)
    {
        closure[sample]->SetTitle(";generated V_{z} [cm];weighted MC / f_{lum}");
        closure[sample]->SetMarkerStyle(sample == 0 ? 20 : 24);
        closure[sample]->SetMarkerSize(0.5);
        closure[sample]->SetMarkerColor(weightedColor[sample]);
        closure[sample]->SetLineColor(weightedColor[sample]);
        closure[sample]->SetMinimum(0.9);
        closure[sample]->SetMaximum(1.1);
        closure[sample]->Draw(sample == 0 ? "E" : "E SAME");
    }
    TLine *one = new TLine(zMin, 1, zMax, 1);
    one->SetLineStyle(2);
    one->Draw();
    for (double x : {windowLow, windowHigh})
    {
        TLine *line = new TLine(x, 0.9, x, 1.1);
        line->SetLineStyle(2);
        line->SetLineColor(kGray + 2);
        line->Draw();
    }
    TLegend *leg3 = new TLegend(0.14, 0.72, 0.5, 0.86);
    leg3->SetBorderSize(0);
    leg3->SetFillStyle(0);
    leg3->AddEntry(closure[0], "coherent", "lp");
    leg3->AddEntry(closure[1], "incoherent", "lp");
    leg3->Draw();
    text.SetTextSize(0.04);
    text.DrawLatex(0.10, 0.92, "weighted MC / in-time luminous region; dashed: |V_{z}+5| #leq 45 cm");
    cClosure->Print("vz_closure.pdf");
}
