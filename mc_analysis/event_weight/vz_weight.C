// Run from mc_analysis/event_weight/ after mc_skimmer.C:  root -l -b -q vz_weight.C
// Vz weight for the MC (all samples), on the generated (true) vertex:
//   w_vz(z, sample) = f_lum(z) / g_sample(z),  both unit area,
// f_lum:    in-time luminous region from TOF-matched di-pions (plots/events/vz_pion.C,
//           ULS - LS, no Vr cut), the same double Gaussian that gives eps_Vz = 0.960;
// g_sample: generated Vz of the sample set used for an efficiency (sample 0 coherent,
//           1 incoherent), the 18.6 and 40 cm Gaussians mixed by their event counts in
//           the tuple. Dividing by the mixture, not by each event's own Gaussian, keeps the
//           18.6 cm events from large weights where the 40 cm events cover the tails.
// The generated vertex is independent of the zero-bias event, so the full event weight is
// w = w_run_zdc(run, R) * w_vz(trueVz, sample).
// Use: TF2 *w_vz = (TF2 *)TFile::Open("vz_weight.root")->Get("w_vz");
//      w = w_vz->Eval(trueVz, sample).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TF2.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TROOT.h"
#include <cmath>
#include <cstdio>

void vz_weight(const char *mcFile = "../mc_event_tuple.root")
{
    // In-time luminous region: unit-area Gaussians, area fraction w2 in the wide one.
    double mu1 = -5.45, sigma1 = 18.47, mu2 = -2.95, sigma2 = 32.4, w2 = 0.169;
    double winLow = -50, winHigh = 40; // |vz + 5| <= 45 cm
    double zMin = -150, zMax = 150;    // cm, range of the weight function and plots

    // Generated Vz per generated width: check that it is the Gaussian of the generator.
    TFile *mc = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)mc->Get("event");
    gROOT->cd();
    double genSigma[2] = {18.6, 40}, genMu = 0, genCount = 0;
    for (int k = 0; k < 2; k++)
    {
        TH1D *h = new TH1D(Form("gen_sigma_%d", k), "", 400, -200, 200);
        eventTree->Project(h->GetName(), "trueVz", Form("trueVz > -998 && abs(sigmaVz - %g) < 0.1", genSigma[k]));
        h->Fit("gaus", "Q0", "", -5.45 - 3 * genSigma[k], -5.45 + 3 * genSigma[k]);
        TF1 *g = h->GetFunction("gaus");
        printf("generated sigma_z = %.1f cm: %.0f events, fit mu = %.3f, sigma = %.3f cm\n", genSigma[k], h->GetEntries(),
               g->GetParameter(1), g->GetParameter(2));
        genMu += g->GetParameter(1) * h->GetEntries();
        genCount += h->GetEntries();
    }
    genMu /= genCount;
    double narrowFrac[2];
    for (int k = 0; k < 2; k++)
    {
        double nNarrow = eventTree->GetEntries(Form("trueVz > -998 && sample == %d && abs(sigmaVz - 18.6) < 0.1", k));
        double nAll = eventTree->GetEntries(Form("trueVz > -998 && sample == %d", k));
        narrowFrac[k] = nNarrow / nAll;
        printf("sample %d: %.0f events, fraction at 18.6 cm = %.3f\n", k, nAll, narrowFrac[k]);
    }

    TF1 *fLum = new TF1("f_lum", "(1-[4])*TMath::Gaus(x,[0],[1],1) + [4]*TMath::Gaus(x,[2],[3],1)", zMin, zMax);
    fLum->SetParameters(mu1, sigma1, mu2, sigma2, w2);
    fLum->SetNpx(600);
    // y = sample (0 coherent, 1 incoherent); [6], [7]: fraction at 18.6 cm of each.
    TF2 *wVz = new TF2("w_vz",
                       "((1-[4])*TMath::Gaus(x,[0],[1],1) + [4]*TMath::Gaus(x,[2],[3],1))"
                       " / (([6]*(1-y)+[7]*y)*TMath::Gaus(x,[5],[8],1) + (1-[6]*(1-y)-[7]*y)*TMath::Gaus(x,[5],[9],1))",
                       zMin, zMax, 0, 1);
    double par[10] = {mu1, sigma1, mu2, sigma2, w2, genMu, narrowFrac[0], narrowFrac[1], genSigma[0], genSigma[1]};
    wVz->SetParameters(par);

    // Generated and weighted Vz per sample (0 coherent, 1 incoherent); mean weight and
    // n_eff / N inside the window, where the efficiency is defined.
    const char *sampleName[2] = {"coherent", "incoherent"};
    TH1D *hGen[2], *hW[2], *closure[2];
    for (int k = 0; k < 2; k++)
    {
        hGen[k] = new TH1D(Form("gen_%d", k), ";generated V_{z} [cm];normalized / cm", 300, zMin, zMax);
        hW[k] = new TH1D(Form("gen_weighted_%d", k), ";generated V_{z} [cm];normalized / cm", 300, zMin, zMax);
        hGen[k]->Sumw2();
        hW[k]->Sumw2();
    }
    Float_t trueVz = 0, sigmaVz = 0;
    Int_t sample = 0;
    eventTree->SetBranchStatus("*", 0);
    for (const char *b : {"trueVz", "sigmaVz", "sample"}) eventTree->SetBranchStatus(b, 1);
    eventTree->SetBranchAddress("trueVz", &trueVz);
    eventTree->SetBranchAddress("sigmaVz", &sigmaVz);
    eventTree->SetBranchAddress("sample", &sample);
    double nWin[2] = {}, sumW[2] = {}, sumW2[2] = {};
    for (Long64_t i = 0; i < eventTree->GetEntries(); i++)
    {
        eventTree->GetEntry(i);
        if (trueVz < -998) continue;
        double w = wVz->Eval(trueVz, sample);
        hGen[sample]->Fill(trueVz);
        hW[sample]->Fill(trueVz, w);
        if (trueVz < winLow || trueVz > winHigh) continue;
        nWin[sample]++;
        sumW[sample] += w;
        sumW2[sample] += w * w;
    }
    double lumTotal = fLum->Integral(zMin, zMax);
    for (int k = 0; k < 2; k++)
    {
        hGen[k]->Scale(1. / hGen[k]->Integral(), "width");
        hW[k]->Scale(1. / hW[k]->Integral(), "width");
        closure[k] = (TH1D *)hW[k]->Clone(Form("closure_%d", k));
        closure[k]->Reset();
        double maxDev = 0;
        for (int b = 1; b <= hW[k]->GetNbinsX(); b++)
        {
            double lo = hW[k]->GetBinLowEdge(b), hi = hW[k]->GetBinLowEdge(b + 1);
            double expect = fLum->Integral(lo, hi) / (hi - lo) / lumTotal;
            if (expect <= 0) continue;
            closure[k]->SetBinContent(b, hW[k]->GetBinContent(b) / expect);
            closure[k]->SetBinError(b, hW[k]->GetBinError(b) / expect);
            if (lo >= winLow && hi <= winHigh) maxDev = std::max(maxDev, std::abs(hW[k]->GetBinContent(b) / expect - 1));
        }
        printf("%s: inside the window n_eff / N = %.3f; closure max |weighted MC / f_lum - 1| = %.4f\n", sampleName[k],
               sumW[k] * sumW[k] / (nWin[k] * sumW2[k]), maxDev);
    }
    for (int k = 0; k < 2; k++)
        printf("w_vz %s: centre %.3f, window edges %.3f / %.3f, at -70 cm %.2f, at -100 cm %.2f\n", sampleName[k], wVz->Eval(-5, k),
               wVz->Eval(winLow, k), wVz->Eval(winHigh, k), wVz->Eval(-70, k), wVz->Eval(-100, k));

    TFile *out = new TFile("vz_weight.root", "RECREATE");
    wVz->Write();
    fLum->Write();
    for (int k = 0; k < 2; k++)
    {
        hGen[k]->Write();
        hW[k]->Write();
    }
    out->Close();

    // Top: distributions (log y). Middle: w_vz per generated width. Bottom: closure.
    gStyle->SetOptStat(0);
    int genColor[2] = {kBlue, kGreen + 2}, wColor[2] = {kBlack, kMagenta + 1};
    TCanvas *c = new TCanvas("c", "", 800, 1000);
    TPad *p1 = new TPad("p1", "", 0, 0.52, 1, 1);
    TPad *p2 = new TPad("p2", "", 0, 0.28, 1, 0.52);
    TPad *p3 = new TPad("p3", "", 0, 0, 1, 0.28);
    p1->SetBottomMargin(0.02);
    p2->SetTopMargin(0.02);
    p2->SetBottomMargin(0.02);
    p3->SetTopMargin(0.02);
    p3->SetBottomMargin(0.3);
    for (TPad *p : {p1, p2, p3}) p->Draw();

    p1->cd();
    p1->SetLogy();
    TLegend *leg = new TLegend(0.12, 0.62, 0.55, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    for (int k = 0; k < 2; k++)
    {
        hGen[k]->SetLineColor(genColor[k]);
        hGen[k]->SetMinimum(1e-5);
        hGen[k]->SetMaximum(0.1);
        hGen[k]->GetXaxis()->SetLabelSize(0);
        hGen[k]->GetXaxis()->SetRangeUser(-100, 100);
        hGen[k]->Draw(k == 0 ? "HIST" : "HIST SAME");
        leg->AddEntry(hGen[k], Form("MC generated, %s (%.0f%% at 18.6 cm)", sampleName[k], 100 * narrowFrac[k]), "l");
    }
    fLum->SetLineColor(kRed);
    fLum->Draw("SAME");
    leg->AddEntry(fLum, "f_{lum}: in-time luminous region (TOF di-pions)", "l");
    for (int k = 0; k < 2; k++)
    {
        hW[k]->SetMarkerStyle(k == 0 ? 20 : 24);
        hW[k]->SetMarkerSize(0.4);
        hW[k]->SetMarkerColor(wColor[k]);
        hW[k]->SetLineColor(wColor[k]);
        hW[k]->Draw("E SAME");
        leg->AddEntry(hW[k], Form("%s weighted by w_{vz}", sampleName[k]), "lp");
    }
    leg->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.035);
    text.SetTextColor(kRed + 1);
    text.DrawLatex(0.60, 0.84, "f_{lum} = (1-w_{2}) G_{1} + w_{2} G_{2}");
    text.DrawLatex(0.60, 0.79, Form("#mu_{1} = %.2f, #sigma_{1} = %.2f cm", mu1, sigma1));
    text.DrawLatex(0.60, 0.74, Form("#mu_{2} = %.2f, #sigma_{2} = %.1f cm", mu2, sigma2));
    text.DrawLatex(0.60, 0.69, Form("w_{2} = %.3f", w2));
    text.SetTextColor(kBlack);
    text.DrawLatex(0.10, 0.93, "w_{vz} = f_{lum}(z) / g_{sample}(z) on the generated V_{z}; G: unit-area Gaussian");

    p2->cd();
    TF1 *w18 = new TF1("w18", [&](double *x, double *) { return wVz->Eval(x[0], 1); }, zMin, zMax, 0);
    TF1 *w40 = new TF1("w40", [&](double *x, double *) { return wVz->Eval(x[0], 0); }, zMin, zMax, 0);
    TH1D *frame2 = new TH1D("frame2", ";;w_{vz}", 1, -100, 100);
    frame2->SetMinimum(0);
    frame2->SetMaximum(4);
    frame2->GetXaxis()->SetLabelSize(0);
    frame2->GetYaxis()->SetTitleSize(0.09);
    frame2->GetYaxis()->SetTitleOffset(0.45);
    frame2->GetYaxis()->SetLabelSize(0.08);
    frame2->Draw();
    w18->SetLineColor(kGreen + 2);
    w40->SetLineColor(kBlue);
    w18->SetNpx(600);
    w40->SetNpx(600);
    w18->SetRange(-100, 100);
    w40->SetRange(-100, 100);
    w18->Draw("SAME");
    w40->Draw("SAME");
    for (double x : {winLow, winHigh})
    {
        TLine *l = new TLine(x, 0, x, 4);
        l->SetLineStyle(2);
        l->SetLineColor(kGray + 2);
        l->Draw();
    }
    TLegend *leg2 = new TLegend(0.70, 0.70, 0.88, 0.94);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetTextSize(0.07);
    leg2->AddEntry(w40, "coherent", "l");
    leg2->AddEntry(w18, "incoherent", "l");
    leg2->Draw();

    p3->cd();
    for (int k = 0; k < 2; k++)
    {
        closure[k]->SetTitle(";generated V_{z} [cm];weighted MC / f_{lum}");
        closure[k]->SetMarkerStyle(k == 0 ? 20 : 24);
        closure[k]->SetMarkerSize(0.4);
        closure[k]->SetMarkerColor(wColor[k]);
        closure[k]->SetLineColor(wColor[k]);
        closure[k]->SetMinimum(0.9);
        closure[k]->SetMaximum(1.1);
        closure[k]->GetXaxis()->SetRangeUser(-100, 100);
        closure[k]->GetXaxis()->SetTitleSize(0.11);
        closure[k]->GetXaxis()->SetLabelSize(0.09);
        closure[k]->GetYaxis()->SetTitleSize(0.09);
        closure[k]->GetYaxis()->SetTitleOffset(0.45);
        closure[k]->GetYaxis()->SetLabelSize(0.08);
        closure[k]->GetYaxis()->SetNdivisions(505);
        closure[k]->Draw(k == 0 ? "E" : "E SAME");
    }
    TLine *one = new TLine(-100, 1, 100, 1);
    one->SetLineStyle(2);
    one->Draw();
    c->Print("vz_weight.pdf");
}
