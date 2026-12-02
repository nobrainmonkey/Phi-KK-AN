// Run from plots/events/pile_up:  root -l -b -q tof_vz.C
// Vz of coherent rho -> pi pi pairs with and without a TOF-matched track. The TOF only sees
// the triggered bunch crossing, so TOF-matched pairs are in time; pairs from other crossings
// (out-of-time pileup) show up only in the no-TOF sample, as extra vz tails.
// Selection: BBC veto, 2 primary tracks, Vr <= 5 cm, |vz| <= 100 cm, both tracks
// |nsigma_pi| < 3 and nHits >= 20, 0.7 < M < 0.84 GeV/c^2, pT < 0.1 GeV/c, |y| < 1.
// TOF acceptance, applied to both samples: both tracks |eta| < 0.5 and pT > 0.2 GeV/c, so
// every track reaches the TOF radius (~210 cm) inside the barrel from any vertex in
// |vz| <= 100 cm (|vz + 210 sinh(eta)| <= 209 cm; pions need pT > ~0.16 GeV/c to reach it).
// An in-time pair then misses the TOF only through matching inefficiency, not geometry.
// Both distributions are normalized to their pairs in the core |vz + 5| < 20 cm.
// Output: tof_vz.pdf (top: vz, bottom: no-TOF / TOF).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void tof_vz(TString input_file = "../../../data/rho_pipi_mudst.root")
{
    double massMin = 0.6, massMax = 0.95; // GeV/c^2
    double pairPtMax = 1.;               // GeV/c
    double yMax = 1.0;
    double nSigmaPionMax = 3;
    int nHitsMin = 20;
    double vzMax = 100, vrMax = 5; // cm
    double vzCentre = -5, coreHalfWidth = 20, windowHalfWidth = 45; // cm
    double trackEtaMax = 0.5, trackPtMin = 0.2; // TOF acceptance; GeV/c

    TFile *file = TFile::Open(input_file, "READ");
    TTree *tree = (TTree *)file->Get("uls_data");

    Double_t pairPt = 0, pairY = 0, mass = 0, vx = 0, vy = 0, vz = 0;
    Double_t nsp1 = 0, nsp2 = 0, eta1 = 0, eta2 = 0, pt1 = 0, pt2 = 0;
    UShort_t bbcEast = 0, bbcWest = 0, nhits1 = 0, nhits2 = 0;
    UInt_t nPrimary = 0;
    Int_t nTofMatched = 0;
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_vx", &vx);
    tree->SetBranchAddress("uls_phi_vy", &vy);
    tree->SetBranchAddress("uls_phi_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_nsigma_pion", &nsp1);
    tree->SetBranchAddress("uls_kaon2_nsigma_pion", &nsp2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nhits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nhits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_n_tof_matched", &nTofMatched);

    TH1D *hTof = new TH1D("vz_tof", ";v_{z} [cm];Pairs / core pairs", 40, -100, 100);
    TH1D *hNoTof = new TH1D("vz_notof", ";v_{z} [cm];Pairs / core pairs", 40, -100, 100);

    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry)
    {
        tree->GetEntry(entry);
        bool passBBC = bbcEast == 0 && bbcWest == 0;
        bool passMultiplicity = nPrimary == 2;
        bool passVertex = std::abs(vz) <= vzMax && std::hypot(vx, vy) <= vrMax;
        bool passPion = std::abs(nsp1) < nSigmaPionMax && std::abs(nsp2) < nSigmaPionMax;
        bool passHits = nhits1 >= nHitsMin && nhits2 >= nHitsMin;
        bool passMass = mass > massMin && mass < massMax;
        bool passPairPt = pairPt < pairPtMax;
        bool passY = std::abs(pairY) < yMax;
        bool passTofAcceptance = std::abs(eta1) < trackEtaMax && std::abs(eta2) < trackEtaMax &&
                                 pt1 > trackPtMin && pt2 > trackPtMin;
        if (!(passBBC && passMultiplicity && passVertex && passPion && passHits && passMass && passPairPt && passY &&
              passTofAcceptance))
            continue;
        if (nTofMatched >= 1)
            hTof->Fill(vz);
        else
            hNoTof->Fill(vz);
    }

    // Pairs in the core and outside the analysis window, per sample.
    int coreLow = hTof->FindBin(vzCentre - coreHalfWidth + 1e-3), coreHigh = hTof->FindBin(vzCentre + coreHalfWidth - 1e-3);
    int winLow = hTof->FindBin(vzCentre - windowHalfWidth + 1e-3), winHigh = hTof->FindBin(vzCentre + windowHalfWidth - 1e-3);
    double coreTof = hTof->Integral(coreLow, coreHigh), coreNoTof = hNoTof->Integral(coreLow, coreHigh);
    double tailTof = 1 - hTof->Integral(winLow, winHigh) / hTof->Integral();
    double tailNoTof = 1 - hNoTof->Integral(winLow, winHigh) / hNoTof->Integral();
    printf("TOF-matched pairs %.0f (core %.0f), outside |vz+5| <= 45: %.3f\n", hTof->Integral(), coreTof, tailTof);
    printf("no-TOF pairs      %.0f (core %.0f), outside |vz+5| <= 45: %.3f\n", hNoTof->Integral(), coreNoTof, tailNoTof);
    printf("no-TOF / TOF: core %.3f, all %.3f\n", coreNoTof / coreTof, hNoTof->Integral() / hTof->Integral());

    hTof->Sumw2();
    hNoTof->Sumw2();
    hTof->Scale(1. / coreTof);
    hNoTof->Scale(1. / coreNoTof);
    TH1D *hRatio = (TH1D *)hNoTof->Clone("ratio");
    hRatio->Divide(hTof);
    hRatio->GetYaxis()->SetTitle("no TOF / TOF");

    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("c", "", 800, 800);
    TPad *top = new TPad("top", "", 0, 0.35, 1, 1);
    TPad *bottom = new TPad("bottom", "", 0, 0, 1, 0.35);
    top->SetBottomMargin(0.02);
    bottom->SetTopMargin(0.02);
    bottom->SetBottomMargin(0.25);
    top->Draw();
    bottom->Draw();

    top->cd();
    hTof->SetLineColor(kBlack);
    hTof->SetMarkerStyle(20);
    hNoTof->SetLineColor(kRed + 1);
    hNoTof->SetMarkerColor(kRed + 1);
    hNoTof->SetMarkerStyle(24);
    // Headroom above the peak for the text and the legend.
    double topMax = 1.6 * std::max(hTof->GetMaximum(), hNoTof->GetMaximum());
    hTof->SetMinimum(0);
    hTof->SetMaximum(topMax);
    hTof->GetXaxis()->SetLabelSize(0);
    hTof->Draw("E1");
    hNoTof->Draw("E1 SAME");
    // Single-Gaussian fit to each sample, to compare the widths: TOF-matched over |vz| <= 100 cm,
    // no-TOF over |vz + 5| <= 50 cm (the central peak, without the flat pileup plateau).
    double noTofFitMin = vzCentre - 50, noTofFitMax = vzCentre + 50; // cm
    TF1 *gausTof = new TF1("gaus_tof", "gaus", -vzMax, vzMax);
    TF1 *gausNoTof = new TF1("gaus_notof", "gaus", noTofFitMin, noTofFitMax);
    gausTof->SetParameters(hTof->GetMaximum(), -5, 20);
    gausNoTof->SetParameters(hNoTof->GetMaximum(), -5, 40);
    hTof->Fit(gausTof, "QR0");
    hNoTof->Fit(gausNoTof, "QR0");
    gausTof->SetLineColor(kBlack);
    gausNoTof->SetLineColor(kRed + 1);
    gausTof->SetLineWidth(2);
    gausNoTof->SetLineWidth(2);
    gausTof->Draw("SAME");
    gausNoTof->Draw("SAME");
    printf("Gaussian sigma: TOF %.1f +- %.1f cm, no TOF %.1f +- %.1f cm\n", gausTof->GetParameter(2),
           gausTof->GetParError(2), gausNoTof->GetParameter(2), gausNoTof->GetParError(2));
    TLegend *leg = new TLegend(0.60, 0.76, 0.88, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(hTof, Form("TOF-matched, #sigma = %.1f cm", gausTof->GetParameter(2)), "lp");
    leg->AddEntry(hNoTof, Form("no TOF match, #sigma = %.1f cm", gausNoTof->GetParameter(2)), "lp");
    leg->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.035);
    text.DrawLatex(0.13, 0.84, Form("#rho^{0} #rightarrow #pi^{+}#pi^{-}, p_{T} < %.1f GeV/c, %.2f < M < %.2f GeV/c^{2}", pairPtMax, massMin, massMax));
    text.DrawLatex(0.13, 0.79, Form("both tracks |#eta| < %.1f, p_{T} > %.1f GeV/c", trackEtaMax, trackPtMin));
    text.DrawLatex(0.13, 0.74, "normalized in |v_{z} + 5| < 20 cm");

    // Ratio on a log scale: the TOF-matched tails fall much faster, so the ratio reaches
    // well above 1 away from the centre.
    bottom->cd();
    bottom->SetLogy();
    double ratioMax = 1;
    for (int b = 1; b <= hRatio->GetNbinsX(); b++)
        if (hRatio->GetBinContent(b) > ratioMax)
            ratioMax = hRatio->GetBinContent(b);
    double ratioLow = 0.5, ratioHigh = 2 * ratioMax;
    hRatio->SetLineColor(kBlack);
    hRatio->SetMarkerStyle(20);
    hRatio->SetMinimum(ratioLow);
    hRatio->SetMaximum(ratioHigh);
    hRatio->GetXaxis()->SetTitleSize(0.10);
    hRatio->GetXaxis()->SetLabelSize(0.09);
    hRatio->GetYaxis()->SetTitleSize(0.09);
    hRatio->GetYaxis()->SetTitleOffset(0.5);
    hRatio->GetYaxis()->SetLabelSize(0.08);
    hRatio->Draw("E1");
    TLine one(-100, 1, 100, 1);
    one.SetLineStyle(2);
    one.Draw();

    // Analysis window -50 <= vz <= 40 cm; in the top pad the lines stop below the text.
    for (int k = 0; k < 2; k++)
    {
        double z = k == 0 ? vzCentre - windowHalfWidth : vzCentre + windowHalfWidth;
        top->cd();
        TLine *lineTop = new TLine(z, 0, z, 0.65 * topMax);
        lineTop->SetLineStyle(2);
        lineTop->SetLineColor(kGray + 2);
        lineTop->Draw();
        bottom->cd();
        TLine *lineBottom = new TLine(z, ratioLow, z, ratioHigh);
        lineBottom->SetLineStyle(2);
        lineBottom->SetLineColor(kGray + 2);
        lineBottom->Draw();
    }
    c->Print("tof_vz.pdf");
}
