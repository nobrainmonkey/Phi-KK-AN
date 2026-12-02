// Run from plots/events/pile_up:  root -l -b -q phi_vz.C
// Vz of the coherent and incoherent phi -> K+ K- mass-window pairs (1.00 < M < 1.04 GeV/c^2),
// fitted with a single Gaussian over |vz| <= 100 cm, to compare with tof_vz.C.
// Selection: nominal coherent / incoherent selection, but |vz| <= 100 cm instead of the
// analysis window |vz + 5| <= 45 cm (dashed lines), so the tails are visible.
//   both:       BBC veto, 2 primary tracks, Vr <= 5 cm, both nHits >= 20, |y| < 0.5
//   coherent:   pT <= 0.1 GeV/c, chi2_KK <= 15, both track pT <= 0.20 GeV/c
//   incoherent: 0.3 < pT < 0.9 GeV/c, chi2_KK <= 10, chi2_pipi >= 15
// Low statistics: 10 cm bins, binned likelihood fit.
// Output: phi_vz.pdf (left coherent, right incoherent).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>

void phi_vz(TString input_file = "../../../data/phi-kk-mudst.root")
{
    double massMin = 1.00, massMax = 1.04; // GeV/c^2
    double pairYMax = 0.5;
    int nHitsMin = 20;
    double vzMax = 100, vrMax = 5; // cm
    double vzCentre = -5, windowHalfWidth = 45; // cm
    // Coherent.
    double cohPairPtMax = 0.1, cohChi2Max = 15, cohTrackPtMax = 0.20;
    // Incoherent.
    double incPairPtMin = 0.3, incPairPtMax = 0.9, incChi2Max = 10, incChi2PionMin = 15;

    // TOF-calibrated nsigma_K shift versus momentum.
    TFile *calibration = TFile::Open("../../track/PID/nsigmakaon_mean_vs_p.root", "READ");
    TH1D *shift = (TH1D *)calibration->Get("hMeanNSigmaKaon");
    double correctionMin = shift->GetBinCenter(1);
    double correctionMax = shift->GetBinCenter(shift->GetNbinsX());

    TFile *file = TFile::Open(input_file, "READ");
    TTree *tree = (TTree *)file->Get("uls_data");

    Double_t vx = 0, vy = 0, vz = 0, mass = 0, pairPt = 0, pairY = 0;
    Double_t pt1 = 0, pt2 = 0, eta1 = 0, eta2 = 0, nsk1 = 0, nsk2 = 0, chi2Pion = 0;
    UShort_t bbcEast = 0, bbcWest = 0, nhits1 = 0, nhits2 = 0;
    UInt_t nPrimary = 0;
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_event_vx", &vx);
    tree->SetBranchAddress("uls_pair_event_vy", &vy);
    tree->SetBranchAddress("uls_pair_event_vz", &vz);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nhits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nhits2);
    tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nsk1);
    tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nsk2);
    tree->SetBranchAddress("uls_phi_x2pipi", &chi2Pion);

    TH1D *hCoh = new TH1D("vz_coherent", ";v_{z} [cm];Pairs / 10 cm", 20, -100, 100);
    TH1D *hInc = new TH1D("vz_incoherent", ";v_{z} [cm];Pairs / 10 cm", 20, -100, 100);

    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry)
    {
        tree->GetEntry(entry);

        double correctionP1 = pt1 * std::cosh(eta1);
        double correctionP2 = pt2 * std::cosh(eta2);
        if (correctionP1 < correctionMin) correctionP1 = correctionMin;
        if (correctionP1 > correctionMax) correctionP1 = correctionMax;
        if (correctionP2 < correctionMin) correctionP2 = correctionMin;
        if (correctionP2 > correctionMax) correctionP2 = correctionMax;
        double nskCorr1 = nsk1 - shift->Interpolate(correctionP1);
        double nskCorr2 = nsk2 - shift->Interpolate(correctionP2);
        double chi2 = nskCorr1 * nskCorr1 + nskCorr2 * nskCorr2;

        bool passBBC = bbcEast == 0 && bbcWest == 0;
        bool passMultiplicity = nPrimary == 2;
        bool passVertex = std::abs(vz) <= vzMax && std::hypot(vx, vy) <= vrMax;
        bool passHits = nhits1 >= nHitsMin && nhits2 >= nHitsMin;
        bool passRapidity = std::abs(pairY) < pairYMax;
        bool passMass = mass > massMin && mass < massMax;
        if (!(passBBC && passMultiplicity && passVertex && passHits && passRapidity && passMass))
            continue;

        bool passCoherent = pairPt <= cohPairPtMax && chi2 <= cohChi2Max && pt1 <= cohTrackPtMax && pt2 <= cohTrackPtMax;
        bool passIncoherent = pairPt > incPairPtMin && pairPt < incPairPtMax && chi2 <= incChi2Max && chi2Pion >= incChi2PionMin;
        if (passCoherent)
            hCoh->Fill(vz);
        if (passIncoherent)
            hInc->Fill(vz);
    }

    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("c", "", 1400, 600);
    c->Divide(2, 1);
    TH1D *hists[2] = {hCoh, hInc};
    const char *labels[2] = {"Coherent #phi", "Incoherent #phi"};
    const char *selections[2] = {"p_{T} #leq 0.1 GeV/c, #chi^{2}_{KK} #leq 15, both track p_{T} #leq 0.20 GeV/c",
                                 "0.3 < p_{T} < 0.9 GeV/c, #chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15"};
    double zLow = vzCentre - windowHalfWidth, zHigh = vzCentre + windowHalfWidth;
    for (int k = 0; k < 2; k++)
    {
        TH1D *h = hists[k];
        TF1 *fit = new TF1(Form("gaus_%d", k), "gaus", -100, 100);
        fit->SetParameters(h->GetMaximum(), -5, 25);
        h->Fit(fit, "QLR0");

        double mu = fit->GetParameter(1), sigma = std::abs(fit->GetParameter(2));
        double muErr = fit->GetParError(1), sigmaErr = fit->GetParError(2);
        double nFit = fit->GetParameter(0) * sigma * sqrt(2 * TMath::Pi()) / h->GetBinWidth(1);
        double inWindow = 0.5 * (TMath::Erf((zHigh - mu) / (sqrt(2.) * sigma)) - TMath::Erf((zLow - mu) / (sqrt(2.) * sigma)));
        double inWindowCount = h->Integral(h->FindBin(zLow + 1e-3), h->FindBin(zHigh - 1e-3)) / h->Integral();
        printf("%-16s pairs %4.0f, rms %.1f cm | mu %6.2f +- %.2f sigma %5.2f +- %.2f | fitted pairs %.1f"
               " | in |vz+5|<=45: fit %.3f, counted %.3f\n",
               labels[k], h->GetEntries(), h->GetRMS(), mu, muErr, sigma, sigmaErr, nFit, inWindow, inWindowCount);

        c->cd(k + 1);
        gPad->SetTopMargin(0.25);
        h->SetTitle("");
        h->SetMinimum(0);
        h->SetMaximum(1.5 * h->GetMaximum());
        h->SetMarkerStyle(20);
        h->SetLineColor(kBlack);
        h->Draw("E1");
        fit->SetLineColor(kRed + 1);
        fit->SetLineWidth(2);
        fit->Draw("SAME");

        gPad->Update();
        double lineHigh = gPad->GetUymin() + 0.60 * (gPad->GetUymax() - gPad->GetUymin());
        TLine *line0 = new TLine(zLow, 0, zLow, lineHigh);
        TLine *line1 = new TLine(zHigh, 0, zHigh, lineHigh);
        line0->SetLineStyle(2);
        line1->SetLineStyle(2);
        line0->SetLineColor(kGray + 2);
        line1->SetLineColor(kGray + 2);
        line0->Draw();
        line1->Draw();

        TLegend *leg = new TLegend(0.64, 0.61, 0.88, 0.73);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(h, Form("%.0f pairs", h->GetEntries()), "lp");
        leg->AddEntry(fit, "Gaussian", "l");
        leg->Draw();
        TLatex text;
        text.SetNDC();
        // Selection, above the frame.
        text.SetTextSize(0.034);
        text.DrawLatex(0.10, 0.94, Form("%s, Run-19 Au+Au, zdcmb", labels[k]));
        text.SetTextSize(0.028);
        text.DrawLatex(0.10, 0.895, "BBC veto, N_{prim} = 2, V_{r} #leq 5 cm, |v_{z}| #leq 100 cm, both N_{hits} #geq 20");
        text.DrawLatex(0.10, 0.855, Form("|y| < 0.5, 1.00 < M_{KK} < 1.04 GeV/c^{2}, %s", selections[k]));
        text.DrawLatex(0.10, 0.815, "Fit: Gaussian, binned likelihood; dashed lines: |v_{z} + 5| = 45 cm");
        // Fit results, inside the frame.
        text.SetTextSize(0.03);
        text.DrawLatex(0.13, 0.70, Form("#mu = %.1f #pm %.1f cm, #sigma = %.1f #pm %.1f cm", mu, muErr, sigma, sigmaErr));
        text.DrawLatex(0.13, 0.66, Form("rms = %.1f cm", h->GetRMS()));
        text.DrawLatex(0.13, 0.62, Form("f(|v_{z}+5| #leq 45): fit %.3f, counted %.3f", inWindow, inWindowCount));
    }
    c->Print("phi_vz.pdf");
}
