// Run from plots/events/pile_up:  root -l -b -q rate_dep.C
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>

void rate_dep(TString input_file = "../../../data/rho_pipi_mudst.root")
{
    double massMin = 0.6, massMax = 0.95; // GeV/c^2
    double pairPtMax = 1.;                // GeV/c, coherent rho
    double yMax = 1.0;
    double nSigmaPionMax = 3;
    int nHitsMin = 20;
    double vzMax = 100, vrMax = 5; // cm
    double vzCentre = -5, coreHalfWidth = 20, windowHalfWidth = 50; // cm
    double trackEtaMax = 0.5, trackPtMin = 0.2; // TOF acceptance; GeV/c

    // ZDC coincidence-rate bins directly in [kHz]
    const int nRate = 4;
    double rateEdges[nRate + 1] = {1.5, 2.5, 3.0, 3.5, 4.5};

    TFile *file = TFile::Open(input_file, "READ");
    TTree *tree = (TTree *)file->Get("uls_data");

    Double_t pairPt = 0, pairY = 0, mass = 0, vx = 0, vy = 0, vz = 0, zdcRate = 0;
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
    tree->SetBranchAddress("uls_pair_ZDC_CoincidenceRate", &zdcRate);

    // Book histograms and turn on automatic Poisson error tracking (Sumw2)
    TH1D *tofCore   = new TH1D("tof_core", "", nRate, rateEdges);
    TH1D *noTofCore = new TH1D("notof_core", ";ZDC coincidence rate [kHz];no TOF / TOF", nRate, rateEdges);
    TH1D *tofTail   = new TH1D("tof_tail", "", nRate, rateEdges);
    TH1D *noTofTail = new TH1D("notof_tail", ";ZDC coincidence rate [kHz];no TOF / TOF", nRate, rateEdges);

    tofCore->Sumw2();   noTofCore->Sumw2();
    tofTail->Sumw2();   noTofTail->Sumw2();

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

        bool inCore = std::abs(vz - vzCentre) < coreHalfWidth;
        bool inTail = std::abs(vz - vzCentre) > windowHalfWidth;
        bool tof = nTofMatched >= 1;

        double rate_kHz = zdcRate / 1000.0; // convert Hz to kHz right here
        if (inCore && tof)  tofCore->Fill(rate_kHz);
        if (inCore && !tof) noTofCore->Fill(rate_kHz);
        if (inTail && tof)  tofTail->Fill(rate_kHz);
        if (inTail && !tof) noTofTail->Fill(rate_kHz);
    }

    // Tail / core fraction of each sample (before the in-place divides below). Tail and core
    // are disjoint, so Divide gives independent Poisson errors. TOF: the in-time vz shape;
    // no TOF: in-time shape plus pileup.
    TH1D *tofFrac = (TH1D *)tofTail->Clone("tof_frac");
    TH1D *noTofFrac = (TH1D *)noTofTail->Clone("notof_frac");
    tofFrac->Divide(tofCore);
    noTofFrac->Divide(noTofCore);

    // Divide histograms directly: noTofCore becomes (noTofCore / tofCore) with errors
    noTofCore->Divide(tofCore);
    noTofTail->Divide(tofTail);

    // Fit with a straight line (a + b * R) from 0 to 6 kHz
    TF1 *fitCore = new TF1("fit_core", "pol1", 0, 6);
    TF1 *fitTail = new TF1("fit_tail", "pol1", 0, 6);
    noTofCore->Fit(fitCore, "Q0");
    noTofTail->Fit(fitTail, "Q0");

    printf("core:  a = %.3f +- %.3f, b = %.3f +- %.3f /kHz, chi2/ndf = %.1f/%d\n",
           fitCore->GetParameter(0), fitCore->GetParError(0),
           fitCore->GetParameter(1), fitCore->GetParError(1),
           fitCore->GetChisquare(), fitCore->GetNDF());
    printf("tails: a = %.3f +- %.3f, b = %.3f +- %.3f /kHz, chi2/ndf = %.1f/%d\n",
           fitTail->GetParameter(0), fitTail->GetParError(0),
           fitTail->GetParameter(1), fitTail->GetParError(1),
           fitTail->GetChisquare(), fitTail->GetNDF());

    // Style and Draw
    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("c", "", 800, 650);
    c->SetTopMargin(0.16);

    noTofCore->SetMarkerStyle(20);
    noTofCore->SetMarkerColor(kBlack);
    noTofCore->SetLineColor(kBlack);

    noTofTail->SetMarkerStyle(21);
    noTofTail->SetMarkerColor(kRed + 1);
    noTofTail->SetLineColor(kRed + 1);

    fitCore->SetLineColor(kBlack);
    fitCore->SetLineStyle(2);
    fitTail->SetLineColor(kRed + 1);
    fitTail->SetLineStyle(2);

    // Draw noTofTail first to set up the axes, then overlay everything else
    noTofTail->SetMinimum(0);
    noTofTail->SetMaximum(1.4 * noTofTail->GetMaximum());
    noTofTail->Draw("E1");        // Draws axes + points with error bars
    noTofCore->Draw("E1 SAME");   // Draws core points on the same axes
    fitCore->Draw("SAME");
    fitTail->Draw("SAME");

    TLegend *leg = new TLegend(0.14, 0.62, 0.70, 0.82);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(noTofCore, Form("core |v_{z}+5| < 20 cm: %.2f + %.2f R", fitCore->GetParameter(0), fitCore->GetParameter(1)), "lp");
    leg->AddEntry(noTofTail, Form("tails |v_{z}+5| > 50 cm: %.2f + %.2f R", fitTail->GetParameter(0), fitTail->GetParameter(1)), "lp");
    leg->Draw();

    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.03);
    text.DrawLatex(0.10, 0.93, Form("#rho^{0} #rightarrow #pi^{+}#pi^{-}, p_{T} < %.1f GeV/c, %.2f < M < %.2f GeV/c^{2}, |v_{z}| #leq 100 cm",
                                    pairPtMax, massMin, massMax));
    text.DrawLatex(0.10, 0.885, Form("both tracks |#eta| < %.1f, p_{T} > %.1f GeV/c (TOF acceptance)", trackEtaMax, trackPtMin));

    c->Print("rate_dep.pdf");

    // Tail / core fractions of the two samples versus rate, log y.
    for (int b = 1; b <= nRate; b++)
        printf("%.1f-%.1f kHz: tail/core TOF %.3f +- %.3f, no TOF %.3f +- %.3f\n", rateEdges[b - 1], rateEdges[b],
               tofFrac->GetBinContent(b), tofFrac->GetBinError(b), noTofFrac->GetBinContent(b), noTofFrac->GetBinError(b));
    TCanvas *cFrac = new TCanvas("c_frac", "", 800, 650);
    cFrac->SetTopMargin(0.16);
    cFrac->SetLogy();
    noTofFrac->SetTitle(Form(";ZDC coincidence rate [kHz];pairs |v_{z}+5| > %.0f cm / pairs |v_{z}+5| < %.0f cm",
                             windowHalfWidth, coreHalfWidth));
    noTofFrac->SetMinimum(0.01);
    noTofFrac->SetMaximum(5);
    noTofFrac->SetMarkerStyle(21);
    noTofFrac->SetMarkerColor(kRed + 1);
    noTofFrac->SetLineColor(kRed + 1);
    tofFrac->SetMarkerStyle(20);
    tofFrac->SetMarkerColor(kBlack);
    tofFrac->SetLineColor(kBlack);
    noTofFrac->Draw("E1");
    tofFrac->Draw("E1 SAME");
    TLegend *legFrac = new TLegend(0.60, 0.40, 0.88, 0.55);
    legFrac->SetBorderSize(0);
    legFrac->SetFillStyle(0);
    legFrac->AddEntry(noTofFrac, "no TOF match", "lp");
    legFrac->AddEntry(tofFrac, "TOF-matched", "lp");
    legFrac->Draw();
    text.DrawLatex(0.10, 0.93, Form("#rho^{0} #rightarrow #pi^{+}#pi^{-}, p_{T} < %.1f GeV/c, %.2f < M < %.2f GeV/c^{2}, |v_{z}| #leq 100 cm",
                                    pairPtMax, massMin, massMax));
    text.DrawLatex(0.10, 0.885, Form("both tracks |#eta| < %.1f, p_{T} > %.1f GeV/c (TOF acceptance)", trackEtaMax, trackPtMin));
    cFrac->Print("rate_dep_frac.pdf");
}