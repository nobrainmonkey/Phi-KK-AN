// Run from mc_analysis/step2_incoherent/:
//     root -l -b -q b_rho_fit.C
// -> b_rho_fit.pdf/.png/.root
//
// Mirror of step1_coherent/b_rho_fit.C for the incoherent pT range (0.30 < pT < 0.90 GeV/c).
// Fits dN/dpT = A * pT * exp(-b * pT^2) to TOF-matched rho0 -> pi+pi- in ../../data/rho_pipi_mudst.root
// (|y| < 0.5 nominal, |y| < 1 check, ULS - LS) over 0.30 - 0.90 GeV/c (plus two sub-ranges as a check).
// Saves rho_b and rho_pt_y05_tof (up to 1.0 GeV/c) for b_pt_weight_scan.C.

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TString.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

void b_rho_fit()
{
    const double massMin = 0.6, massMax = 0.95;   // GeV/c^2
    const double nSigmaPionMax = 3;
    const int nHitsMin = 20;
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm

    const int nSamples = 2;
    const char *sampleName[nSamples]  = {"y05_tof", "y1_tof"};
    const char *sampleLabel[nSamples] = {"|y| < 0.5, TOF matched", "|y| < 1, TOF matched"};
    const int nBins = 200; // 5 MeV/c bins from 0 to 1.0 GeV/c
    const double ptMax = 1.0;
    const char *signName[2] = {"uls", "ls"};

    gROOT->cd();
    TH1D *pt[nSamples][2];
    for (int s = 0; s < nSamples; s++) {
        for (int sign = 0; sign < 2; sign++) {
            pt[s][sign] = new TH1D(Form("rho_pt_%s_%s", sampleName[s], signName[sign]),
                                   ";pair p_{T} [GeV/c];pairs / 5 MeV/c", nBins, 0, ptMax);
            pt[s][sign]->Sumw2();
        }
    }

    TFile *file = TFile::Open("../../data/rho_pipi_mudst.root");
    for (int sign = 0; sign < 2; sign++) {
        TString p = signName[sign];
        TTree *tree = (TTree *)file->Get(p + "_data");

        Double_t pairPt, pairY, mass, vx, vy, vz, nSigmaPion1, nSigmaPion2;
        UShort_t bbcEast, bbcWest, nHits1, nHits2;
        UInt_t nPrimary;
        Int_t nTofMatched;
        tree->SetBranchStatus("*", 0);
        for (const char *suf : {"_phi_pt", "_phi_rapidity", "_phi_mass", "_phi_vx", "_phi_vy", "_phi_vz",
                                "_kaon1_nsigma_pion", "_kaon2_nsigma_pion", "_kaon1_nhits", "_kaon2_nhits",
                                "_pair_BBC_Veto_East", "_pair_BBC_Veto_West", "_pair_event_n_primary_tracks",
                                "_pair_n_tof_matched"})
            tree->SetBranchStatus(p + suf, 1);

        tree->SetBranchAddress(p + "_phi_pt", &pairPt);
        tree->SetBranchAddress(p + "_phi_rapidity", &pairY);
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_vx", &vx);
        tree->SetBranchAddress(p + "_phi_vy", &vy);
        tree->SetBranchAddress(p + "_phi_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_nsigma_pion", &nSigmaPion1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_pion", &nSigmaPion2);
        tree->SetBranchAddress(p + "_kaon1_nhits", &nHits1);
        tree->SetBranchAddress(p + "_kaon2_nhits", &nHits2);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_n_tof_matched", &nTofMatched);

        for (Long64_t i = 0; i < tree->GetEntries(); i++) {
            tree->GetEntry(i);
            if (bbcEast != 0 || bbcWest != 0) continue;
            if (nPrimary != 2) continue;
            if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
            if (std::hypot(vx, vy) > vrMax) continue;
            if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
            if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue;
            if (mass <= massMin || mass >= massMax) continue;
            if (nTofMatched < 1) continue;
            if (std::abs(pairY) < 0.5) pt[0][sign]->Fill(pairPt);
            if (std::abs(pairY) < 1.0) pt[1][sign]->Fill(pairPt);
        }
    }

    TH1D *signal[nSamples];
    for (int s = 0; s < nSamples; s++) {
        signal[s] = (TH1D *)pt[s][0]->Clone(Form("rho_pt_%s", sampleName[s]));
        signal[s]->Add(pt[s][1], -1);
    }

    const int nRanges = 3;
    double rLow[nRanges]  = {0.30, 0.30, 0.40};
    double rHigh[nRanges] = {0.90, 0.70, 0.90};

    TF1 *nomFit[nSamples];
    double fitB[nSamples], fitBErr[nSamples], fitChi2[nSamples];
    int fitNdf[nSamples];

    printf("\nincoherent rho: dN/dpT = A * pT * exp(-b * pT^2)\n");
    for (int s = 0; s < nSamples; s++) {
        int b1 = signal[s]->FindBin(0.30 + 1e-6), b2 = signal[s]->FindBin(0.90 - 1e-6);
        printf("\n%s: %.0f pairs in 0.30 < pT < 0.90 (ULS - LS)\n", sampleLabel[s], signal[s]->Integral(b1, b2));
        printf("  %-22s %18s %12s\n", "range [GeV/c]", "b [(GeV/c)^-2]", "chi2/ndf");

        for (int r = 0; r < nRanges; r++) {
            TF1 *fn = new TF1(Form("inc_fit_%s_%d", sampleName[s], r), "[0]*x*exp(-[1]*x*x)", 0.2, 1.0);
            fn->SetParameters(signal[s]->GetBinContent(b1) / 0.3, 4.5);
            signal[s]->Fit(fn, "Q0", "", rLow[r], rHigh[r]);
            printf("  %.2f - %.2f %s  %7.3f +- %5.3f   %8.1f/%d\n",
                   rLow[r], rHigh[r], r == 0 ? "(nominal)" : "         ",
                   fn->GetParameter(1), fn->GetParError(1), fn->GetChisquare(), fn->GetNDF());
            if (r == 0) {
                nomFit[s]  = fn;
                fitB[s]    = fn->GetParameter(1);
                fitBErr[s] = fn->GetParError(1);
                fitChi2[s] = fn->GetChisquare();
                fitNdf[s]  = fn->GetNDF();
            }
        }
    }

    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1100, 900);
    canvas->Divide(2, 2);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.044);
    for (int s = 0; s < nSamples; s++) {
        for (int row = 0; row < 2; row++) {
            canvas->cd(row * 2 + s + 1);
            gPad->SetLeftMargin(0.14);
            if (row == 1) gPad->SetLogy();
            TH1D *draw = (TH1D *)signal[s]->Clone(Form("draw_%s_%d", sampleName[s], row));
            draw->SetTitle(Form("Incoherent #rho (%s);pair p_{T} [GeV/c];pairs / 5 MeV/c", sampleLabel[s]));
            draw->SetMarkerStyle(20);
            draw->SetMarkerSize(0.5);
            draw->SetLineColor(kBlack);
            draw->GetXaxis()->SetRangeUser(0.25, 0.95);
            if (row == 0) draw->SetMinimum(0);
            else draw->SetMinimum(0.5);
            draw->Draw("E");

            nomFit[s]->SetLineColor(kRed + 1);
            nomFit[s]->SetLineWidth(2);
            nomFit[s]->SetRange(0.30, 0.90);
            nomFit[s]->Draw("SAME");

            if (row == 0) {
                text.DrawLatex(0.42, 0.82, Form("b = %.2f #pm %.2f (GeV/c)^{-2}", fitB[s], fitBErr[s]));
                text.DrawLatex(0.42, 0.75, Form("#chi^{2}/ndf = %.1f / %d", fitChi2[s], fitNdf[s]));
            }
        }
    }
    canvas->Print("b_rho_fit.pdf");
    canvas->Print("b_rho_fit.png");

    TFile *out = new TFile("b_rho_fit.root", "RECREATE");
    for (int s = 0; s < nSamples; s++) {
        pt[s][0]->Write();
        pt[s][1]->Write();
        signal[s]->Write();
        nomFit[s]->Write(Form("incoherent_fit_%s", sampleName[s]));
    }
    TParameter<double>("rho_b", fitB[0]).Write();
    out->Close();
}
