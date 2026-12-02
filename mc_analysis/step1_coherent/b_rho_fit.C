// Run from mc_analysis/step1_coherent/:
//     root -l -b -q b_rho_fit.C
// -> b_rho_fit.pdf/.png/.root
//
// Shape of the coherent pair-pT spectrum, measured with coherent rho0 -> pi+ pi- in the same data.
// It is used as the generated pT shape of the phi (b_pt_weight_scan.C).
//
//     dN/dpT = A * pT * exp(-b * pT^2) * [1 - c * exp(-pT^2 / (2 s^2))]
//
//     b   slope of the falling side of the coherent peak
//     c   depth of the suppression at pT = 0: the two nuclei are two sources of the meson, and
//         their amplitudes interfere destructively at very low pT
//     s   width of that suppression in pT
//
// The rho has far more pairs than the phi, a pair-pT resolution of a few MeV and an acceptance
// that is flat over the coherent peak, so its reconstructed pT spectrum is fitted directly.
//
// Data: ../../data/rho_pipi_mudst.root, trees uls_data and ls_data (pion mass hypothesis).
// Selection (as plots/events/pile_up/in_time_fraction.C, with the phi vertex window):
//     BBC veto, exactly 2 primary tracks in the event, |vz + 5| <= 45 cm, vr <= 5 cm,
//     nhits >= 20 and |nSigmaPion| < 3 on both tracks, 0.6 < M_pipi < 0.95 GeV/c^2,
//     a TOF match on at least one track: a TOF hit is in time, so the pair is from the triggered
//     bunch crossing and the sample has no out-of-time pileup.
// Two samples:  |y| < 0.5 (nominal, the phi rapidity range)  and  |y| < 1.
// The like-sign pairs are subtracted.
//
// Fit, two steps:
//   1. incoherent:  C * pT * exp(-bInc * pT^2)  fitted on 0.25 < pT < 0.60 GeV/c
//   2. coherent shape above + the incoherent function, fixed, fitted from 0 to 0.10 GeV/c.
//      The shape is valid for the coherent peak only: above about 0.10 GeV/c the spectrum has
//      diffractive structure that it does not describe. Two other ranges are printed as a check.
//
// Saved for the phi pT weight (nominal sample): rho_b, rho_c, rho_s, and the histogram rho_pt_y05_tof.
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
    // ---------------------------------------------------------------------------------
    // Selection
    // ---------------------------------------------------------------------------------
    const double massMin = 0.6, massMax = 0.95;   // GeV/c^2
    const double nSigmaPionMax = 3;
    const int nHitsMin = 20;
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm

    // ---------------------------------------------------------------------------------
    // Pair pT histograms: 2 samples x (unlike-sign, like-sign), 2.5 MeV/c bins up to 0.6 GeV/c
    // ---------------------------------------------------------------------------------
    const int nSamples = 2;
    const char *sampleName[nSamples] = {"y05_tof", "y1_tof"};
    const char *sampleLabel[nSamples] = {"|y| < 0.5, TOF matched", "|y| < 1, TOF matched"};
    const int nBins = 240;
    const double ptMax = 0.6;
    const char *signName[2] = {"uls", "ls"};
    gROOT->cd();
    TH1D *pt[nSamples][2];
    for (int s = 0; s < nSamples; s++)
    {
        for (int sign = 0; sign < 2; sign++)
        {
            pt[s][sign] = new TH1D(Form("rho_pt_%s_%s", sampleName[s], signName[sign]), ";pair p_{T} [GeV/c];pairs / 2.5 MeV/c", nBins, 0, ptMax);
            pt[s][sign]->Sumw2();
        }
    }

    // ---------------------------------------------------------------------------------
    // Loop over the unlike-sign and the like-sign tree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../../data/rho_pipi_mudst.root");
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign]; // branch prefix
        TTree *tree = (TTree *)file->Get(p + "_data");

        Double_t pairPt, pairY, mass, vx, vy, vz, nSigmaPion1, nSigmaPion2;
        UShort_t bbcEast, bbcWest, nHits1, nHits2;
        UInt_t nPrimary;
        Int_t nTofMatched;
        tree->SetBranchStatus("*", 0); // read only the branches used below
        tree->SetBranchStatus(p + "_phi_pt", 1);
        tree->SetBranchStatus(p + "_phi_rapidity", 1);
        tree->SetBranchStatus(p + "_phi_mass", 1);
        tree->SetBranchStatus(p + "_phi_vx", 1);
        tree->SetBranchStatus(p + "_phi_vy", 1);
        tree->SetBranchStatus(p + "_phi_vz", 1);
        tree->SetBranchStatus(p + "_kaon1_nsigma_pion", 1);
        tree->SetBranchStatus(p + "_kaon2_nsigma_pion", 1);
        tree->SetBranchStatus(p + "_kaon1_nhits", 1);
        tree->SetBranchStatus(p + "_kaon2_nhits", 1);
        tree->SetBranchStatus(p + "_pair_BBC_Veto_East", 1);
        tree->SetBranchStatus(p + "_pair_BBC_Veto_West", 1);
        tree->SetBranchStatus(p + "_pair_event_n_primary_tracks", 1);
        tree->SetBranchStatus(p + "_pair_n_tof_matched", 1);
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

        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);
            bool passBbc = bbcEast == 0 && bbcWest == 0;
            bool passNPrim = nPrimary == 2;
            bool passVz = std::abs(vz - vzCentre) <= vzHalfWidth;
            bool passVr = std::hypot(vx, vy) <= vrMax;
            bool passPion = std::abs(nSigmaPion1) < nSigmaPionMax && std::abs(nSigmaPion2) < nSigmaPionMax;
            bool passHits = nHits1 >= nHitsMin && nHits2 >= nHitsMin;
            bool passMass = mass > massMin && mass < massMax;
            bool passTof = nTofMatched >= 1; // at least one track matched to a TOF hit: in time
            if (!passBbc || !passNPrim || !passVz || !passVr || !passPion || !passHits || !passMass || !passTof) continue;

            bool inY05 = std::abs(pairY) < 0.5;
            bool inY1 = std::abs(pairY) < 1.0;
            if (inY05) pt[0][sign]->Fill(pairPt);
            if (inY1) pt[1][sign]->Fill(pairPt);
        }
    }

    // Unlike-sign minus like-sign.
    TH1D *signal[nSamples];
    for (int s = 0; s < nSamples; s++)
    {
        signal[s] = (TH1D *)pt[s][0]->Clone(Form("rho_pt_%s", sampleName[s]));
        signal[s]->Add(pt[s][1], -1);
    }

    // ---------------------------------------------------------------------------------
    // Fits
    // ---------------------------------------------------------------------------------
    const double incLow = 0.25, incHigh = 0.60;     // incoherent fit range [GeV/c]
    const int nRanges = 3;
    double rangeHigh[nRanges] = {0.10, 0.08, 0.12}; // coherent fit from 0 to this; the first one is the nominal

    TF1 *incoherentFit[nSamples], *shapeFit[nSamples];
    double fitB[nSamples], fitC[nSamples], fitS[nSamples], fitChi2[nSamples];
    int fitNdf[nSamples];

    printf("\ncoherent rho: dN/dpT = A pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))] + incoherent (fixed from %.2f < pT < %.2f)\n", incLow,
           incHigh);
    for (int s = 0; s < nSamples; s++)
    {
        // Step 1: incoherent.
        incoherentFit[s] = new TF1(Form("incoherent_%s", sampleName[s]), "[0]*x*exp(-[1]*x*x)", 0, ptMax);
        incoherentFit[s]->SetParameters(signal[s]->GetBinContent(signal[s]->FindBin(0.3)) / 0.3, 8);
        signal[s]->Fit(incoherentFit[s], "Q0", "", incLow, incHigh);

        // Pairs below 0.1 GeV/c, and the incoherent share of them.
        int lastBin = signal[s]->FindBin(0.1 - 1e-6);
        double pairsBelow = signal[s]->Integral(1, lastBin);
        double incFraction = incoherentFit[s]->Integral(0, 0.1) / signal[s]->GetBinWidth(1) / pairsBelow;

        printf("\n%s: %.0f pairs at pT < 0.1 (ULS - LS), incoherent b = %.1f, incoherent share of pT < 0.1: %.3f\n", sampleLabel[s], pairsBelow,
               incoherentFit[s]->GetParameter(1), incFraction);
        printf("  %-22s %16s %16s %16s %12s\n", "range [GeV/c]", "b [(GeV/c)^-2]", "c", "s [MeV/c]", "chi2/ndf");

        // Step 2: coherent shape + fixed incoherent, for every range.
        for (int r = 0; r < nRanges; r++)
        {
            // [0] A, [1] b, [2] c, [3] s, [4] and [5] incoherent (fixed)
            TF1 *total = new TF1(Form("shape_%s_%d", sampleName[s], r),
                                 "[0]*x*exp(-[1]*x*x)*(1-[2]*exp(-x*x/(2*[3]*[3]))) + [4]*x*exp(-[5]*x*x)", 0, ptMax);
            total->SetParameters(2 * signal[s]->GetMaximum() / 0.04, 400, 0.9, 0.02, incoherentFit[s]->GetParameter(0),
                                 incoherentFit[s]->GetParameter(1));
            total->SetParLimits(2, 0, 1);
            total->SetParLimits(3, 0.005, 0.08);
            total->FixParameter(4, incoherentFit[s]->GetParameter(0));
            total->FixParameter(5, incoherentFit[s]->GetParameter(1));
            signal[s]->Fit(total, "Q0", "", 0, rangeHigh[r]);
            printf("  0.00 - %.2f %s  %6.1f +- %4.1f   %6.3f +- %5.3f   %6.2f +- %4.2f %8.1f/%d\n", rangeHigh[r], r == 0 ? "(nominal)" : "         ",
                   total->GetParameter(1), total->GetParError(1), total->GetParameter(2), total->GetParError(2), 1000 * total->GetParameter(3),
                   1000 * total->GetParError(3), total->GetChisquare(), total->GetNDF());
            if (r == 0)
            {
                shapeFit[s] = total;
                fitB[s] = total->GetParameter(1);
                fitC[s] = total->GetParameter(2);
                fitS[s] = total->GetParameter(3);
                fitChi2[s] = total->GetChisquare();
                fitNdf[s] = total->GetNDF();
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Plot: the two samples with the nominal fit, linear (top) and logarithmic (bottom)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1100, 900);
    canvas->Divide(2, 2);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.045);
    for (int s = 0; s < nSamples; s++)
    {
        for (int row = 0; row < 2; row++)
        {
            canvas->cd(row * 2 + s + 1);
            gPad->SetLeftMargin(0.14);
            if (row == 1) gPad->SetLogy();
            TH1D *draw = (TH1D *)signal[s]->Clone(Form("draw_%s_%d", sampleName[s], row));
            draw->SetTitle("");
            draw->SetMarkerStyle(20);
            draw->SetMarkerSize(0.4);
            draw->SetLineColor(kBlack);
            draw->GetXaxis()->SetRangeUser(0, row == 0 ? 0.2 : 0.6);
            if (row == 0) draw->SetMinimum(0);
            else draw->SetMinimum(0.5);
            draw->Draw("E");
            // the fitted function inside the fit range (solid) and beyond it (dashed)
            TF1 *extended = (TF1 *)shapeFit[s]->Clone(Form("extended_%s_%d", sampleName[s], row));
            extended->SetRange(0, row == 0 ? 0.2 : 0.6);
            extended->SetLineColor(kRed);
            extended->SetLineStyle(2);
            extended->SetNpx(1000);
            extended->Draw("SAME");
            TF1 *inRange = (TF1 *)shapeFit[s]->Clone(Form("in_range_%s_%d", sampleName[s], row));
            inRange->SetRange(0, rangeHigh[0]);
            inRange->SetLineColor(kRed);
            inRange->SetLineWidth(3);
            inRange->SetNpx(1000);
            inRange->Draw("SAME");
            incoherentFit[s]->SetLineColor(kBlue);
            incoherentFit[s]->SetLineStyle(3);
            incoherentFit[s]->SetNpx(1000);
            incoherentFit[s]->Draw("SAME");
            text.DrawLatex(0.14, 0.92, Form("coherent #rho^{0}, %s", sampleLabel[s]));
            if (row == 0)
            {
                text.DrawLatex(0.45, 0.82, Form("fit 0 - %.2f GeV/c", rangeHigh[0]));
                text.DrawLatex(0.45, 0.76, Form("b = %.0f #pm %.0f (GeV/c)^{-2}", fitB[s], shapeFit[s]->GetParError(1)));
                text.DrawLatex(0.45, 0.70, Form("c = %.3f #pm %.3f", fitC[s], shapeFit[s]->GetParError(2)));
                text.DrawLatex(0.45, 0.64, Form("s = %.1f #pm %.1f MeV/c", 1000 * fitS[s], 1000 * shapeFit[s]->GetParError(3)));
                text.DrawLatex(0.45, 0.58, Form("#chi^{2}/ndf = %.0f/%d", fitChi2[s], fitNdf[s]));
            }
        }
    }
    canvas->Print("b_rho_fit.pdf");
    canvas->Print("b_rho_fit.png");

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile("b_rho_fit.root", "RECREATE");
    for (int s = 0; s < nSamples; s++)
    {
        pt[s][0]->Write();
        pt[s][1]->Write();
        signal[s]->Write();
        shapeFit[s]->Write(Form("shape_fit_%s", sampleName[s]));
        incoherentFit[s]->Write();
    }
    // Shape parameters of the nominal sample (|y| < 0.5, TOF matched): for the phi pT weight.
    TParameter<double> rhoB("rho_b", fitB[0]);
    TParameter<double> rhoC("rho_c", fitC[0]);
    TParameter<double> rhoS("rho_s", fitS[0]);
    rhoB.Write();
    rhoC.Write();
    rhoS.Write();
    out->Close();
}
