// Run from results/incoherent/:   root -l -b -q 'step14_pt_shape_rho.C("nominal")'
//
// STEP 14. pT slope of the incoherent rho0 -> pi+ pi- in the same data, in the incoherent pT
// range of the phi. It is only a REFERENCE for step 15 (drawn and quoted there); the pT weight
// of the phi MC is fitted to the phi data.
// (Copy of mc_analysis/step2_incoherent/b_rho_fit.C; the vertex window, vr and the rapidity range
//  of the nominal sample come from cuts.h.)
//
// Reads
//   inputRhoMuDst      trees uls_data, ls_data: rho0 -> pi+ pi- pairs from the MuDst (pion mass hypothesis)
// Writes, in output/<variation>/pt_shape_rho/
//   pt_shape_rho.root
//       rho_b, rho_b_err (TParameter<double>)   slope of the nominal sample [(GeV/c)^-2]
//       rho_pt_y05_tof                          pair pT of the nominal sample, unlike-sign minus like-sign (0 - 1 GeV/c)
//       rho_pt_y1_tof, the unlike-sign and like-sign histograms, the fitted functions
//   pt_shape_rho.pdf/.png   the two samples with the nominal fit
//   pt_shape_rho.txt        the fits in the three ranges
//
//     dN/dpT = A * pT * exp(-b * pT^2)      fitted over 0.30 < pT < 0.90 GeV/c
//                                           (0.30 - 0.70 and 0.40 - 0.90 are printed as a check)
//
// Selection (with the phi vertex window):
//     BBC veto, exactly 2 primary tracks in the event,
//     |vz - cutVzCentre| <= cutVzHalfWidth, vr <= cutVrMax (cuts.h; nominal |vz + 5| <= 45 cm, vr <= 5 cm),
//     nhits >= 20 and |nSigmaPion| < 3 on both tracks, 0.6 < M_pipi < 0.95 GeV/c^2,
//     a TOF match on at least one track (in time: no out-of-time pileup).
// Two samples:  |y| < cutPairYMax (cuts.h; nominal 0.5, the phi rapidity range)  and  |y| < 1.
// The nominal sample keeps the name "y05_tof" for every variation.
// The like-sign pairs are subtracted.
//
// The rho selection itself (pion PID, mass window, nhits, TOF match) and the fit ranges are those
// of the original, not cuts of cuts.h.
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
#include "cuts.h"
#include "inputs.h"

void step14_pt_shape_rho(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pt_shape_rho");

    // ---------------------------------------------------------------------------------
    // Selection
    // ---------------------------------------------------------------------------------
    // The rho sample (kept as in the original, not the phi cuts):
    const double massMin = 0.6, massMax = 0.95; // GeV/c^2
    const double nSigmaPionMax = 3;
    const int nHitsMin = 20;
    // From cuts.h: the vertex window (cutVzCentre, cutVzHalfWidth), cutVrMax, and cutPairYMax
    // for the nominal sample.

    // ---------------------------------------------------------------------------------
    // Pair pT histograms: 2 samples x (unlike-sign, like-sign), 5 MeV/c bins from 0 to 1.0 GeV/c
    // ---------------------------------------------------------------------------------
    const int nSamples = 2;
    const char *ySampleName[nSamples] = {"y05_tof", "y1_tof"}; // (sampleName is taken by cuts.h)
    TString sampleLabel[nSamples] = {Form("|y| < %g, TOF matched", cutPairYMax), "|y| < 1, TOF matched"};
    const int nBins = 200;
    const double ptMax = 1.0;
    const char *signName[2] = {"uls", "ls"};

    gROOT->cd();
    TH1D *pt[nSamples][2];
    for (int s = 0; s < nSamples; s++)
    {
        for (int sign = 0; sign < 2; sign++)
        {
            pt[s][sign] = new TH1D(Form("rho_pt_%s_%s", ySampleName[s], signName[sign]), ";pair p_{T} [GeV/c];pairs / 5 MeV/c", nBins, 0, ptMax);
            pt[s][sign]->Sumw2();
        }
    }

    // ---------------------------------------------------------------------------------
    // Loop over the unlike-sign and the like-sign tree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(inputRhoMuDst);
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

        // Loop over the pairs
        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);
            if (!passBbcVeto(bbcEast != 0, bbcWest != 0)) continue;                                         // BBC veto (cutBbcVeto in cuts.h)
            if (nPrimary != 2) continue;                                                                    // exactly two primary tracks
            if (std::abs(vz - cutVzCentre) > cutVzHalfWidth) continue;                                      // vertex z
            if (std::hypot(vx, vy) > cutVrMax) continue;                                                    // vertex r
            if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;                                           // track quality
            if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue; // pions
            if (mass <= massMin || mass >= massMax) continue;                                               // rho mass
            if (nTofMatched < 1) continue;                                                                  // in time
            if (std::abs(pairY) < cutPairYMax) pt[0][sign]->Fill(pairPt);
            if (std::abs(pairY) < 1.0) pt[1][sign]->Fill(pairPt);
        }
    }

    // ---------------------------------------------------------------------------------
    // Signal: unlike-sign minus like-sign
    // ---------------------------------------------------------------------------------
    TH1D *signal[nSamples];
    for (int s = 0; s < nSamples; s++)
    {
        signal[s] = (TH1D *)pt[s][0]->Clone(Form("rho_pt_%s", ySampleName[s]));
        signal[s]->Add(pt[s][1], -1);
    }

    // ---------------------------------------------------------------------------------
    // Fit: A * pT * exp(-b * pT^2) in three ranges, the first one is the nominal
    // ---------------------------------------------------------------------------------
    const int nRanges = 3;
    double rLow[nRanges] = {0.30, 0.30, 0.40};
    double rHigh[nRanges] = {0.90, 0.70, 0.90};

    TF1 *nomFit[nSamples];
    double fitB[nSamples], fitBErr[nSamples], fitChi2[nSamples];
    int fitNdf[nSamples];

    // The summary file: every printed line goes there too.
    FILE *summary = fopen(outDir + "pt_shape_rho.txt", "w");
    fprintf(summary, "# %s: pT slope of the incoherent rho0, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "# |vz - (%g)| <= %g cm, vr <= %g cm, nominal sample |y| < %g\n", cutVzCentre, cutVzHalfWidth, cutVrMax, cutPairYMax);

    printf("\nincoherent rho: dN/dpT = A * pT * exp(-b * pT^2)\n");
    fprintf(summary, "incoherent rho: dN/dpT = A * pT * exp(-b * pT^2)\n");
    for (int s = 0; s < nSamples; s++)
    {
        int b1 = signal[s]->FindBin(0.30 + 1e-6), b2 = signal[s]->FindBin(0.90 - 1e-6);
        printf("\n%s: %.0f pairs in 0.30 < pT < 0.90 (ULS - LS)\n", sampleLabel[s].Data(), signal[s]->Integral(b1, b2));
        printf("  %-22s %18s %12s\n", "range [GeV/c]", "b [(GeV/c)^-2]", "chi2/ndf");
        fprintf(summary, "\n%s: %.0f pairs in 0.30 < pT < 0.90 (ULS - LS)\n", sampleLabel[s].Data(), signal[s]->Integral(b1, b2));
        fprintf(summary, "  %-22s %18s %12s\n", "range [GeV/c]", "b [(GeV/c)^-2]", "chi2/ndf");

        for (int r = 0; r < nRanges; r++)
        {
            TF1 *fn = new TF1(Form("inc_fit_%s_%d", ySampleName[s], r), "[0]*x*exp(-[1]*x*x)", 0.2, 1.0);
            fn->SetParameters(signal[s]->GetBinContent(b1) / 0.3, 4.5);
            signal[s]->Fit(fn, "Q0", "", rLow[r], rHigh[r]);
            printf("  %.2f - %.2f %s  %7.3f +- %5.3f   %8.1f/%d\n", rLow[r], rHigh[r], r == 0 ? "(nominal)" : "         ", fn->GetParameter(1),
                   fn->GetParError(1), fn->GetChisquare(), fn->GetNDF());
            fprintf(summary, "  %.2f - %.2f %s  %7.3f +- %5.3f   %8.1f/%d\n", rLow[r], rHigh[r], r == 0 ? "(nominal)" : "         ", fn->GetParameter(1),
                    fn->GetParError(1), fn->GetChisquare(), fn->GetNDF());
            if (r == 0)
            {
                nomFit[s] = fn;
                fitB[s] = fn->GetParameter(1);
                fitBErr[s] = fn->GetParError(1);
                fitChi2[s] = fn->GetChisquare();
                fitNdf[s] = fn->GetNDF();
            }
        }
    }
    fprintf(summary, "\nsaved (nominal sample, nominal range): rho_b = %.10f +- %.10f (GeV/c)^-2\n", fitB[0], fitBErr[0]);
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Plot: the two samples with the nominal fit, linear (top) and logarithmic (bottom)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1100, 900);
    canvas->Divide(2, 2);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.044);
    for (int s = 0; s < nSamples; s++)
    {
        for (int row = 0; row < 2; row++)
        {
            canvas->cd(row * 2 + s + 1);
            gPad->SetLeftMargin(0.14);
            if (row == 1) gPad->SetLogy();
            TH1D *draw = (TH1D *)signal[s]->Clone(Form("draw_%s_%d", ySampleName[s], row));
            draw->SetTitle(Form("Incoherent #rho (%s);pair p_{T} [GeV/c];pairs / 5 MeV/c", sampleLabel[s].Data()));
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

            if (row == 0)
            {
                text.DrawLatex(0.42, 0.82, Form("b = %.2f #pm %.2f (GeV/c)^{-2}", fitB[s], fitBErr[s]));
                text.DrawLatex(0.42, 0.75, Form("#chi^{2}/ndf = %.1f / %d", fitChi2[s], fitNdf[s]));
            }
        }
    }
    canvas->Print(outDir + "pt_shape_rho.pdf");
    canvas->Print(outDir + "pt_shape_rho.png");

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(outDir + "pt_shape_rho.root", "RECREATE");
    for (int s = 0; s < nSamples; s++)
    {
        pt[s][0]->Write();
        pt[s][1]->Write();
        signal[s]->Write();
        nomFit[s]->Write(Form("incoherent_fit_%s", ySampleName[s]));
    }
    // Slope of the nominal sample (|y| < cutPairYMax, TOF matched), nominal range: the reference of step 15.
    TParameter<double> rhoB("rho_b", fitB[0]);
    TParameter<double> rhoBErr("rho_b_err", fitBErr[0]);
    rhoB.Write();
    rhoBErr.Write();
    out->Close();
}
