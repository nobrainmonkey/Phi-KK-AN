// Run from data_analysis/incoherent_bbc_veto_study/:   root -l -b -q bbc_rho_background.C
//
// BBC veto study, part 4: what is the remnant background under incoherent rho0 -> pi+ pi-?
//
// The Soding fits of bbc_rho_fit.C assign 35-39% of the ULS - LS count of incoherent rho to the
// remnant background f_p, against 5% for coherent rho. This macro looks at that background
// without a fit.
//
// The main handle is the like-sign (LS) pairs. An event with only pi+ pi- cannot give an LS
// pair, so LS pairs mark events with more charged particles than the two tracks that were
// reconstructed. If four charged pions are produced and two are found, unlike-sign pairs are
// twice as likely as like-sign ones (4 ULS and 2 LS combinations), so after ULS - LS a
// background equal to the LS count is left.
//
// What is made (text in output_rho_background/bbc_rho_background.txt, plots next to it):
//   1. mass spectra ULS, LS, ULS - LS, coherent and incoherent     -> rho_background_mass
//   2. LS / ULS in the rho window, and the low-mass plateau, against pair pT
//                                                                  -> rho_background_vs_pt
//   3. the same numbers with extra cuts (TOF, PID, global tracks, BBC): which cut removes it?
//   4. how the LS pairs (the background proxy) and the ULS - LS pairs pass the two BBC vetoes,
//      and whether the LS events fire both BBC sides together (as a hadronic collision would)
//
// Selection: as bbc_rho.C (2 primary tracks, vertex cuts, |nSigmaPion| < 3, >= 1 TOF-matched
// track, |pair y| < 0.5), no BBC veto, no mass cut. The tuple holds 0.50 < M_pipi < 1.04 GeV/c^2.
// Mass ranges:  window 0.60-0.95 (as bbc_rho.C),  peak 0.70-0.85,  low 0.50-0.60,  high 1.00-1.04
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

void bbc_rho_background(TString input_file = "../../data/rho_pipi_mudst.root")
{
    gStyle->SetOptStat(0);
    TString outDir = "output_rho_background/";
    gSystem->mkdir(outDir, true);

    // ---------------------------------------------------------------------------------
    // Cuts and bins
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm
    const double nSigmaPionMax = 3;
    const double pairYMax = 0.5;

    // mass ranges [GeV/c^2]: 0 window, 1 peak, 2 low, 3 high
    const int nRanges = 4;
    double rangeLow[nRanges] = {0.60, 0.70, 0.50, 1.00};
    double rangeHigh[nRanges] = {0.95, 0.85, 0.60, 1.04};

    const int nPt = 8;
    double ptEdges[nPt + 1] = {0, 0.05, 0.1, 0.2, 0.3, 0.425, 0.6, 0.75, 0.9};
    // regions: 0 coherent (pT < 0.1), 1 incoherent (0.3 < pT < 0.9)
    const char *regionName[2] = {"coherent, pT < 0.1", "incoherent, 0.3 < pT < 0.9"};

    // extra cuts of part 3
    const int nCuts = 8;
    const char *cutName[nCuts] = {"none", "both tracks TOF matched", "no TOF hit beyond the tracks", "exactly 2 global tracks", "|nSigmaPion| < 1.5",
                                  "chi2_ee > 9 (not electrons)", "chi2_KK > 9 (not kaons)", "BBC: neither side fired"};
    const char *patternName[4] = {"neither", "East only", "West only", "both"};

    // ---------------------------------------------------------------------------------
    // Counters: [sign: 0 uls, 1 ls] ...
    // ---------------------------------------------------------------------------------
    static double countPt[2][nPt][nRanges];
    static double countCut[2][2][nCuts][nRanges]; // [sign][region][cut][mass range]
    static double countBbc[2][2][4];              // [sign][region][BBC pattern], mass window
    TH1D *hMass[2][2];                            // [sign][region]
    for (int sign = 0; sign < 2; sign++)
        for (int r = 0; r < 2; r++)
        {
            hMass[sign][r] = new TH1D(Form("hMass_%d_%d", sign, r), ";M_{#pi#pi} [GeV/c^{2}];pairs / 10 MeV/c^{2}", 54, 0.50, 1.04);
            hMass[sign][r]->Sumw2();
        }

    TFile *file = TFile::Open(input_file, "READ");
    const char *signName[2] = {"uls", "ls"};
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign];
        TTree *tree = (TTree *)file->Get(p + "_data");

        Double_t mass, pairPt, pairY, vx, vy, vz, nSigmaPion1, nSigmaPion2, chi2EE, chi2KK;
        Int_t nTofMatched;
        UInt_t nPrimary, nGlobal;
        UShort_t bbcEast, bbcWest, tofMult;
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_pt", &pairPt);
        tree->SetBranchAddress(p + "_phi_rapidity", &pairY);
        tree->SetBranchAddress(p + "_phi_x2ee", &chi2EE);
        tree->SetBranchAddress(p + "_phi_x2kk", &chi2KK);
        tree->SetBranchAddress(p + "_pair_event_vx", &vx);
        tree->SetBranchAddress(p + "_pair_event_vy", &vy);
        tree->SetBranchAddress(p + "_pair_event_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_nsigma_pion", &nSigmaPion1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_pion", &nSigmaPion2);
        tree->SetBranchAddress(p + "_pair_n_tof_matched", &nTofMatched);
        tree->SetBranchAddress(p + "_pair_TofMult", &tofMult);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_event_n_global_tracks", &nGlobal);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);

        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);

            // selection, as bbc_rho.C without the mass window
            if (nPrimary != 2) continue;
            if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
            if (std::hypot(vx, vy) > vrMax) continue;
            if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue;
            if (nTofMatched < 1) continue;
            if (std::abs(pairY) >= pairYMax) continue;

            // which mass ranges the pair is in
            bool inRange[nRanges];
            for (int m = 0; m < nRanges; m++) inRange[m] = mass > rangeLow[m] && mass < rangeHigh[m];

            // against pT
            for (int b = 0; b < nPt; b++)
                if (pairPt >= ptEdges[b] && pairPt < ptEdges[b + 1])
                    for (int m = 0; m < nRanges; m++)
                        if (inRange[m]) countPt[sign][b][m] += 1;

            // region
            int region = -1;
            if (pairPt < 0.1) region = 0;
            if (pairPt > 0.3 && pairPt < 0.9) region = 1;
            if (region < 0) continue;
            hMass[sign][region]->Fill(mass);

            // extra cuts
            bool passCut[nCuts];
            passCut[0] = true;
            passCut[1] = nTofMatched == 2;
            passCut[2] = tofMult == nTofMatched; // every TOF hit of the event belongs to one of the two tracks
            passCut[3] = nGlobal == 2;
            passCut[4] = std::abs(nSigmaPion1) < 1.5 && std::abs(nSigmaPion2) < 1.5;
            passCut[5] = chi2EE > 9;
            passCut[6] = chi2KK > 9;
            passCut[7] = bbcEast == 0 && bbcWest == 0;
            for (int k = 0; k < nCuts; k++)
                if (passCut[k])
                    for (int m = 0; m < nRanges; m++)
                        if (inRange[m]) countCut[sign][region][k][m] += 1;

            // BBC pattern, pairs in the mass window
            int pattern = 0;
            if (bbcEast != 0 && bbcWest == 0) pattern = 1;
            if (bbcEast == 0 && bbcWest != 0) pattern = 2;
            if (bbcEast != 0 && bbcWest != 0) pattern = 3;
            if (inRange[0]) countBbc[sign][region][pattern] += 1;
        }
    }

    FILE *out = fopen(outDir + "bbc_rho_background.txt", "w");
    fprintf(out, "# Remnant background under rho0 -> pi pi: like-sign pairs and mass shape. No BBC veto.\n");
    fprintf(out, "# mass ranges [GeV/c^2]: window 0.60-0.95, peak 0.70-0.85, low 0.50-0.60, high 1.00-1.04\n");
    fprintf(out, "# LS/ULS in the window; low/peak and high/peak are ratios of ULS - LS counts\n");

    // ---------------------------------------------------------------------------------
    // 2. against pair pT
    // ---------------------------------------------------------------------------------
    TGraphErrors *gLsFraction = new TGraphErrors(), *gLowRatio = new TGraphErrors();
    fprintf(out, "\n2. against pair pT\n%-15s %8s %8s | %-16s %-9s %-9s | %s\n", "pT [GeV/c]", "ULS", "LS", "LS / ULS", "low/peak", "high/peak", "LS / (ULS - LS)");
    for (int b = 0; b < nPt; b++)
    {
        double uls = countPt[0][b][0], ls = countPt[1][b][0];
        double lsFraction = ls / uls;
        double lsFractionErr = std::sqrt(lsFraction * (1 - lsFraction) / uls);
        double peak = countPt[0][b][1] - countPt[1][b][1];
        double low = countPt[0][b][2] - countPt[1][b][2];
        double high = countPt[0][b][3] - countPt[1][b][3];
        double lowErr = std::sqrt(countPt[0][b][2] + countPt[1][b][2]) / peak; // the error of the peak count is small beside it
        double centre = 0.5 * (ptEdges[b] + ptEdges[b + 1]), halfWidth = 0.5 * (ptEdges[b + 1] - ptEdges[b]);
        gLsFraction->SetPoint(b, centre, lsFraction);
        gLsFraction->SetPointError(b, halfWidth, lsFractionErr);
        gLowRatio->SetPoint(b, centre, low / peak);
        gLowRatio->SetPointError(b, halfWidth, lowErr);
        fprintf(out, "%5.3f - %5.3f   %8.0f %8.0f | %.4f +- %.4f %9.3f %9.3f | %.3f\n", ptEdges[b], ptEdges[b + 1], uls, ls, lsFraction, lsFractionErr, low / peak, high / peak,
                ls / (uls - ls));
    }
    fprintf(out, "LS / (ULS - LS) is the background share expected after the subtraction if the extra-particle events give ULS : LS = 2 : 1.\n");
    fprintf(out, "For comparison, the Soding fits of bbc_rho_fit.C give a remnant share of 5%% (coherent) and 35-39%% (incoherent) over 0.6 < M < 1.2.\n");

    // ---------------------------------------------------------------------------------
    // 3. with extra cuts
    // ---------------------------------------------------------------------------------
    for (int r = 0; r < 2; r++)
    {
        fprintf(out, "\n3. %s, with one extra cut\n%-30s %10s %7s | %-8s %-9s %-9s\n", regionName[r], "extra cut", "ULS - LS", "kept", "LS / ULS", "low/peak", "high/peak");
        double signalAll = countCut[0][r][0][0] - countCut[1][r][0][0];
        for (int k = 0; k < nCuts; k++)
        {
            double uls = countCut[0][r][k][0], ls = countCut[1][r][k][0];
            double peak = countCut[0][r][k][1] - countCut[1][r][k][1];
            double low = countCut[0][r][k][2] - countCut[1][r][k][2];
            double high = countCut[0][r][k][3] - countCut[1][r][k][3];
            fprintf(out, "%-30s %10.0f %7.3f | %8.3f %9.3f %9.3f\n", cutName[k], uls - ls, (uls - ls) / signalAll, ls / uls, low / peak, high / peak);
        }
    }

    // ---------------------------------------------------------------------------------
    // 4. LS pairs (background proxy) and ULS - LS pairs against the two BBC vetoes
    // ---------------------------------------------------------------------------------
    fprintf(out, "\n4. fraction passing the BBC vetoes, pairs in the mass window\n%-28s %-12s | %-18s %-18s\n", "region", "pairs", "pass either-side", "pass both-sides");
    for (int r = 0; r < 2; r++)
    {
        for (int kind = 0; kind < 2; kind++) // 0: LS pairs, 1: ULS - LS
        {
            double n[4], total = 0;
            for (int k = 0; k < 4; k++)
            {
                n[k] = kind == 0 ? countBbc[1][r][k] : countBbc[0][r][k] - countBbc[1][r][k];
                total += n[k];
            }
            double passEither = n[0] / total, passBoth = (n[0] + n[1] + n[2]) / total;
            // binomial errors; for ULS - LS they are a little too small (the subtraction is ignored)
            fprintf(out, "%-28s %-12s | %.4f +- %.4f   %.4f +- %.4f\n", regionName[r], kind == 0 ? "LS" : "ULS - LS", passEither, std::sqrt(passEither * (1 - passEither) / total),
                    passBoth, std::sqrt(passBoth * (1 - passBoth) / total));
        }
    }
    // Are the LS events nucleus-nucleus (hadronic) collisions? Those send particles to both sides,
    // so both BBC sides would fire together: more often than the product of the two sides.
    fprintf(out, "\n   BBC pattern of the LS pairs in the mass window\n%-28s %8s | %8s %9s %9s %8s | %-10s %-10s %-10s\n", "region", "pairs", "neither", "East only", "West only",
            "both", "P(E fired)", "P(W fired)", "P(E)xP(W)");
    for (int r = 0; r < 2; r++)
    {
        double total = countBbc[1][r][0] + countBbc[1][r][1] + countBbc[1][r][2] + countBbc[1][r][3];
        double pEast = (countBbc[1][r][1] + countBbc[1][r][3]) / total;
        double pWest = (countBbc[1][r][2] + countBbc[1][r][3]) / total;
        double both = countBbc[1][r][3] / total;
        fprintf(out, "%-28s %8.0f | %8.4f %9.4f %9.4f %8.4f | %10.4f %10.4f %10.4f   (both: +- %.4f)\n", regionName[r], total, countBbc[1][r][0] / total, countBbc[1][r][1] / total,
                countBbc[1][r][2] / total, both, pEast, pWest, pEast * pWest, std::sqrt(both * (1 - both) / total));
    }
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Plots
    // ---------------------------------------------------------------------------------
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);

    // mass spectra
    TCanvas *cMass = new TCanvas("cMass", "", 1500, 600);
    cMass->Divide(2, 1);
    for (int r = 0; r < 2; r++)
    {
        cMass->cd(r + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetBottomMargin(0.12);
        TH1D *difference = (TH1D *)hMass[0][r]->Clone(Form("hDifference%d", r));
        difference->Add(hMass[1][r], -1);
        hMass[0][r]->SetLineColor(kBlack);
        hMass[1][r]->SetLineColor(kRed + 1);
        difference->SetLineColor(kAzure + 2);
        difference->SetMarkerColor(kAzure + 2);
        difference->SetMarkerStyle(20);
        difference->SetMarkerSize(0.6);
        hMass[0][r]->SetMinimum(0);
        hMass[0][r]->Draw("HIST");
        hMass[1][r]->Draw("HIST SAME");
        difference->Draw("E1 SAME");
        TLegend *legend = new TLegend(0.66, 0.68, 0.88, 0.86);
        legend->SetBorderSize(0);
        legend->AddEntry(hMass[0][r], "ULS", "l");
        legend->AddEntry(hMass[1][r], "LS", "l");
        legend->AddEntry(difference, "ULS #minus LS", "pe");
        legend->Draw();
        text.DrawLatex(0.13, 0.92, Form("#pi#pi pairs, %s GeV/c, no BBC veto", regionName[r]));
    }
    cMass->Print(outDir + "rho_background_mass.png");
    cMass->Print(outDir + "rho_background_mass.pdf");

    // LS fraction and low-mass plateau against pT
    TCanvas *cPt = new TCanvas("cPt", "", 800, 600);
    cPt->SetLeftMargin(0.13);
    cPt->SetBottomMargin(0.12);
    TH1D *frame = new TH1D("frame", ";pair p_{T} [GeV/c];ratio", 10, 0, 0.9);
    frame->GetYaxis()->SetRangeUser(0, 0.75);
    frame->Draw();
    gLsFraction->SetMarkerStyle(20);
    gLsFraction->SetMarkerColor(kRed + 1);
    gLsFraction->SetLineColor(kRed + 1);
    gLowRatio->SetMarkerStyle(21);
    gLowRatio->SetMarkerColor(kAzure + 2);
    gLowRatio->SetLineColor(kAzure + 2);
    gLowRatio->Draw("P SAME");
    gLsFraction->Draw("P SAME");
    TLegend *legPt = new TLegend(0.16, 0.74, 0.88, 0.88);
    legPt->SetBorderSize(0);
    legPt->AddEntry(gLowRatio, "ULS #minus LS: (0.50 < M < 0.60) / (0.70 < M < 0.85)", "pe");
    legPt->AddEntry(gLsFraction, "LS / ULS, 0.60 < M < 0.95", "pe");
    legPt->Draw();
    text.DrawLatex(0.13, 0.92, "#pi#pi pairs: signs of events with extra particles, against pair p_{T}");
    cPt->Print(outDir + "rho_background_vs_pt.png");
    cPt->Print(outDir + "rho_background_vs_pt.pdf");

    printf("wrote %sbbc_rho_background.txt and the plots\n", outDir.Data());
}
