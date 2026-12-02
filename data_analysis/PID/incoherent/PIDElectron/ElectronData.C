// Run from data_analysis/PID/incoherent/PIDElectron/ (after the PID chain here and in ../):
//     root -l -b -q ElectronData.C
//
// Question: is the electron rejection needed for a good signal-to-background ratio in the
// incoherent bins, also when the event cut N_prim == 2 is dropped?
//
// Four cases of the incoherent DATA selection:
//     case 0: N_prim == 2,    no electron rejection   (nominal of the note)
//     case 1: N_prim == 2,    electron rejection
//     case 2: no N_prim cut,  no electron rejection
//     case 3: no N_prim cut,  electron rejection
// Electron rejection: chi2_ee >= 10 and chi2_ee >= 2 * chi2_KK (corrected).
// Everything else is the nominal selection of data_analysis/skim_intime.C, and every pair is
// filled with its pileup weight w.
//
// For every case:
//   1. weighted mass spectrum of all pairs, fit with Voigtian + q^a e^{-bq} (as yield_2d.C)
//   2. R = B_win / B_out from the fitted background
//   3. in every pair-pT bin and every rapidity bin:
//          B = R * W_out,   S = W_win - B,   S/B,   S / sigma_S
//      W_win, W_out = sum of w inside / outside the mass window 1.00 - 1.04 GeV/c^2.
//
// Are the removed pairs kaons? Every pair gets the probability to FAIL the electron cuts if
// its two tracks are real kaons of these momenta:
//     pFail = 1 - P_electron(p1, p2) / P_nominal(p1, p2)
// from the two TOF-kaon maps (../plots/donors_per_box.root and plots/donors_per_box.root).
// The sum of pFail is the number of removed pairs expected from kaons alone.
//
// Output: data_mass/  (plots, ElectronData.txt, ElectronData.root)

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TMath.h"
#include "TSystem.h"
#include "TString.h"
#include "Math/MinimizerOptions.h"
#include <cmath>
#include <cstdio>

const double mK = 0.493677;                       // GeV/c^2
const double fitMin = 2 * mK, fitMax = 1.2;       // GeV/c^2
const double windowLow = 1.00, windowHigh = 1.04; // GeV/c^2
const int nMassBins = 140;
const double massBinWidth = (fitMax - fitMin) / nMassBins;

// Signal: Voigtian in pairs per bin. par[0] = yield, par[1] = mass, par[2] = sigma, par[3] = Gamma.
double Signal(double *x, double *par)
{
    return massBinWidth * par[0] * TMath::Voigt(x[0] - par[1], par[2], par[3]);
}
// Background: q^a e^{-bq}, q = M - 2 m_K (nominal shape of yield_2d.C)
double Background(double *x, double *par)
{
    double q = x[0] - 2 * mK;
    return q > 0 ? par[0] * std::pow(q, par[1]) * std::exp(-par[2] * q) : 0;
}
double Total(double *x, double *par) { return Signal(x, par) + Background(x, &par[4]); }

void ElectronData()
{
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    TH1::AddDirectory(false);

    // ---------------------------------------------------------------------------------
    // Cuts: the incoherent selection of skim_intime.C, plus the electron requirements
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsMin = 20;
    const double pairYMax = 0.5;
    const double pairPtMin = 0.3, pairPtMax = 0.9; // GeV/c
    const double chi2KKMax = 10, chi2PiPiMin = 15;
    const double chi2EEMin = 10, chi2EEFactor = 2; // keep if ee >= 10 and ee >= 2 * KK

    const int nCases = 4;
    const char *caseName[nCases] = {"nprim2_noErej", "nprim2_Erej", "anyNprim_noErej", "anyNprim_Erej"};
    const char *caseLabel[nCases] = {"N_{prim} = 2, no electron rejection", "N_{prim} = 2, electron rejection",
                                     "no N_{prim} cut, no electron rejection", "no N_{prim} cut, electron rejection"};

    const int nPtBins = 7;
    double ptEdges[nPtBins + 1] = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
    const int nYBins = 5;
    double yEdges[nYBins + 1] = {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50};

    // ---------------------------------------------------------------------------------
    // Inputs
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open("../../../../data/phi-kk-mudst.root");

    TFile *weightFile = TFile::Open("../../../../plots/events/pile_up/weights/pileup_weight_vz45.root");
    TH1D *wSameHalf = (TH1D *)weightFile->Get("w_same_half");

    TFile *shiftFile = TFile::Open("../../../../plots/track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *shiftHist = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    double shiftPMin = shiftHist->GetBinCenter(1);
    double shiftPMax = shiftHist->GetBinCenter(shiftHist->GetNbinsX());

    // TOF-kaon pass probabilities P(p1, p2): nominal PID, and PID with the electron cuts
    TFile *mapNominalFile = TFile::Open("../plots/donors_per_box.root");
    TH2D *mapNominal = (TH2D *)mapNominalFile->Get("hTrackDrawP");
    TFile *mapElectronFile = TFile::Open("plots/donors_per_box.root");
    TH2D *mapElectron = (TH2D *)mapElectronFile->Get("hTrackDrawP");
    int firstFilledBin = 1;
    while (mapNominal->GetBinContent(firstFilledBin, firstFilledBin) == 0) firstFilledBin++;

    // MC PID efficiency in the (pT, y) cells: nominal, and with the electron cuts
    TFile *effNominalFile = TFile::Open("../plots/pid_eff.root");
    TH2D *effNominal = (TH2D *)effNominalFile->Get("effPtYHist");
    TFile *effElectronFile = TFile::Open("plots/pid_eff.root");
    TH2D *effElectron = (TH2D *)effElectronFile->Get("effPtYHist");

    // ---------------------------------------------------------------------------------
    // Histograms and sums, one set per case
    // ---------------------------------------------------------------------------------
    TH1D *massHist[nCases], *massLSHist[nCases];
    for (int c = 0; c < nCases; c++)
    {
        massHist[c] = new TH1D(Form("mass_%s", caseName[c]), Form(";M_{KK} [GeV/c^{2}];weighted pairs / %.1f MeV/c^{2}", 1000 * massBinWidth), nMassBins, fitMin, fitMax);
        massHist[c]->Sumw2();
        massLSHist[c] = (TH1D *)massHist[c]->Clone(Form("mass_ls_%s", caseName[c]));
    }

    // Sums of w and w^2 inside / outside the window. Bin index 0 = all bins together.
    double nWinPt[nCases][nPtBins + 1] = {}, wWinPt[nCases][nPtBins + 1] = {}, w2WinPt[nCases][nPtBins + 1] = {};
    double wOutPt[nCases][nPtBins + 1] = {}, w2OutPt[nCases][nPtBins + 1] = {};
    double nWinY[nCases][nYBins + 1] = {}, wWinY[nCases][nYBins + 1] = {}, w2WinY[nCases][nYBins + 1] = {};
    double wOutY[nCases][nYBins + 1] = {}, w2OutY[nCases][nYBins + 1] = {};
    double nWinLS[nCases] = {}, wWinLS[nCases] = {};
    // Cross-check: sideband ABOVE the window only (1.04 - 1.2), which avoids the KK threshold
    double wAbovePt[nCases][nPtBins + 1] = {}, w2AbovePt[nCases][nPtBins + 1] = {};

    // Removed by the electron cuts: observed, and expected if all pairs were real kaons.
    // Index [n][region][ptBin]: n = 0 with N_prim == 2, 1 without; region 0 = window, 1 = outside.
    double removedObs[2][2][nPtBins + 1] = {}, removedExp[2][2][nPtBins + 1] = {}, removedExpVar[2][2][nPtBins + 1] = {};
    double nBefore[2][2][nPtBins + 1] = {};
    // The same split by event class and mass region.
    // Index [e][m]: e = 0 events with N_prim == 2, 1 events with N_prim > 2;
    //               m = 0 below the window (2 m_K - 1.00), 1 window, 2 above the window (1.04 - 1.2)
    double classBefore[2][3] = {}, classRemoved[2][3] = {}, classExpected[2][3] = {}, classExpectedVar[2][3] = {};
    TH1D *removedMassHist[2], *expectedMassHist[2];
    for (int n = 0; n < 2; n++)
    {
        removedMassHist[n] = new TH1D(Form("removed_mass_%d", n), ";M_{KK} [GeV/c^{2}];pairs / 10 MeV/c^{2}", 21, 0.99, 1.20);
        expectedMassHist[n] = (TH1D *)removedMassHist[n]->Clone(Form("expected_mass_%d", n));
        removedMassHist[n]->Sumw2();
    }

    // Efficiency-corrected sums (PID efficiency only): sum of w / eff in the (pT, y) cell of
    // the pair, inside and outside the window. Index [c]: the four cases, as above.
    double corrWinPt[nCases][nPtBins + 1] = {}, corrW2WinPt[nCases][nPtBins + 1] = {};
    double corrOutPt[nCases][nPtBins + 1] = {}, corrW2OutPt[nCases][nPtBins + 1] = {};

    // ---------------------------------------------------------------------------------
    // Loop over the two data trees: unlike-sign (uls_data) and like-sign (ls_data)
    // ---------------------------------------------------------------------------------
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = sign == 0 ? "uls" : "ls";
        TTree *tree = (TTree *)dataFile->Get(p + "_data");

        Double_t mass, pairPt, pairY, chi2PiPi, chi2EE;
        Double_t vx, vy, vz;
        Double_t pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2;
        UShort_t nHits1, nHits2;
        UShort_t bbcEast, bbcWest, nCrossCm, nWestOnly, nEastOnly;
        UInt_t nPrimary;
        tree->SetBranchStatus("*", 0);
        for (const char *name : {"_phi_mass", "_phi_pt", "_phi_rapidity", "_phi_x2pipi", "_phi_x2ee",
                                 "_pair_event_vx", "_pair_event_vy", "_pair_event_vz",
                                 "_kaon1_pt", "_kaon2_pt", "_kaon1_eta", "_kaon2_eta",
                                 "_kaon1_nsigma_kaon", "_kaon2_nsigma_kaon", "_kaon1_nhits", "_kaon2_nhits",
                                 "_pair_BBC_Veto_East", "_pair_BBC_Veto_West", "_pair_event_n_primary_tracks",
                                 "_pair_vertex_n_cross_cm", "_pair_vertex_n_tpc_west_only", "_pair_vertex_n_tpc_east_only"})
            tree->SetBranchStatus(p + name, 1);
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_pt", &pairPt);
        tree->SetBranchAddress(p + "_phi_rapidity", &pairY);
        tree->SetBranchAddress(p + "_phi_x2pipi", &chi2PiPi);
        tree->SetBranchAddress(p + "_phi_x2ee", &chi2EE);
        tree->SetBranchAddress(p + "_pair_event_vx", &vx);
        tree->SetBranchAddress(p + "_pair_event_vy", &vy);
        tree->SetBranchAddress(p + "_pair_event_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_pt", &pt1);
        tree->SetBranchAddress(p + "_kaon2_pt", &pt2);
        tree->SetBranchAddress(p + "_kaon1_eta", &eta1);
        tree->SetBranchAddress(p + "_kaon2_eta", &eta2);
        tree->SetBranchAddress(p + "_kaon1_nsigma_kaon", &nSigmaKaon1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_kaon", &nSigmaKaon2);
        tree->SetBranchAddress(p + "_kaon1_nhits", &nHits1);
        tree->SetBranchAddress(p + "_kaon2_nhits", &nHits2);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_vertex_n_cross_cm", &nCrossCm);
        tree->SetBranchAddress(p + "_pair_vertex_n_tpc_west_only", &nWestOnly);
        tree->SetBranchAddress(p + "_pair_vertex_n_tpc_east_only", &nEastOnly);

        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);

            // Nominal incoherent selection, except N_prim == 2 (a case) -- as skim_intime.C
            if (bbcEast != 0 || bbcWest != 0) continue;
            if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
            if (std::hypot(vx, vy) > vrMax) continue;
            if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
            if (std::abs(pairY) >= pairYMax) continue;
            if (mass <= fitMin || mass >= fitMax) continue;
            if (pairPt <= pairPtMin || pairPt >= pairPtMax) continue;

            // Corrected chi2_KK
            double p1 = pt1 * std::cosh(eta1);
            double p2 = pt2 * std::cosh(eta2);
            double shiftP1 = std::min(std::max(p1, shiftPMin), shiftPMax);
            double shiftP2 = std::min(std::max(p2, shiftPMin), shiftPMax);
            double corrected1 = nSigmaKaon1 - shiftHist->Interpolate(shiftP1);
            double corrected2 = nSigmaKaon2 - shiftHist->Interpolate(shiftP2);
            double chi2KK = corrected1 * corrected1 + corrected2 * corrected2;
            if (chi2KK > chi2KKMax) continue;
            if (chi2PiPi < chi2PiPiMin) continue;

            // The two switches of the four cases
            bool isNprim2 = nPrimary == 2;
            bool passElectron = chi2EE >= chi2EEMin && chi2EE >= chi2EEFactor * chi2KK;

            // Pileup weight
            bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
            double w = 1;
            if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz - vzCentre)));

            bool inWindow = mass > windowLow && mass < windowHigh;
            int ptBin = 0, yBin = 0; // 1-based analysis bin
            for (int k = 0; k < nPtBins; k++)
                if (pairPt >= ptEdges[k] && pairPt < ptEdges[k + 1]) ptBin = k + 1;
            for (int k = 0; k < nYBins; k++)
                if (pairY >= yEdges[k] && pairY < yEdges[k + 1]) yBin = k + 1;

            for (int c = 0; c < nCases; c++)
            {
                bool needNprim2 = (c == 0 || c == 1);
                bool needElectron = (c == 1 || c == 3);
                if (needNprim2 && !isNprim2) continue;
                if (needElectron && !passElectron) continue;

                if (sign == 1) // like-sign: mass spectrum and window count only
                {
                    massLSHist[c]->Fill(mass, w);
                    if (inWindow)
                    {
                        nWinLS[c]++;
                        wWinLS[c] += w;
                    }
                    continue;
                }

                massHist[c]->Fill(mass, w);
                for (int bin : {0, ptBin}) // 0 = all bins, then the pT bin of the pair
                {
                    if (inWindow)
                    {
                        nWinPt[c][bin]++;
                        wWinPt[c][bin] += w;
                        w2WinPt[c][bin] += w * w;
                    }
                    else
                    {
                        wOutPt[c][bin] += w;
                        w2OutPt[c][bin] += w * w;
                        if (mass >= windowHigh)
                        {
                            wAbovePt[c][bin] += w;
                            w2AbovePt[c][bin] += w * w;
                        }
                    }
                }
                for (int bin : {0, yBin})
                {
                    if (inWindow)
                    {
                        nWinY[c][bin]++;
                        wWinY[c][bin] += w;
                        w2WinY[c][bin] += w * w;
                    }
                    else
                    {
                        wOutY[c][bin] += w;
                        w2OutY[c][bin] += w * w;
                    }
                }
            }
            if (sign == 1) continue;

            // Probability to fail the electron cuts if both tracks are real kaons
            int bin1 = mapNominal->GetXaxis()->FindBin(p1);
            int bin2 = mapNominal->GetYaxis()->FindBin(p2);
            if (bin1 < firstFilledBin) bin1 = firstFilledBin;
            if (bin1 > mapNominal->GetNbinsX()) bin1 = mapNominal->GetNbinsX();
            if (bin2 < firstFilledBin) bin2 = firstFilledBin;
            if (bin2 > mapNominal->GetNbinsY()) bin2 = mapNominal->GetNbinsY();
            double pNominal = mapNominal->GetBinContent(bin1, bin2);
            double pFail = pNominal > 0 ? 1 - mapElectron->GetBinContent(bin1, bin2) / pNominal : 0;
            if (pFail < 0) pFail = 0;

            int eventClass = isNprim2 ? 0 : 1;
            int massRegion = mass <= windowLow ? 0 : (mass < windowHigh ? 1 : 2);
            classBefore[eventClass][massRegion]++;
            classExpected[eventClass][massRegion] += pFail;
            classExpectedVar[eventClass][massRegion] += pFail * (1 - pFail);
            if (!passElectron) classRemoved[eventClass][massRegion]++;

            for (int n = 0; n < 2; n++) // 0: N_prim == 2, 1: no N_prim cut
            {
                if (n == 0 && !isNprim2) continue;
                int region = inWindow ? 0 : 1;
                for (int bin : {0, ptBin})
                {
                    nBefore[n][region][bin]++;
                    removedExp[n][region][bin] += pFail;
                    removedExpVar[n][region][bin] += pFail * (1 - pFail);
                    if (!passElectron) removedObs[n][region][bin]++;
                }
                expectedMassHist[n]->Fill(mass, pFail);
                if (!passElectron) removedMassHist[n]->Fill(mass);
            }

            // PID-efficiency-corrected sums of the four cases
            int cellX = effNominal->GetXaxis()->FindBin(pairPt);
            int cellY = effNominal->GetYaxis()->FindBin(pairY);
            for (int c = 0; c < nCases; c++)
            {
                bool needNprim2 = (c == 0 || c == 1);
                bool needElectron = (c == 1 || c == 3);
                if (needNprim2 && !isNprim2) continue;
                if (needElectron && !passElectron) continue;
                // the PID efficiency of the case: nominal, or with the electron cuts
                double eff = needElectron ? effElectron->GetBinContent(cellX, cellY) : effNominal->GetBinContent(cellX, cellY);
                double corrected = w / eff;
                for (int bin : {0, ptBin})
                {
                    if (inWindow)
                    {
                        corrWinPt[c][bin] += corrected;
                        corrW2WinPt[c][bin] += corrected * corrected;
                    }
                    else
                    {
                        corrOutPt[c][bin] += corrected;
                        corrW2OutPt[c][bin] += corrected * corrected;
                    }
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Fit of every case: Voigtian + q^a e^{-bq}; R = B_win / B_out
    // ---------------------------------------------------------------------------------
    gSystem->mkdir("data_mass", true);
    FILE *out = fopen("data_mass/ElectronData.txt", "w");
    gStyle->SetOptStat(0);

    double R[nCases], sFit[nCases], sFitErr[nCases], bFit[nCases];
    TF1 *fitFunc[nCases], *bkgFunc[nCases];
    for (int c = 0; c < nCases; c++)
    {
        fitFunc[c] = new TF1(Form("fit_%s", caseName[c]), Total, fitMin, fitMax, 7);
        fitFunc[c]->SetParameters(200, 1.019, 0.004, 0.004249, 50, 1, 5);
        fitFunc[c]->FixParameter(3, 0.004249);     // Gamma: PDG width
        fitFunc[c]->SetParLimits(1, 1.010, 1.030); // mass
        fitFunc[c]->SetParLimits(2, 0.0005, 0.02); // resolution
        TFitResultPtr result = massHist[c]->Fit(fitFunc[c], "WLSRQI0");

        TF1 *signalFunc = new TF1(Form("signal_%s", caseName[c]), Signal, fitMin, fitMax, 4);
        for (int i = 0; i < 4; i++) signalFunc->SetParameter(i, fitFunc[c]->GetParameter(i));
        bkgFunc[c] = new TF1(Form("bkg_%s", caseName[c]), Background, fitMin, fitMax, 3);
        for (int i = 0; i < 3; i++) bkgFunc[c]->SetParameter(i, fitFunc[c]->GetParameter(i + 4));

        double bWin = bkgFunc[c]->Integral(windowLow, windowHigh, 1e-6) / massBinWidth;
        double bOut = (bkgFunc[c]->Integral(fitMin, windowLow, 1e-6) + bkgFunc[c]->Integral(windowHigh, fitMax, 1e-6)) / massBinWidth;
        R[c] = bWin / bOut;
        bFit[c] = bWin;
        sFit[c] = signalFunc->Integral(windowLow, windowHigh, 1e-6) / massBinWidth;
        sFitErr[c] = fitFunc[c]->GetParError(0) * sFit[c] / fitFunc[c]->GetParameter(0);

        fprintf(out, "[%s] fit status %d, chi2/ndf %.1f/%d, M = %.2f MeV, sigma = %.2f MeV, S_win(fit) = %.1f +- %.1f, B_win(fit) = %.1f, R = %.4f\n",
                caseName[c], result->Status(), result->Chi2(), result->Ndf(), 1000 * fitFunc[c]->GetParameter(1), 1000 * fitFunc[c]->GetParameter(2),
                sFit[c], sFitErr[c], bWin, R[c]);
    }

    // ---------------------------------------------------------------------------------
    // S, B, S/B in every bin: B = R * W_out, S = W_win - B
    // ---------------------------------------------------------------------------------
    TH1D *sbPtHist[nCases], *sbYHist[nCases], *signifPtHist[nCases];
    fprintf(out, "\n# S = W_win - R W_out, B = R W_out (pileup-weighted pairs, not efficiency corrected)\n");
    for (int c = 0; c < nCases; c++)
    {
        sbPtHist[c] = new TH1D(Form("sb_pt_%s", caseName[c]), ";Pair p_{T} [GeV/c];S / B in the mass window", nPtBins, ptEdges);
        signifPtHist[c] = new TH1D(Form("signif_pt_%s", caseName[c]), ";Pair p_{T} [GeV/c];S / #sigma_{S}", nPtBins, ptEdges);
        sbYHist[c] = new TH1D(Form("sb_y_%s", caseName[c]), ";Pair y;S / B in the mass window", nYBins, yEdges);

        fprintf(out, "\n[%s]  LS pairs in the window: %.0f (sum w %.1f)\n", caseName[c], nWinLS[c], wWinLS[c]);
        fprintf(out, "  bin                N_win    W_win    W_out        B          S       sigma_S   S/B    S/sigma_S\n");
        for (int bin = 0; bin <= nPtBins; bin++)
        {
            double B = R[c] * wOutPt[c][bin];
            double S = wWinPt[c][bin] - B;
            double sigmaS = std::sqrt(w2WinPt[c][bin] + R[c] * R[c] * w2OutPt[c][bin]);
            double sigmaB = R[c] * std::sqrt(w2OutPt[c][bin]);
            if (bin == 0) fprintf(out, "  all pT          ");
            else fprintf(out, "  pT %.3f-%.3f  ", ptEdges[bin - 1], ptEdges[bin]);
            fprintf(out, "%6.0f  %7.1f  %7.1f   %7.2f   %7.1f   %7.1f   %6.1f   %6.1f\n", nWinPt[c][bin], wWinPt[c][bin], wOutPt[c][bin], B, S, sigmaS, S / B, S / sigmaS);
            if (bin > 0)
            {
                sbPtHist[c]->SetBinContent(bin, S / B);
                // error of S/B from sigma_S and sigma_B (S and B share W_out; the W_win term dominates)
                sbPtHist[c]->SetBinError(bin, (S / B) * std::sqrt(std::pow(sigmaS / S, 2) + std::pow(sigmaB / B, 2)));
                signifPtHist[c]->SetBinContent(bin, S / sigmaS);
            }
        }
        for (int bin = 1; bin <= nYBins; bin++)
        {
            double B = R[c] * wOutY[c][bin];
            double S = wWinY[c][bin] - B;
            double sigmaS = std::sqrt(w2WinY[c][bin] + R[c] * R[c] * w2OutY[c][bin]);
            double sigmaB = R[c] * std::sqrt(w2OutY[c][bin]);
            fprintf(out, "  y %5.2f to %5.2f %6.0f  %7.1f  %7.1f   %7.2f   %7.1f   %7.1f   %6.1f   %6.1f\n", yEdges[bin - 1], yEdges[bin], nWinY[c][bin], wWinY[c][bin],
                    wOutY[c][bin], B, S, sigmaS, S / B, S / sigmaS);
            sbYHist[c]->SetBinContent(bin, S / B);
            sbYHist[c]->SetBinError(bin, (S / B) * std::sqrt(std::pow(sigmaS / S, 2) + std::pow(sigmaB / B, 2)));
        }
    }

    // ---------------------------------------------------------------------------------
    // Cross-check of B: fit only M > 1.00 and use only the sideband above the window.
    //     R_above = B_win / B_above,   B = R_above * W_above,   S = W_win - B
    // This does not use the region at the KK threshold (M < 1.00).
    // ---------------------------------------------------------------------------------
    TH1D *sbAbovePtHist[nCases];
    double RAbove[nCases];
    fprintf(out, "\n# Cross-check: fit range 1.00 - 1.2, B = R_above W_above (sideband above the window only)\n");
    for (int c = 0; c < nCases; c++)
    {
        TF1 *fitAbove = new TF1(Form("fit_above_%s", caseName[c]), Total, windowLow, fitMax, 7);
        fitAbove->SetParameters(200, 1.019, 0.004, 0.004249, 50, 1, 5);
        fitAbove->FixParameter(3, 0.004249);
        fitAbove->SetParLimits(1, 1.010, 1.030);
        fitAbove->SetParLimits(2, 0.0005, 0.02);
        TFitResultPtr result = massHist[c]->Fit(fitAbove, "WLSRQI0");
        TF1 *bkgAbove = new TF1(Form("bkg_above_%s", caseName[c]), Background, fitMin, fitMax, 3);
        for (int i = 0; i < 3; i++) bkgAbove->SetParameter(i, fitAbove->GetParameter(i + 4));
        double bWin = bkgAbove->Integral(windowLow, windowHigh, 1e-6) / massBinWidth;
        double bAbove = bkgAbove->Integral(windowHigh, fitMax, 1e-6) / massBinWidth;
        RAbove[c] = bWin / bAbove;

        sbAbovePtHist[c] = new TH1D(Form("sb_above_pt_%s", caseName[c]), ";Pair p_{T} [GeV/c];S / B in the mass window", nPtBins, ptEdges);
        fprintf(out, "\n[%s] fit status %d, chi2/ndf %.1f/%d, R_above = %.4f\n", caseName[c], result->Status(), result->Chi2(), result->Ndf(), RAbove[c]);
        fprintf(out, "  bin                W_win   W_above       B          S       sigma_S   S/B    S/sigma_S\n");
        for (int bin = 0; bin <= nPtBins; bin++)
        {
            double B = RAbove[c] * wAbovePt[c][bin];
            double S = wWinPt[c][bin] - B;
            double sigmaS = std::sqrt(w2WinPt[c][bin] + RAbove[c] * RAbove[c] * w2AbovePt[c][bin]);
            double sigmaB = RAbove[c] * std::sqrt(w2AbovePt[c][bin]);
            if (bin == 0) fprintf(out, "  all pT          ");
            else fprintf(out, "  pT %.3f-%.3f  ", ptEdges[bin - 1], ptEdges[bin]);
            fprintf(out, "%7.1f  %7.1f   %7.2f   %7.1f   %7.1f   %6.1f   %6.1f\n", wWinPt[c][bin], wAbovePt[c][bin], B, S, sigmaS, S / B, S / sigmaS);
            if (bin > 0)
            {
                sbAbovePtHist[c]->SetBinContent(bin, S / B);
                sbAbovePtHist[c]->SetBinError(bin, (S / B) * std::sqrt(std::pow(sigmaS / S, 2) + std::pow(sigmaB / B, 2)));
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Removed pairs: observed, and expected from real kaons
    // ---------------------------------------------------------------------------------
    fprintf(out, "\n# Pairs removed by the electron cuts (raw counts): observed, and expected if every pair is a real kaon pair\n");
    const char *nName[2] = {"N_prim == 2", "no N_prim cut"};
    const char *regionName[2] = {"window", "outside window"};
    for (int n = 0; n < 2; n++)
        for (int region = 0; region < 2; region++)
        {
            fprintf(out, "\n[%s, %s]\n  bin                before   removed   expected from kaons\n", nName[n], regionName[region]);
            for (int bin = 0; bin <= nPtBins; bin++)
            {
                if (bin == 0) fprintf(out, "  all pT          ");
                else fprintf(out, "  pT %.3f-%.3f  ", ptEdges[bin - 1], ptEdges[bin]);
                fprintf(out, "%6.0f   %6.0f    %6.2f +- %.2f\n", nBefore[n][region][bin], removedObs[n][region][bin], removedExp[n][region][bin],
                        std::sqrt(removedExpVar[n][region][bin]));
            }
        }

    fprintf(out, "\n# The same by event class and mass region (raw counts)\n");
    const char *className[2] = {"events with N_prim == 2", "events with N_prim > 2 "};
    const char *massRegionName[3] = {"below window, M < 1.00   ", "window, 1.00 - 1.04      ", "above window, 1.04 - 1.20"};
    for (int e = 0; e < 2; e++)
        for (int m = 0; m < 3; m++)
            fprintf(out, "  %s  %s  before %4.0f   removed %3.0f   expected from kaons %6.2f +- %.2f\n", className[e], massRegionName[m], classBefore[e][m],
                    classRemoved[e][m], classExpected[e][m], std::sqrt(classExpectedVar[e][m]));

    // ---------------------------------------------------------------------------------
    // PID-efficiency-corrected yield of the four cases
    // ---------------------------------------------------------------------------------
    TH1D *corrHist[nCases];
    fprintf(out, "\n# S corrected for the PID efficiency only (sum of w / eff_PID(pT, y) per pair; R of the case)\n");
    for (int c = 0; c < nCases; c++)
    {
        corrHist[c] = new TH1D(Form("corrected_%s", caseName[c]), ";Pair p_{T} [GeV/c];S / #varepsilon_{PID}  [pairs per bin]", nPtBins, ptEdges);
        fprintf(out, "\n[%s]\n", caseName[c]);
        for (int bin = 0; bin <= nPtBins; bin++)
        {
            double S = corrWinPt[c][bin] - R[c] * corrOutPt[c][bin];
            double sigmaS = std::sqrt(corrW2WinPt[c][bin] + R[c] * R[c] * corrW2OutPt[c][bin]);
            if (bin == 0) fprintf(out, "  all pT          ");
            else fprintf(out, "  pT %.3f-%.3f  ", ptEdges[bin - 1], ptEdges[bin]);
            fprintf(out, "%7.1f +- %5.1f   (relative %.1f%%)\n", S, sigmaS, 100 * sigmaS / S);
            if (bin > 0)
            {
                corrHist[c]->SetBinContent(bin, S);
                corrHist[c]->SetBinError(bin, sigmaS);
            }
        }
    }
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Plot 1: the four mass spectra with their fits
    // ---------------------------------------------------------------------------------
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);

    TCanvas *massCanvas = new TCanvas("massCanvas", "", 1400, 1000);
    massCanvas->Divide(2, 2);
    for (int c = 0; c < nCases; c++)
    {
        massCanvas->cd(c + 1);
        gPad->SetLeftMargin(0.12);
        gPad->SetRightMargin(0.03);
        gPad->SetTopMargin(0.04);
        massHist[c]->SetMarkerStyle(20);
        massHist[c]->SetMarkerSize(0.6);
        massHist[c]->SetLineColor(kBlack);
        massHist[c]->SetMaximum(1.25 * massHist[0]->GetMaximum() * (c < 2 ? 1 : massHist[2]->GetMaximum() / massHist[0]->GetMaximum()));
        massHist[c]->Draw("E");
        massLSHist[c]->SetLineColor(kGray + 1);
        massLSHist[c]->SetFillColor(kGray);
        massLSHist[c]->Draw("hist same");
        massHist[c]->Draw("E same");
        fitFunc[c]->SetLineColor(kRed);
        fitFunc[c]->SetNpx(1000);
        fitFunc[c]->Draw("same");
        bkgFunc[c]->SetLineColor(kBlue);
        bkgFunc[c]->SetLineStyle(2);
        bkgFunc[c]->SetNpx(1000);
        bkgFunc[c]->Draw("same");

        double B = R[c] * wOutPt[c][0];
        double S = wWinPt[c][0] - B;
        double sigmaS = std::sqrt(w2WinPt[c][0] + R[c] * R[c] * w2OutPt[c][0]);
        text.SetTextSize(0.040);
        text.DrawLatex(0.36, 0.90, caseLabel[c]);
        text.SetTextSize(0.030);
        text.DrawLatex(0.36, 0.84, "Incoherent, 0.3 < p_{T}^{KK} < 0.9 GeV/c, |y| < 0.5; pileup-weighted");
        text.DrawLatex(0.36, 0.79, "#chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15; fit: Voigtian + q^{a}e^{-bq} (blue: background)");
        text.DrawLatex(0.36, 0.74, Form("Window 1.00-1.04: W_{win} = %.1f, B = R W_{out} = %.1f (R = %.3f)", wWinPt[c][0], B, R[c]));
        text.DrawLatex(0.36, 0.69, Form("S = %.1f #pm %.1f,  S/B = %.1f,  S/#sigma_{S} = %.1f", S, sigmaS, S / B, S / sigmaS));
        text.DrawLatex(0.36, 0.64, Form("Like-sign in the window (grey): %.0f pairs", nWinLS[c]));
    }
    massCanvas->Print("data_mass/mass_four_cases.pdf");
    massCanvas->Print("data_mass/mass_four_cases.png");

    // ---------------------------------------------------------------------------------
    // Plot 2: S/B per pT bin and per y bin, the four cases
    // ---------------------------------------------------------------------------------
    int caseColor[nCases] = {kBlue + 1, kRed + 1, kBlue + 1, kRed + 1};
    int caseMarker[nCases] = {20, 20, 24, 24};

    TCanvas *sbCanvas = new TCanvas("sbCanvas", "", 1400, 600);
    sbCanvas->Divide(2, 1);
    for (int pad = 0; pad < 2; pad++)
    {
        sbCanvas->cd(pad + 1);
        gPad->SetLeftMargin(0.12);
        gPad->SetRightMargin(0.03);
        gPad->SetTopMargin(0.04);
        TLegend *legend = new TLegend(0.45, 0.58, 0.95, 0.76);
        legend->SetBorderSize(0);
        for (int c = 0; c < nCases; c++)
        {
            TH1D *h = pad == 0 ? sbPtHist[c] : sbYHist[c];
            h->SetMarkerStyle(caseMarker[c]);
            h->SetMarkerColor(caseColor[c]);
            h->SetLineColor(caseColor[c]);
            h->SetMinimum(0);
            h->SetMaximum(32);
            h->Draw(c == 0 ? "E1" : "E1 same");
            legend->AddEntry(h, caseLabel[c], "lp");
        }
        legend->Draw();
        text.SetTextSize(0.034);
        text.DrawLatex(0.16, 0.90, "Incoherent data, pileup-weighted; mass window 1.00-1.04 GeV/c^{2}");
        text.DrawLatex(0.16, 0.85, "B = R #upoint W_{out}, S = W_{win} - B; R from the fit of all pairs of the case");
        text.DrawLatex(0.16, 0.80, "Electron rejection: #chi^{2}_{ee} #geq 10 and #chi^{2}_{ee} #geq 2#chi^{2}_{KK}");
    }
    sbCanvas->Print("data_mass/s_over_b.pdf");
    sbCanvas->Print("data_mass/s_over_b.png");

    // ---------------------------------------------------------------------------------
    // Plot 3: mass of the removed pairs, with the expectation from real kaons
    // ---------------------------------------------------------------------------------
    TCanvas *removedCanvas = new TCanvas("removedCanvas", "", 1400, 600);
    removedCanvas->Divide(2, 1);
    for (int n = 0; n < 2; n++)
    {
        removedCanvas->cd(n + 1);
        gPad->SetLeftMargin(0.12);
        gPad->SetRightMargin(0.03);
        gPad->SetTopMargin(0.04);
        removedMassHist[n]->SetMarkerStyle(20);
        removedMassHist[n]->SetLineColor(kBlack);
        removedMassHist[n]->SetMaximum(3.0 * std::max(removedMassHist[n]->GetMaximum(), expectedMassHist[n]->GetMaximum()));
        removedMassHist[n]->SetMinimum(0);
        removedMassHist[n]->Draw("E1");
        expectedMassHist[n]->SetLineColor(kRed + 1);
        expectedMassHist[n]->SetLineWidth(2);
        expectedMassHist[n]->Draw("hist same");
        TLegend *legend = new TLegend(0.40, 0.52, 0.95, 0.64);
        legend->SetBorderSize(0);
        legend->AddEntry(removedMassHist[n], "Pairs removed by the electron cuts (raw counts)", "lp");
        legend->AddEntry(expectedMassHist[n], "Expected if every pair is a real kaon pair", "l");
        legend->Draw();
        text.SetTextSize(0.032);
        text.DrawLatex(0.16, 0.91, Form("Incoherent data, %s", n == 0 ? "N_{prim} = 2" : "no N_{prim} cut"));
        text.DrawLatex(0.16, 0.86, "After #chi^{2}_{KK} #leq 10, #chi^{2}_{#pi#pi} #geq 15; removed: #chi^{2}_{ee} < 10 or #chi^{2}_{ee} < 2#chi^{2}_{KK}");
        text.DrawLatex(0.16, 0.81, "Expectation: #Sigma (1 - P_{e}/P_{nom}) at each pair's two momenta, TOF kaon donors");
        text.DrawLatex(0.16, 0.76, Form("Window 1.00-1.04: %.0f removed, %.1f #pm %.1f expected", removedObs[n][0][0], removedExp[n][0][0], std::sqrt(removedExpVar[n][0][0])));
        text.DrawLatex(0.16, 0.71, Form("Outside the window: %.0f removed, %.1f #pm %.1f expected", removedObs[n][1][0], removedExp[n][1][0], std::sqrt(removedExpVar[n][1][0])));
    }
    removedCanvas->Print("data_mass/removed_pairs.pdf");
    removedCanvas->Print("data_mass/removed_pairs.png");

    // ---------------------------------------------------------------------------------
    // Plot 4: PID-efficiency-corrected yield per pT bin, nominal against electron rejection
    // ---------------------------------------------------------------------------------
    TCanvas *corrCanvas = new TCanvas("corrCanvas", "", 800, 600);
    corrCanvas->SetLeftMargin(0.12);
    corrCanvas->SetRightMargin(0.03);
    corrCanvas->SetTopMargin(0.04);
    corrHist[0]->SetMarkerStyle(20);
    corrHist[0]->SetMarkerColor(kBlue + 1);
    corrHist[0]->SetLineColor(kBlue + 1);
    corrHist[1]->SetMarkerStyle(24);
    corrHist[1]->SetMarkerColor(kRed + 1);
    corrHist[1]->SetLineColor(kRed + 1);
    corrHist[0]->SetMinimum(0);
    corrHist[0]->SetMaximum(1.7 * corrHist[0]->GetMaximum());
    corrHist[0]->Draw("E1");
    corrHist[1]->Draw("E1 same");
    TLegend *corrLegend = new TLegend(0.16, 0.66, 0.70, 0.78);
    corrLegend->SetBorderSize(0);
    corrLegend->AddEntry(corrHist[0], "No electron rejection, #varepsilon_{PID} nominal", "lp");
    corrLegend->AddEntry(corrHist[1], "Electron rejection, #varepsilon_{PID} with electron cuts", "lp");
    corrLegend->Draw();
    text.SetTextSize(0.032);
    text.DrawLatex(0.16, 0.91, "Incoherent data, N_{prim} = 2, pileup-weighted, sideband subtracted (S = W_{win} - R W_{out})");
    text.DrawLatex(0.16, 0.86, "Each pair weighted by 1 / #varepsilon_{PID}(p_{T}, y) from the MC with TOF kaon donors");
    text.DrawLatex(0.16, 0.81, "PID efficiency only; the two sets of points share most of their pairs");
    corrCanvas->Print("data_mass/corrected_yield.pdf");
    corrCanvas->Print("data_mass/corrected_yield.png");

    // ---------------------------------------------------------------------------------
    // Output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open("data_mass/ElectronData.root", "RECREATE");
    for (int c = 0; c < nCases; c++)
    {
        massHist[c]->Write();
        massLSHist[c]->Write();
        sbPtHist[c]->Write();
        sbYHist[c]->Write();
        signifPtHist[c]->Write();
        sbAbovePtHist[c]->Write();
    }
    for (int n = 0; n < 2; n++)
    {
        removedMassHist[n]->Write();
        expectedMassHist[n]->Write();
    }
    for (int c = 0; c < nCases; c++) corrHist[c]->Write();
    outFile->Close();

    printf("Written: data_mass/ElectronData.txt and the plots in data_mass/\n");
}
