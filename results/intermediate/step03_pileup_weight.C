// Run from results/intermediate/:   root -l -b -q 'step03_pileup_weight.C("nominal")'
//
// STEP 3. Pileup weight for DATA pairs: the probability that a pair is in time (from the collision
// that fired the trigger) and not out-of-time pileup. Measured with rho0 -> pi+ pi-,
// pair pT < 0.9 GeV/c (one pT-integrated sample).
// (Copy of plots/events/pile_up/weights/pileup_weight.C; the vzRange argument is replaced by the
//  vertex window of cuts.h.)
//
// Reads
//   inputRhoMuDst      tree uls_data: rho0 -> pi+ pi- pairs from the MuDst
// Writes, in output/<variation>/pileup_weight/
//   pileup_weight.root   (x axis = |vz - pileupVzCentre|, inside the vertex window of cuts.h)
//       w_same_half      in-time fraction of same-half pairs: THE WEIGHT
//       in_time_other    crossing / opposite-half pairs (check: about 1)
//       in_time_all      all pairs together (for samples without the topology counters)
//       zdc_vs_vz, residual    the ZDC vertex calibration
//   pileup_weight.pdf    the three in-time fractions
//   pileup_weight.txt    the calibration and the three tables
//
// How to use it for a data pair (phi or anything else), as step 4 does:
//
//     bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
//     double w = 1;                                                   // crossing / opposite-half pair: in time
//     if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(fabs(vz - pileupVzCentre)));
//
//   nCrossCm, nWestOnly, nEastOnly = uls_pair_vertex_n_cross_cm, _n_tpc_west_only, _n_tpc_east_only.
//   Apply the vz cut of cuts.h first: outside it the weight is 0.
//
// Why only same-half pairs: the two TPC halves drift in opposite directions. Out-of-time
// tracks are shifted along z, in opposite directions in the two halves. A pileup pair only
// keeps a common vertex if both tracks are in the same half. A pair with a track crossing
// the central membrane, or with one track in each half, is in time.
//
// Method (ZDC vertex):
//   The ZDC vertex (from the ZDC East-West time difference) belongs to the collision that
//   fired the trigger. For an in-time pair it follows the TPC vz; for a pileup pair it does not.
//     "follows" : |(ZDC vertex - a) / b - vz| < window,  with ZDC vertex = a + b * vz
//                 calibrated on TOF-matched pairs (in time), window = pileupWindowNSigma (cuts.h, nominal 2)
//                 times the sigma of the residual
//     f_pairs  : fraction of the pairs in a bin that follow
//     f_TOF    : the same for TOF-matched pairs (all in time): the in-time pass rate
//     f_chance : the same with a random ZDC vertex of a TOF-matched pair: the chance rate
//     in-time fraction = (f_pairs - f_chance) / (f_TOF - f_chance)
//
// Bins in |vz - pileupVzCentre|, from the vertex window of cuts.h:
//     window reaches up to 45 cm (nominal)   5 cm bins from 0 to the edge of the window
//     window reaches beyond 45 cm (vz100)    the same 9 bins + 45-55, 55-65, 65-85, 85-105 cm
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TRandom3.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "cuts.h"
#include "inputs.h"

void step03_pileup_weight(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pileup_weight");

    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    // rho selection: the calibration sample, not the phi cuts (kept as in the original)
    const double massMin = 0.6, massMax = 0.95; // GeV/c^2
    const double pairPtMax = 0.9;               // GeV/c
    const double nSigmaPionMax = 3;
    const int nHitsMin = cutNHitsMin; // the track-quality cut of cuts.h: the pileup share of the pairs depends on it
    const double yMax = 1.0;
    const double vzMax = 100; // cm; all pairs used for calibration and chance pool (not the phi window)
    // vr <= cutVrMax (cuts.h) and the centre of the luminous region pileupVzCentre (cuts.h) are used below.

    // A valid ZDC vertex: not the -999 placeholder and inside +-1500 (raw units, about mm).
    const double zdcMax = 1500;
    const int nDraws = 20; // random ZDC vertices per pair for f_chance

    // Largest |vz - pileupVzCentre| inside the vertex window of cuts.h (nominal: 45 cm).
    double distanceLow = std::abs(cutVzCentre - cutVzHalfWidth - pileupVzCentre);
    double distanceHigh = std::abs(cutVzCentre + cutVzHalfWidth - pileupVzCentre);
    double maxDistance = std::max(distanceLow, distanceHigh);

    // Bins in |vz - pileupVzCentre|. Nominal: 5 cm bins up to 45 cm; a narrower window has 5 cm
    // bins up to its edge. A window that reaches beyond 45 cm (|vz| <= 100) adds wider bins up to
    // 105 cm (vz = +100 is |vz + 5| = 105), where there are few TOF-matched pairs.
    int nVzBins = 0;
    double vzEdges[20];
    if (maxDistance <= 45)
    {
        nVzBins = (int)std::ceil(maxDistance / 5 - 1e-9);
        for (int k = 0; k <= nVzBins; k++) vzEdges[k] = 5 * k;
    }
    else if (maxDistance <= 105)
    {
        nVzBins = 13;
        double edges[14] = {0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 55, 65, 85, 105};
        for (int k = 0; k <= nVzBins; k++) vzEdges[k] = edges[k];
    }
    else
    {
        printf("step03_pileup_weight: the vertex window reaches |vz - (%g)| = %g cm, beyond the last bin edge (105 cm)\n", pileupVzCentre,
               maxDistance);
        exit(1);
    }

    // "|vz + 5 cm|" for the axis title and the text on the plot.
    TString distanceLabel = pileupVzCentre < 0 ? Form("|v_{z} + %g cm|", -pileupVzCentre) : Form("|v_{z} - %g cm|", pileupVzCentre);

    // ---------------------------------------------------------------------------------
    // Loop 1: select the rho pairs with a valid ZDC vertex, keep what the next steps need
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(inputRhoMuDst, "READ");
    TTree *tree = file ? file->Get<TTree>("uls_data") : nullptr;
    if (!tree || !tree->GetEntries()) throw std::runtime_error("Missing or empty rho uls_data");
    Double_t pairPt = 0, pairY = 0, mass = 0, vx = 0, vy = 0, vz = 0, nSigmaPion1 = 0, nSigmaPion2 = 0;
    UShort_t bbcEast = 0, bbcWest = 0, nHits1 = 0, nHits2 = 0;
    UShort_t nCrossCm = 0, nWestOnly = 0, nEastOnly = 0;
    Float_t zdcVertex = 0;
    Int_t nTofMatched = 0;
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_vx", &vx);
    tree->SetBranchAddress("uls_phi_vy", &vy);
    tree->SetBranchAddress("uls_phi_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_nsigma_pion", &nSigmaPion1);
    tree->SetBranchAddress("uls_kaon2_nsigma_pion", &nSigmaPion2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_zdc_vertex_z", &zdcVertex);
    tree->SetBranchAddress("uls_pair_n_tof_matched", &nTofMatched);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    // One entry per selected pair.
    std::vector<double> pairVz;    // TPC vz [cm]
    std::vector<double> pairZdc;   // ZDC vertex [raw]
    std::vector<int> pairHasTof;   // 1 if at least one track is TOF-matched (in time)
    std::vector<int> pairSameHalf; // 1 if both tracks are in the same TPC half
    long nSelected = 0, nSelectedValid = 0;

    for (Long64_t entry = 0; entry < tree->GetEntries(); entry++)
    {
        tree->GetEntry(entry);

        if (pairPt <= 0 || pairPt >= pairPtMax) continue;                                        // pair pT
        if (!passBbcVeto(bbcEast != 0, bbcWest != 0)) continue;                                  // BBC veto (cutBbcVeto in cuts.h)
        if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue; // pions
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;                                    // track quality
        if (mass <= massMin || mass >= massMax) continue;                                        // rho mass
        if (std::abs(vz) > vzMax || std::hypot(vx, vy) > cutVrMax) continue;                     // vertex
        if (std::abs(pairY) >= yMax) continue;                                                   // rapidity
        nSelected++;

        bool validZdc = std::abs(zdcVertex + 999) > 0.5 && std::abs(zdcVertex) < zdcMax;
        if (!validZdc) continue;
        nSelectedValid++;

        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        pairVz.push_back(vz);
        pairZdc.push_back(zdcVertex);
        pairHasTof.push_back(nTofMatched >= 1 ? 1 : 0);
        pairSameHalf.push_back(sameHalf ? 1 : 0);
    }
    long nPairsKept = pairVz.size();

    // ---------------------------------------------------------------------------------
    // Loop 2: ZDC vertex calibration. Mean ZDC vertex versus TPC vz for TOF-matched pairs,
    // straight-line fit: ZDC vertex = a + b * vz
    // ---------------------------------------------------------------------------------
    TProfile *calibProfile = new TProfile("zdc_vs_vz", ";TPC v_{z} [cm];ZDC vertex [raw]", 18, -50, 40);
    for (long i = 0; i < nPairsKept; i++)
    {
        if (!pairHasTof[i]) continue;
        if (std::abs(pairVz[i] - pileupVzCentre) >= 45) continue;
        calibProfile->Fill(pairVz[i], pairZdc[i]);
    }
    TF1 *line = new TF1("line", "pol1", -50, 40);
    calibProfile->Fit(line, "Q0R");
    double calibA = line->GetParameter(0);
    double calibB = line->GetParameter(1);

    // ---------------------------------------------------------------------------------
    // Loop 3: residual (ZDC vertex in cm) - (TPC vz) for TOF-matched pairs near the centre.
    // Its Gaussian core is the ZDC vertex resolution; the window is 2 sigma.
    // ---------------------------------------------------------------------------------
    TH1D *residual = new TH1D("residual", ";(ZDC vertex - a)/b - TPC v_{z} [cm];Pairs", 200, -200, 200);
    for (long i = 0; i < nPairsKept; i++)
    {
        if (!pairHasTof[i]) continue;
        if (std::abs(pairVz[i] - pileupVzCentre) >= 20) continue;
        double zdcInCm = (pairZdc[i] - calibA) / calibB;
        residual->Fill(zdcInCm - pairVz[i]);
    }
    TF1 *core = new TF1("core", "gaus", -60, 60);
    residual->Fit(core, "Q0R");
    double sigma = core->GetParameter(2);
    double window = pileupWindowNSigma * sigma; // cm; 2 sigma nominal (pileupWindowNSigma in cuts.h)

    // ---------------------------------------------------------------------------------
    // Loop 4: pool of ZDC vertices of all TOF-matched pairs (in time), for f_chance
    // ---------------------------------------------------------------------------------
    std::vector<double> inTimeZdcPool;
    for (long i = 0; i < nPairsKept; i++)
    {
        if (!pairHasTof[i]) continue;
        inTimeZdcPool.push_back(pairZdc[i]);
    }

    printf("rho %ld, with a valid ZDC vertex %ld (%.3f); ZDC vertex = %.1f + %.3f * vz, sigma %.1f cm, window %.1f cm\n", nSelected,
           nSelectedValid, nSelectedValid / (double)nSelected, calibA, calibB, sigma, window);

    // ---------------------------------------------------------------------------------
    // Loop 5: count, per topology class and |vz - pileupVzCentre| bin
    //   class 0 = all pairs, 1 = same-half pairs, 2 = crossing / opposite-half pairs
    // ---------------------------------------------------------------------------------
    double nPairs[3][20] = {};        // pairs
    double nFollow[3][20] = {};       // pairs whose ZDC vertex follows the TPC vz
    double nChanceDraws[3][20] = {};  // random ZDC vertices tried
    double nChanceFollow[3][20] = {}; // random ZDC vertices that follow by chance
    double nTof[20] = {};             // TOF-matched pairs
    double nTofFollow[20] = {};       // TOF-matched pairs that follow

    // Two random generators, so that the bins inside 45 cm come out the same for every
    // vertex window (a window inside 45 cm never uses the second one).
    TRandom3 randomInside(12345), randomOutside(54321);

    for (long i = 0; i < nPairsKept; i++)
    {
        double distance = std::abs(pairVz[i] - pileupVzCentre); // |vz + 5|

        // Chance: replace the ZDC vertex with nDraws random in-time ZDC vertices.
        // (The original draws after the bin check. Here every pair draws, also one outside the
        //  window, so that the random numbers of a pair do not depend on the variation: a bin
        //  that two variations share has the same value in both.)
        double chanceFollow = 0;
        for (int d = 0; d < nDraws; d++)
        {
            double u = distance < 45 ? randomInside.Rndm() : randomOutside.Rndm();
            double randomZdc = inTimeZdcPool[(long)(u * inTimeZdcPool.size())];
            double randomZdcInCm = (randomZdc - calibA) / calibB;
            if (std::abs(randomZdcInCm - pairVz[i]) < window) chanceFollow++;
        }

        // The vertex window of cuts.h, and the bin inside it.
        if (std::abs(pairVz[i] - cutVzCentre) > cutVzHalfWidth) continue;
        int vzBin = -1;
        for (int k = 0; k < nVzBins; k++)
        {
            if (distance >= vzEdges[k] && distance < vzEdges[k + 1]) vzBin = k;
        }
        if (vzBin < 0) continue;

        // Does the pair's own ZDC vertex follow its TPC vz?
        double zdcInCm = (pairZdc[i] - calibA) / calibB;
        bool follows = std::abs(zdcInCm - pairVz[i]) < window;

        if (pairHasTof[i])
        {
            nTof[vzBin]++;
            if (follows) nTofFollow[vzBin]++;
        }

        // Fill class 0 (all pairs) and the pair's own class (1 same-half, 2 other).
        int ownClass = pairSameHalf[i] ? 1 : 2;
        int classes[2] = {0, ownClass};
        for (int k = 0; k < 2; k++)
        {
            int c = classes[k];
            nPairs[c][vzBin]++;
            if (follows) nFollow[c][vzBin]++;
            nChanceDraws[c][vzBin] += nDraws;
            nChanceFollow[c][vzBin] += chanceFollow;
        }
    }

    // ---------------------------------------------------------------------------------
    // In-time fraction per class and bin (printed, and written to the summary)
    // ---------------------------------------------------------------------------------
    FILE *summary = fopen(outDir + "pileup_weight.txt", "w");
    fprintf(summary, "# %s pileup weight, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "# vertex window |vz - (%g)| <= %g cm, vr <= %g cm; bins in |vz - (%g)|\n", cutVzCentre, cutVzHalfWidth, cutVrMax,
            pileupVzCentre);
    fprintf(summary, "# rho0 -> pi+ pi-: BBC veto, |nSigmaPion| < %g, nhits >= %d, %g < M < %g GeV/c^2, |y| < %g, 0 < pair pT < %g GeV/c\n",
            nSigmaPionMax, nHitsMin, massMin, massMax, yMax, pairPtMax);
    fprintf(summary, "rho %ld, with a valid ZDC vertex %ld (%.3f); ZDC vertex = %.1f + %.3f * vz, sigma %.1f cm, window %.1f cm\n", nSelected,
            nSelectedValid, nSelectedValid / (double)nSelected, calibA, calibB, sigma, window);

    const char *histName[3] = {"in_time_all", "w_same_half", "in_time_other"};
    const char *classLabel[3] = {"all pairs", "both tracks in one TPC half (the weight)", "membrane-crossing or opposite-half tracks"};
    TH1D *inTime[3];
    for (int c = 0; c < 3; c++)
    {
        inTime[c] = new TH1D(histName[c], ";" + distanceLabel + " [cm];In-time fraction", nVzBins, vzEdges);
        printf("\n%s (%s)\n|vz+5| [cm]   pairs   f_pairs  f_chance  f_TOF    in-time fraction\n", histName[c], classLabel[c]);
        fprintf(summary, "\n%s (%s)\n|vz+5| [cm]   pairs   f_pairs  f_chance  f_TOF    in-time fraction\n", histName[c], classLabel[c]);
        for (int vzBin = 0; vzBin < nVzBins; vzBin++)
        {
            double n = nPairs[c][vzBin];
            double fPairs = nFollow[c][vzBin] / n;
            double fChance = nChanceFollow[c][vzBin] / nChanceDraws[c][vzBin];
            double fTof = nTofFollow[vzBin] / nTof[vzBin];

            // Binomial errors (with a floor for fPairs near 0 or 1).
            double errPairs = sqrt(std::max(fPairs * (1 - fPairs), 0.25 / n) / n);
            double errTof = sqrt(fTof * (1 - fTof) / nTof[vzBin]);

            double value = (fPairs - fChance) / (fTof - fChance);
            double error = sqrt(pow(errPairs / (fTof - fChance), 2) + pow((fPairs - fChance) * errTof / pow(fTof - fChance, 2), 2));

            // A fraction: keep it between 0 and 1.
            if (value > 1) value = 1;
            if (value < 0) value = 0;

            inTime[c]->SetBinContent(vzBin + 1, value);
            inTime[c]->SetBinError(vzBin + 1, error);
            printf("%3.0f-%-3.0f     %6.0f   %.3f    %.3f     %.3f    %.3f +- %.3f\n", vzEdges[vzBin], vzEdges[vzBin + 1], n, fPairs,
                   fChance, fTof, value, error);
            fprintf(summary, "%3.0f-%-3.0f     %6.0f   %.3f    %.3f     %.3f    %.6f +- %.6f\n", vzEdges[vzBin], vzEdges[vzBin + 1], n, fPairs,
                    fChance, fTof, value, error);
        }
    }
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(outDir + "pileup_weight.root", "RECREATE");
    for (int c = 0; c < 3; c++) inTime[c]->Write();
    calibProfile->Write();
    residual->Write();
    out->Close();

    // ---------------------------------------------------------------------------------
    // Plot: the three in-time fractions, with the recipe written on the plot
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 900, 700);
    canvas->SetTopMargin(0.30);
    int color[3] = {kBlack, kRed + 1, kBlue + 1};
    int marker[3] = {20, 21, 24};
    TLegend *legend = new TLegend(0.14, 0.57, 0.62, 0.69); // above the points
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    for (int c = 0; c < 3; c++)
    {
        inTime[c]->SetMinimum(0);
        inTime[c]->SetMaximum(1.55); // room for the legend above the points
        inTime[c]->SetLineColor(color[c]);
        inTime[c]->SetMarkerColor(color[c]);
        inTime[c]->SetMarkerStyle(marker[c]);
        inTime[c]->Draw(c == 0 ? "E1" : "E1 SAME");
        legend->AddEntry(inTime[c], classLabel[c], "lp");
    }
    legend->Draw();
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.028);
    text.DrawLatex(0.05, 0.95, "In-time fraction of #rho^{0} #rightarrow #pi^{+}#pi^{-} pairs = pileup weight for data");
    text.DrawLatex(0.05, 0.91, "BBC veto, 2 primary tracks, |n#sigma_{#pi}| < 3, N_{hits} #geq 20, 0.60 < M < 0.95 GeV/c^{2}, |y| < 1");
    text.DrawLatex(0.05, 0.87, Form("pair p_{T} < %.1f GeV/c; ZDC vertex = %.1f + %.2f v_{z}, resolution %.1f cm", pairPtMax, calibA, calibB, sigma));
    text.DrawLatex(0.05, 0.83, "in time = (f_{pairs} - f_{chance}) / (f_{TOF} - f_{chance}); ZDC vertex follows TPC v_{z} within 2#sigma");
    text.DrawLatex(0.05, 0.79, "w = same-half pair ? w_same_half(" + distanceLabel + ") : 1");
    canvas->Print(outDir + "pileup_weight.pdf");
}
