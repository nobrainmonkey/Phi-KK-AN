// Run from plots/events/pile_up/weights/:
//     root -l -b -q 'pileup_weight.C(45)'     nominal,     |vz + 5| <= 45 cm  -> pileup_weight_vz45.root
//     root -l -b -q 'pileup_weight.C(100)'    cross-check, |vz| <= 100 cm     -> pileup_weight_vz100.root
//
// Pileup weight for DATA pairs: the probability that a pair is in time (from the collision
// that fired the trigger) and not out-of-time pileup. Measured with rho0 -> pi+ pi-,
// pair pT < 0.9 GeV/c (one pT-integrated sample).
//
// How to use it for a data pair (phi or anything else):
//
//     TH1D *wSameHalf = (TH1D *)TFile::Open("pileup_weight_vz45.root")->Get("w_same_half");
//     bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
//     double w = 1;                                                   // crossing / opposite-half pair: in time
//     if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(fabs(vz + 5)));
//
//   nCrossCm, nWestOnly, nEastOnly = uls_pair_vertex_n_cross_cm, _n_tpc_west_only, _n_tpc_east_only.
//   Apply the vz cut of the file first (|vz + 5| <= 45, or |vz| <= 100): outside it the weight is 0.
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
//                 calibrated on TOF-matched pairs (in time), window = 2 sigma of the residual
//     f_pairs  : fraction of the pairs in a bin that follow
//     f_TOF    : the same for TOF-matched pairs (all in time): the in-time pass rate
//     f_chance : the same with a random ZDC vertex of a TOF-matched pair: the chance rate
//     in-time fraction = (f_pairs - f_chance) / (f_TOF - f_chance)
//
// Output (x axis = |vz + 5 cm|):
//   w_same_half      in-time fraction of same-half pairs: THE WEIGHT
//   in_time_other    crossing / opposite-half pairs (check: about 1)
//   in_time_all      all pairs together (for samples without the topology counters)
//   pileup_weight_vz<range>.pdf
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
#include <cmath>
#include <cstdio>
#include <vector>

void pileup_weight(int vzRange = 45, TString input_file = "../../../../data/rho_pipi_mudst.root")
{
    // ---------------------------------------------------------------------------------
    // Settings
    // ---------------------------------------------------------------------------------
    // rho selection
    const double massMin = 0.6, massMax = 0.95; // GeV/c^2
    const double pairPtMax = 0.9;               // GeV/c
    const double nSigmaPionMax = 3;
    const int nHitsMin = 20;
    const double yMax = 1.0;
    const double vzMax = 100, vrMax = 5; // cm; all pairs used for calibration and chance pool
    const double vzCentre = -5;          // cm, centre of the luminous region

    // A valid ZDC vertex: not the -999 placeholder and inside +-1500 (raw units, about mm).
    const double zdcMax = 1500;
    const int nDraws = 20; // random ZDC vertices per pair for f_chance

    // Bins in |vz + 5|. Nominal: 5 cm bins up to 45 cm. The |vz| <= 100 version adds wider
    // bins up to 105 cm (vz = +100 is |vz + 5| = 105), where there are few TOF-matched pairs.
    int nVzBins = 0;
    double vzEdges[20];
    if (vzRange == 45)
    {
        nVzBins = 9;
        double edges[10] = {0, 5, 10, 15, 20, 25, 30, 35, 40, 45};
        for (int k = 0; k <= nVzBins; k++) vzEdges[k] = edges[k];
    }
    else if (vzRange == 100)
    {
        nVzBins = 13;
        double edges[14] = {0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 55, 65, 85, 105};
        for (int k = 0; k <= nVzBins; k++) vzEdges[k] = edges[k];
    }
    else
    {
        printf("vzRange must be 45 or 100\n");
        return;
    }

    // ---------------------------------------------------------------------------------
    // Loop 1: select the rho pairs with a valid ZDC vertex, keep what the next steps need
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(input_file, "READ");
    TTree *tree = (TTree *)file->Get("uls_data");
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
        if (bbcEast != 0 || bbcWest != 0) continue;                                              // BBC veto
        if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue; // pions
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;                                    // track quality
        if (mass <= massMin || mass >= massMax) continue;                                        // rho mass
        if (std::abs(vz) > vzMax || std::hypot(vx, vy) > vrMax) continue;                        // vertex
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
        if (std::abs(pairVz[i] - vzCentre) >= 45) continue;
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
        if (std::abs(pairVz[i] - vzCentre) >= 20) continue;
        double zdcInCm = (pairZdc[i] - calibA) / calibB;
        residual->Fill(zdcInCm - pairVz[i]);
    }
    TF1 *core = new TF1("core", "gaus", -60, 60);
    residual->Fit(core, "Q0R");
    double sigma = core->GetParameter(2);
    double window = 2 * sigma; // cm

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
    // Loop 5: count, per topology class and |vz + 5| bin
    //   class 0 = all pairs, 1 = same-half pairs, 2 = crossing / opposite-half pairs
    // ---------------------------------------------------------------------------------
    double nPairs[3][20] = {};        // pairs
    double nFollow[3][20] = {};       // pairs whose ZDC vertex follows the TPC vz
    double nChanceDraws[3][20] = {};  // random ZDC vertices tried
    double nChanceFollow[3][20] = {}; // random ZDC vertices that follow by chance
    double nTof[20] = {};             // TOF-matched pairs
    double nTofFollow[20] = {};       // TOF-matched pairs that follow

    // Two random generators, so that the bins inside 45 cm come out the same in the
    // vz45 and the vz100 files (the vz45 run never uses the second one).
    TRandom3 randomInside(12345), randomOutside(54321);

    for (long i = 0; i < nPairsKept; i++)
    {
        double distance = std::abs(pairVz[i] - vzCentre); // |vz + 5|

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

        // Chance: replace the ZDC vertex with nDraws random in-time ZDC vertices.
        double chanceFollow = 0;
        for (int d = 0; d < nDraws; d++)
        {
            double u = distance < 45 ? randomInside.Rndm() : randomOutside.Rndm();
            double randomZdc = inTimeZdcPool[(long)(u * inTimeZdcPool.size())];
            double randomZdcInCm = (randomZdc - calibA) / calibB;
            if (std::abs(randomZdcInCm - pairVz[i]) < window) chanceFollow++;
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
    // In-time fraction per class and bin
    // ---------------------------------------------------------------------------------
    const char *histName[3] = {"in_time_all", "w_same_half", "in_time_other"};
    const char *classLabel[3] = {"all pairs", "both tracks in one TPC half (the weight)", "membrane-crossing or opposite-half tracks"};
    TH1D *inTime[3];
    for (int c = 0; c < 3; c++)
    {
        inTime[c] = new TH1D(histName[c], ";|v_{z} + 5 cm| [cm];In-time fraction", nVzBins, vzEdges);
        printf("\n%s (%s)\n|vz+5| [cm]   pairs   f_pairs  f_chance  f_TOF    in-time fraction\n", histName[c], classLabel[c]);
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
        }
    }

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("pileup_weight_vz%d.root", vzRange), "RECREATE");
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
    text.DrawLatex(0.05, 0.79, "w = same-half pair ? w_same_half(|v_{z}+5|) : 1");
    canvas->Print(Form("pileup_weight_vz%d.pdf", vzRange));
}
