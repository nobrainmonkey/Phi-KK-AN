// Run from plots/events/pile_up:  root -l -b -q in_time_fraction.C
// In-time fraction of coherent rho -> pi pi pairs from the ZDC vertex, step by step.
//
// The ZDC vertex is the z of the collision that FIRED THE TRIGGER (from the east-west ZDC
// timing). An in-time pair comes from that collision, so its TPC vz agrees with the ZDC
// vertex. A pileup pair comes from another bunch crossing, so it agrees only by chance.
//
//   Step 1: select pairs with a valid ZDC vertex
//   Step 2: calibrate ZDC vertex (raw units) -> cm with TOF-matched (= in-time) pairs
//   Step 3: residual = ZDC vertex [cm] - TPC vz; a pair "follows" if |residual| < window
//   Step 4: in each |vz + 5| bin
//             f_TOF    = fraction of TOF pairs that follow     (pass rate of in-time pairs)
//             f_all    = fraction of all pairs that follow     (what we observe)
//             f_chance = fraction that follow with a random ZDC vertex from another event
//                        (pass rate of a pair whose ZDC vertex is unrelated, like pileup)
//           f_all = x * f_TOF + (1 - x) * f_chance  =>  x = (f_all - f_chance) / (f_TOF - f_chance)
//           x is the in-time fraction of the bin.
// Output: in_time_fraction.pdf (8 pages: ZDC vertex vs vz, calibration, residual and window,
//         pass fraction vs vz, pass rates per |vz + 5| bin, in-time fraction, and the pass
//         rates and in-time fraction split by vertex topology).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TRandom3.h"
#include <cmath>
#include <cstdio>
#include <vector>

void in_time_fraction(TString input_file = "../../../data/rho_pipi_mudst.root")
{
    // Coherent rho selection.
    double massMin = 0.6, massMax = 0.95; // GeV/c^2
    double pairPtMax = 0.1;               // GeV/c
    double yMax = 1.0;
    double nSigmaPionMax = 3;
    int nHitsMin = 20;
    double vzMax = 100, vrMax = 5; // cm
    double vzCentre = -5;          // cm, centre of the luminous region

    TFile *file = TFile::Open(input_file, "READ");
    TTree *tree = (TTree *)file->Get("uls_data");

    Double_t pairPt = 0, pairY = 0, mass = 0, vx = 0, vy = 0, vz = 0, nsp1 = 0, nsp2 = 0;
    UShort_t bbcEast = 0, bbcWest = 0, nhits1 = 0, nhits2 = 0;
    UInt_t nPrimary = 0;
    Int_t nTofMatched = 0;
    Float_t zdcVertex = 0;
    UShort_t nCrossCm = 0, nWestOnly = 0, nEastOnly = 0; // vertex topology counters
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_vx", &vx);
    tree->SetBranchAddress("uls_phi_vy", &vy);
    tree->SetBranchAddress("uls_phi_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_nsigma_pion", &nsp1);
    tree->SetBranchAddress("uls_kaon2_nsigma_pion", &nsp2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nhits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nhits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_n_tof_matched", &nTofMatched);
    tree->SetBranchAddress("uls_pair_event_zdc_vertex_z", &zdcVertex);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    // ---- Step 1: selected pairs with a valid ZDC vertex (not the -999 placeholder, inside
    // +-1500 raw units). Keep TPC vz, ZDC vertex, the TOF flag and the topology of each pair.
    // Topology: a pileup pair is shifted in z in opposite directions in the two TPC halves, so
    // it only keeps a common vertex when both tracks stay in one half ("same half"). Pairs with
    // a membrane-crossing track or one track in each half cannot be pileup.
    std::vector<double> pairVz, pairZdc;
    std::vector<int> pairTof, pairSameHalf;
    long nSelected = 0;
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
        if (!(passBBC && passMultiplicity && passVertex && passPion && passHits && passMass && passPairPt && passY))
            continue;
        nSelected++;
        bool validZdc = std::abs(zdcVertex + 999) > 0.5 && std::abs(zdcVertex) < 1500;
        if (!validZdc)
            continue;
        pairVz.push_back(vz);
        pairZdc.push_back(zdcVertex);
        pairTof.push_back(nTofMatched >= 1);
        bool crossing = nCrossCm > 0;                    // a track crosses the membrane
        bool oppositeHalf = nWestOnly > 0 && nEastOnly > 0; // one track only west, one only east
        pairSameHalf.push_back(!crossing && !oppositeHalf);
    }
    long nValid = pairVz.size();
    printf("Step 1: %ld selected pairs, %ld with a valid ZDC vertex\n", nSelected, nValid);

    // ---- Step 2: calibration. For TOF pairs (in time) the ZDC vertex is a straight line in
    // the TPC vz: zdc = a + b * vz. Fit the profile near the centre.
    TProfile *profile = new TProfile("profile", ";TPC v_{z} [cm];ZDC vertex [raw units]", 18, -50, 40);
    for (long i = 0; i < nValid; i++)
        if (pairTof[i])
            profile->Fill(pairVz[i], pairZdc[i]);
    TF1 *line = new TF1("line", "pol1", -50, 40);
    profile->Fit(line, "Q0R");
    double a = line->GetParameter(0), b = line->GetParameter(1);
    printf("Step 2: ZDC vertex = %.1f + %.3f * vz\n", a, b);

    // ---- Step 3: residual in cm. TOF pairs peak at 0 (they follow). The window is 2 sigma
    // of the TOF peak.
    TH1D *residualTof = new TH1D("residual_tof", ";ZDC vertex [cm] - TPC v_{z} [cm];Fraction of pairs", 100, -200, 200);
    TH1D *residualNoTof = new TH1D("residual_notof", ";ZDC vertex [cm] - TPC v_{z} [cm];Fraction of pairs", 100, -200, 200);
    for (long i = 0; i < nValid; i++)
    {
        double residual = (pairZdc[i] - a) / b - pairVz[i];
        if (pairTof[i])
            residualTof->Fill(residual);
        else
            residualNoTof->Fill(residual);
    }
    TF1 *core = new TF1("core", "gaus", -40, 40);
    residualTof->Fit(core, "Q0R");
    double sigma = core->GetParameter(2);
    double window = 2 * sigma;
    printf("Step 3: residual sigma %.1f cm, window %.1f cm\n", sigma, window);

    // ---- Step 4: f_TOF, f_all, f_chance per |vz + 5| bin, then the in-time fraction.
    // f_chance: for each pair, take the ZDC vertex of 10 random TOF pairs (other events) and
    // count how often it follows this pair's vz by accident.
    std::vector<double> pool;
    for (long i = 0; i < nValid; i++)
        if (pairTof[i])
            pool.push_back(pairZdc[i]);

    const int nBins = 10;
    TH1D *nTof = new TH1D("n_tof", "", nBins, 0, 100);
    TH1D *followTof = new TH1D("follow_tof", "", nBins, 0, 100);
    TH1D *nAll = new TH1D("n_all", "", nBins, 0, 100);
    TH1D *followAll = new TH1D("follow_all", "", nBins, 0, 100);
    TH1D *nDraw = new TH1D("n_draw", "", nBins, 0, 100);
    TH1D *followChance = new TH1D("follow_chance", "", nBins, 0, 100);
    // Profiles of the pass flag (0 or 1) versus TPC vz: the mean of a 0/1 variable is the
    // fraction of pairs on the diagonal of page 1, so nothing averages out.
    TProfile *followsTof = new TProfile("follows_tof", ";TPC v_{z} [cm];Fraction that follows", 20, -100, 100);
    TProfile *followsNoTof = new TProfile("follows_notof", "", 20, -100, 100);
    TProfile *followsRandom = new TProfile("follows_random", "", 20, -100, 100);
    // The same counts split by topology (index 0 = same half, 1 = crossing / opposite halves).
    // f_TOF stays the one of all TOF pairs: it measures the ZDC, not the tracks.
    TH1D *nTopo[2], *followTopo[2], *nDrawTopo[2], *followChanceTopo[2];
    for (int t = 0; t < 2; t++)
    {
        nTopo[t] = new TH1D(Form("n_topo_%d", t), "", nBins, 0, 100);
        followTopo[t] = new TH1D(Form("follow_topo_%d", t), "", nBins, 0, 100);
        nDrawTopo[t] = new TH1D(Form("n_draw_topo_%d", t), "", nBins, 0, 100);
        followChanceTopo[t] = new TH1D(Form("follow_chance_topo_%d", t), "", nBins, 0, 100);
    }
    TRandom3 random(1);
    for (long i = 0; i < nValid; i++)
    {
        double distance = std::abs(pairVz[i] - vzCentre);
        bool follows = std::abs((pairZdc[i] - a) / b - pairVz[i]) < window;
        nAll->Fill(distance);
        followAll->Fill(distance, follows);
        if (pairTof[i])
        {
            nTof->Fill(distance);
            followTof->Fill(distance, follows);
            followsTof->Fill(pairVz[i], follows);
        }
        else
            followsNoTof->Fill(pairVz[i], follows);
        int t = pairSameHalf[i] ? 0 : 1;
        nTopo[t]->Fill(distance);
        followTopo[t]->Fill(distance, follows);
        for (int d = 0; d < 10; d++)
        {
            double randomZdc = pool[(long)(random.Rndm() * pool.size())];
            bool followsByChance = std::abs((randomZdc - a) / b - pairVz[i]) < window;
            nDraw->Fill(distance);
            followChance->Fill(distance, followsByChance);
            followsRandom->Fill(pairVz[i], followsByChance);
            nDrawTopo[t]->Fill(distance);
            followChanceTopo[t]->Fill(distance, followsByChance);
        }
    }

    // In-time fraction per topology, same formula.
    TH1D *fAllTopo[2], *inTimeTopo[2];
    const char *topoNames[2] = {"same half", "crossing / opposite"};
    printf("\nTopology split\n|vz+5| [cm]   same half: pairs  f_all  f_chance  in-time      |  crossing / opposite: pairs  f_all  f_chance  in-time\n");
    for (int t = 0; t < 2; t++)
    {
        fAllTopo[t] = new TH1D(Form("f_all_topo_%d", t), "", nBins, 0, 100);
        inTimeTopo[t] = new TH1D(Form("in_time_topo_%d", t), ";|v_{z} + 5| [cm];In-time fraction", nBins, 0, 100);
    }
    for (int k = 1; k <= nBins; k++)
    {
        double tofRate = followTof->GetBinContent(k) / nTof->GetBinContent(k);
        printf("%3.0f-%-3.0f    ", (k - 1) * 10., k * 10.);
        for (int t = 0; t < 2; t++)
        {
            double n = nTopo[t]->GetBinContent(k);
            if (n == 0)
            {
                printf("        -                                 |");
                continue;
            }
            double allRate = followTopo[t]->GetBinContent(k) / n;
            double chanceRate = followChanceTopo[t]->GetBinContent(k) / nDrawTopo[t]->GetBinContent(k);
            double x = (allRate - chanceRate) / (tofRate - chanceRate);
            double error = sqrt(std::max(allRate * (1 - allRate), 0.25 / n) / n) / (tofRate - chanceRate);
            fAllTopo[t]->SetBinContent(k, allRate);
            inTimeTopo[t]->SetBinContent(k, x);
            inTimeTopo[t]->SetBinError(k, error);
            printf("          %6.0f  %.3f  %.3f     %.3f +- %.3f  |", n, allRate, chanceRate, x, error);
        }
        printf("\n");
    }

    TH1D *fTof = new TH1D("f_tof", ";|v_{z} + 5| [cm];Fraction that follows", nBins, 0, 100);
    TH1D *fAll = new TH1D("f_all", "", nBins, 0, 100);
    TH1D *fChance = new TH1D("f_chance", "", nBins, 0, 100);
    TH1D *inTime = new TH1D("in_time", ";|v_{z} + 5| [cm];In-time fraction", nBins, 0, 100);
    printf("\nStep 4\n|vz+5| [cm]   pairs   f_TOF   f_all   f_chance   in-time = (f_all - f_chance) / (f_TOF - f_chance)\n");
    for (int k = 1; k <= nBins; k++)
    {
        double tofRate = followTof->GetBinContent(k) / nTof->GetBinContent(k);
        double allRate = followAll->GetBinContent(k) / nAll->GetBinContent(k);
        double chanceRate = followChance->GetBinContent(k) / nDraw->GetBinContent(k);
        double x = (allRate - chanceRate) / (tofRate - chanceRate);
        // Statistical error: binomial on f_all, divided by (f_TOF - f_chance).
        double error = sqrt(allRate * (1 - allRate) / nAll->GetBinContent(k)) / (tofRate - chanceRate);
        fTof->SetBinContent(k, tofRate);
        fAll->SetBinContent(k, allRate);
        fChance->SetBinContent(k, chanceRate);
        inTime->SetBinContent(k, x);
        inTime->SetBinError(k, error);
        printf("%3.0f-%-3.0f      %6.0f   %.3f   %.3f   %.3f      %.3f +- %.3f\n", fTof->GetBinLowEdge(k),
               fTof->GetBinLowEdge(k) + 10, nAll->GetBinContent(k), tofRate, allRate, chanceRate, x, error);
    }

    // ---- Plots, one page per step.
    gStyle->SetOptStat(0);
    TCanvas *c = new TCanvas("c", "", 800, 600);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.035);

    // Page 1: ZDC vertex vs TPC vz, TOF and no TOF, with the calibration line. In-time pairs
    // lie on the line; pileup pairs keep a ZDC vertex in the luminous region while their TPC
    // vz is shifted, so they spread horizontally.
    TH2D *zdcVsVzTof = new TH2D("zdc_vs_vz_tof", "TOF-matched;TPC v_{z} [cm];ZDC vertex [raw units]", 40, -100, 100, 60, -1500, 1500);
    TH2D *zdcVsVzNoTof = new TH2D("zdc_vs_vz_notof", "no TOF match;TPC v_{z} [cm];ZDC vertex [raw units]", 40, -100, 100, 60, -1500, 1500);
    for (long i = 0; i < nValid; i++)
    {
        if (pairTof[i])
            zdcVsVzTof->Fill(pairVz[i], pairZdc[i]);
        else
            zdcVsVzNoTof->Fill(pairVz[i], pairZdc[i]);
    }
    TF1 *lineFull = new TF1("line_full", "pol1", -100, 100);
    lineFull->SetParameters(a, b);
    lineFull->SetLineColor(kRed + 1);
    lineFull->SetLineStyle(2);
    TCanvas *c2d = new TCanvas("c2d", "", 1400, 600);
    c2d->Divide(2, 1);
    c2d->cd(1);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.13);
    gPad->SetLogz(); // log z: the off-diagonal pileup is a small population
    zdcVsVzTof->Draw("COLZ");
    lineFull->Draw("SAME");
    c2d->cd(2);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.13);
    gPad->SetLogz();
    zdcVsVzNoTof->Draw("COLZ");
    lineFull->Draw("SAME");
    c2d->Print("in_time_fraction.pdf(");

    // Page 2: calibration.
    c->cd();
    profile->SetMarkerStyle(20);
    profile->Draw("E1");
    line->SetLineColor(kRed + 1);
    line->Draw("SAME");
    text.DrawLatex(0.14, 0.84, "Step 2: TOF-matched pairs");
    text.DrawLatex(0.14, 0.79, Form("ZDC vertex = %.1f + %.3f v_{z}", a, b));
    c->Print("in_time_fraction.pdf");

    // Page 3: residuals, TOF vs no TOF, each normalized to unit area, with the Gaussian fit of
    // the TOF core (step 3) that sets sigma and the window. The fit was made on the
    // unnormalized histogram, so its height is scaled by the same factor.
    double integralTof = residualTof->Integral();
    residualTof->Scale(1. / integralTof);
    residualNoTof->Scale(1. / residualNoTof->Integral());
    TF1 *coreDraw = new TF1("core_draw", "gaus", -40, 40);
    coreDraw->SetParameters(core->GetParameter(0) / integralTof, core->GetParameter(1), sigma);
    coreDraw->SetLineColor(kBlue + 1);
    coreDraw->SetLineWidth(2);
    residualTof->SetLineColor(kBlack);
    residualNoTof->SetLineColor(kRed + 1);
    residualTof->SetMaximum(1.3 * residualTof->GetMaximum());
    residualTof->Draw("HIST");
    residualNoTof->Draw("HIST SAME");
    coreDraw->Draw("SAME");
    TLine *lineLow = new TLine(-window, 0, -window, residualTof->GetMaximum() / 1.3);
    TLine *lineHigh = new TLine(window, 0, window, residualTof->GetMaximum() / 1.3);
    lineLow->SetLineStyle(2);
    lineHigh->SetLineStyle(2);
    lineLow->Draw();
    lineHigh->Draw();
    TLegend *legResidual = new TLegend(0.62, 0.74, 0.88, 0.88);
    legResidual->SetBorderSize(0);
    legResidual->AddEntry(residualTof, "TOF-matched", "l");
    legResidual->AddEntry(residualNoTof, "no TOF match", "l");
    legResidual->AddEntry(coreDraw, "Gaussian fit, TOF core", "l");
    legResidual->Draw();
    text.DrawLatex(0.14, 0.84, Form("Step 3: TOF core #sigma = %.1f cm", sigma));
    text.DrawLatex(0.14, 0.79, Form("follows: |residual| < 2#sigma = %.0f cm (dashed)", window));
    c->Print("in_time_fraction.pdf");

    // Page 4: the 1D version of page 1. Fraction of pairs whose ZDC vertex follows their TPC
    // vz (within the window of page 3), for TOF and no-TOF pairs, and for a random ZDC vertex
    // (the level of pure pileup).
    followsTof->SetMinimum(0);
    followsTof->SetMaximum(1);
    followsTof->SetMarkerStyle(20);
    followsTof->SetMarkerColor(kBlack);
    followsTof->SetLineColor(kBlack);
    followsNoTof->SetMarkerStyle(24);
    followsNoTof->SetMarkerColor(kRed + 1);
    followsNoTof->SetLineColor(kRed + 1);
    followsRandom->SetLineColor(kBlue + 1);
    followsRandom->SetLineStyle(2);
    followsRandom->SetLineWidth(2);
    followsTof->Draw("E1");
    followsNoTof->Draw("E1 SAME");
    followsRandom->Draw("HIST SAME");
    TLegend *legFollows = new TLegend(0.60, 0.74, 0.88, 0.88);
    legFollows->SetBorderSize(0);
    legFollows->AddEntry(followsTof, "TOF-matched", "lp");
    legFollows->AddEntry(followsNoTof, "no TOF match", "lp");
    legFollows->AddEntry(followsRandom, "random ZDC vertex", "l");
    legFollows->Draw();
    text.DrawLatex(0.14, 0.84, Form("|ZDC vertex - TPC v_{z}| < %.0f cm", window));
    c->Print("in_time_fraction.pdf");

    // Page 5: the three pass rates.
    fTof->SetMinimum(0);
    fTof->SetMaximum(1);
    fTof->SetLineColor(kBlack);
    fTof->SetMarkerStyle(20);
    fAll->SetLineColor(kRed + 1);
    fAll->SetMarkerColor(kRed + 1);
    fAll->SetMarkerStyle(21);
    fChance->SetLineColor(kBlue + 1);
    fChance->SetMarkerColor(kBlue + 1);
    fChance->SetMarkerStyle(22);
    fTof->Draw("P");
    fAll->Draw("P SAME");
    fChance->Draw("P SAME");
    TLegend *legRates = new TLegend(0.50, 0.70, 0.88, 0.88);
    legRates->SetBorderSize(0);
    legRates->AddEntry(fTof, "f_{TOF}: in-time pairs", "p");
    legRates->AddEntry(fAll, "f_{all}: all pairs", "p");
    legRates->AddEntry(fChance, "f_{chance}: random ZDC vertex", "p");
    legRates->Draw();
    text.DrawLatex(0.14, 0.84, "Step 4: pass rates");
    text.DrawLatex(0.14, 0.79, Form("|ZDC vertex - TPC v_{z}| < 2#sigma = %.0f cm", window));
    c->Print("in_time_fraction.pdf");

    // Page 6: in-time fraction.
    inTime->SetMinimum(0);
    inTime->SetMaximum(1.2);
    inTime->SetMarkerStyle(20);
    inTime->Draw("E1");
    TLine *one = new TLine(0, 1, 100, 1);
    one->SetLineStyle(2);
    one->Draw();
    text.DrawLatex(0.14, 0.84, "in time = (f_{all} - f_{chance}) / (f_{TOF} - f_{chance})");
    c->Print("in_time_fraction.pdf");

    // Page 7: pass rates split by topology. f_TOF and the random-vertex level are the same for
    // both; the observed f_all of the crossing / opposite-half pairs stays near f_TOF.
    fTof->Draw("P");
    fChance->Draw("P SAME");
    fAllTopo[0]->SetMarkerStyle(21);
    fAllTopo[0]->SetMarkerColor(kRed + 1);
    fAllTopo[1]->SetMarkerStyle(25);
    fAllTopo[1]->SetMarkerColor(kGreen + 2);
    fAllTopo[0]->Draw("P SAME");
    fAllTopo[1]->Draw("P SAME");
    TLegend *legTopoRates = new TLegend(0.55, 0.32, 0.88, 0.54); // below the f_TOF points
    legTopoRates->SetBorderSize(0);
    legTopoRates->AddEntry(fTof, "f_{TOF}: in-time pairs", "p");
    legTopoRates->AddEntry(fAllTopo[0], "f_{all}: same half", "p");
    legTopoRates->AddEntry(fAllTopo[1], "f_{all}: crossing / opposite", "p");
    legTopoRates->AddEntry(fChance, "f_{chance}: random ZDC vertex", "p");
    legTopoRates->Draw();
    text.DrawLatex(0.14, 0.84, "Topology split: pass rates");
    text.DrawLatex(0.14, 0.79, Form("|ZDC vertex - TPC v_{z}| < 2#sigma = %.0f cm", window));
    c->Print("in_time_fraction.pdf");

    // Page 8: in-time fraction per topology, with all pairs (page 6) for comparison.
    inTimeTopo[0]->SetMinimum(0);
    inTimeTopo[0]->SetMaximum(1.3);
    inTimeTopo[0]->SetMarkerStyle(21);
    inTimeTopo[0]->SetMarkerColor(kRed + 1);
    inTimeTopo[0]->SetLineColor(kRed + 1);
    inTimeTopo[1]->SetMarkerStyle(25);
    inTimeTopo[1]->SetMarkerColor(kGreen + 2);
    inTimeTopo[1]->SetLineColor(kGreen + 2);
    inTime->SetMarkerStyle(24);
    inTimeTopo[0]->Draw("E1");
    inTimeTopo[1]->Draw("E1 SAME");
    inTime->Draw("E1 SAME");
    one->Draw();
    TLegend *legTopo = new TLegend(0.14, 0.15, 0.50, 0.33); // empty lower-left corner
    legTopo->SetBorderSize(0);
    legTopo->AddEntry(inTimeTopo[0], "same half", "lp");
    legTopo->AddEntry(inTimeTopo[1], "crossing / opposite halves", "lp");
    legTopo->AddEntry(inTime, "all pairs", "lp");
    legTopo->Draw();
    text.DrawLatex(0.14, 0.84, "Topology split: in-time fraction");
    c->Print("in_time_fraction.pdf)");
}
