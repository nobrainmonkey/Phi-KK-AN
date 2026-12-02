// Run from data_analysis/incoherent_bbc_veto_study/:   root -l -b -q bbc_phi.C
// (after bbc_rho.C, whose rho histograms are drawn for comparison)
//
// BBC veto study, part 3: the phi -> K+ K- sample itself.
//
// The analysis selection (as in ../skim_intime.C) is applied WITHOUT the BBC veto, and every
// unlike-sign pair is put into one of four BBC patterns:
//     0 neither side fired     1 East only     2 West only     3 both sides
//
//     veto "either side" (the analysis now):  the pair passes if pattern == 0
//     veto "both sides":                      the pair passes if pattern != 3
//
// Signal of a group of pairs = pileup-weighted count in the mass window - R x count outside,
// the sideband method of ../mass_fit_yield/yield_2d.C. R depends a little on the veto:
//     with the either-side veto:  R = 0.0870 coherent, 0.1372 incoherent  (the nominal analysis)
//     without a BBC veto:         R = 0.0978 coherent, 0.1504 incoherent  (the same fit on the
//                                 sample without the veto: results/<sample>/ run "no_bbc_veto")
// The second pair of values is also used for the both-sides veto (it keeps 96% of the no-veto
// sample) and for the groups of pairs with a fired BBC.
//
// What is made (text in output_phi/bbc_phi.txt, plots in output_phi/):
//   1. phi signal for the three vetoes against pair pT, and the fraction passing each veto
//      compared with rho (bbc_rho.C)                             -> phi_veto_vs_pt
//   2. the test of the correction: phi yield / veto efficiency from incoherent rho
//      (bbc_rho_fit.C) for the two vetoes, against the yield without a veto
//                                                                -> phi_corrected_yield
//   3. mass spectra of the three groups (neither, one side, both) -> phi_mass_by_pattern
//   4. the two BBC sides against the ZDC classes, as for rho      (text only, few pairs)
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

// Error of the fraction a / (a + b) for two independent signals with errors errA, errB.
double fractionErrorPhi(double a, double errA, double b, double errB)
{
    double sum = a + b;
    return std::hypot(b * errA, a * errB) / (sum * sum);
}

void bbc_phi(TString input_file = "../../data/phi-kk-mudst.root")
{
    gStyle->SetOptStat(0);
    TString outDir = "output_phi/";
    gSystem->mkdir(outDir, true);

    // ---------------------------------------------------------------------------------
    // Cuts (the nominal selection, as in ../skim_intime.C) and bins
    // ---------------------------------------------------------------------------------
    const double kaonMass = 0.493677;
    const double massLow = 2 * kaonMass, massHigh = 1.2;  // GeV/c^2, range of the mass fit
    const double windowLow = 1.00, windowHigh = 1.04;     // GeV/c^2, phi mass window
    const double vzCentre = -5, vzHalfWidth = 45, vrMax = 5;
    const int nHitsMin = 20;
    const double pairYMax = 0.5;
    const double cohPairPtMax = 0.1, cohChi2KKMax = 15;
    const double incPairPtMin = 0.3, incPairPtMax = 0.9, incChi2KKMax = 10, incChi2PiPiMin = 15;
    const double zdcFew = 200, zdcMany = 700;             // ADC, ZDC classes as in bbc_rho.C

    // sideband ratio R, [0] coherent, [1] incoherent (see the header)
    const double rVeto[2] = {0.0870, 0.1372};
    const double rNoVeto[2] = {0.0978, 0.1504};

    // veto efficiencies from rho (output_rho_fit/bbc_rho_fit.txt, yield without f_p)
    const double epsEitherCoherent = 0.8262, epsEitherCoherentErr = 0.0043;     // coherent rho, either-side veto
    const double epsEitherIncoherent = 0.6530, epsEitherIncoherentErr = 0.0322; // incoherent rho, either-side veto
    const double epsBothIncoherent = 0.9549, epsBothIncoherentErr = 0.0181;     // incoherent rho, both-sides veto

    // analysis bins of the two samples
    const int nBins[2] = {4, 7};
    double edges[2][8] = {{0, 0.03, 0.05, 0.065, 0.10, 0, 0, 0}, {0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9}};
    const char *sampleName[2] = {"coherent", "incoherent"};
    const char *className[3] = {"1n", "few", "many"};

    // ---------------------------------------------------------------------------------
    // Inputs: data, pileup weight, kaon PID shift (as in ../skim_intime.C)
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open("../../plots/events/pile_up/weights/pileup_weight_vz45.root");
    TH1D *wSameHalf = (TH1D *)weightFile->Get("w_same_half");
    TFile *calibrationFile = TFile::Open("../../plots/track/PID/nsigmakaon_mean_vs_p.root");
    TH1D *nSigmaKaonShift = (TH1D *)calibrationFile->Get("hMeanNSigmaKaon");
    double shiftPMin = nSigmaKaonShift->GetBinCenter(1);
    double shiftPMax = nSigmaKaonShift->GetBinCenter(nSigmaKaonShift->GetNbinsX());

    TFile *inputFile = TFile::Open(input_file, "READ");
    TTree *tree = (TTree *)inputFile->Get("uls_data");
    Double_t mass, pairPt, pairY, chi2PiPi, vx, vy, vz, pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2;
    UShort_t nHits1, nHits2, bbcEast, bbcWest, nCrossCm, nWestOnly, nEastOnly, zdcEast, zdcWest;
    UInt_t nPrimary;
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_x2pipi", &chi2PiPi);
    tree->SetBranchAddress("uls_pair_event_vx", &vx);
    tree->SetBranchAddress("uls_pair_event_vy", &vy);
    tree->SetBranchAddress("uls_pair_event_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nSigmaKaon1);
    tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nSigmaKaon2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_ZDC_UA_East", &zdcEast);
    tree->SetBranchAddress("uls_pair_ZDC_UA_West", &zdcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    // ---------------------------------------------------------------------------------
    // Sums of the pileup weight w and of w^2:
    //   [sample][pT bin][BBC pattern][0 mass window, 1 outside the window]
    //   incoherent only: [ZDC East class][ZDC West class][BBC pattern][window, outside]
    // ---------------------------------------------------------------------------------
    static double sumW[2][7][4][2], sumW2[2][7][4][2];
    static double zdcW[3][3][4][2], zdcW2[3][3][4][2];
    // incoherent mass spectra of the three groups: 0 neither, 1 one side, 2 both
    TH1D *hMass[3];
    const char *groupName[3] = {"neither BBC side fired", "one BBC side fired", "both BBC sides fired"};
    for (int g = 0; g < 3; g++)
    {
        hMass[g] = new TH1D(Form("hMass%d", g), ";M_{KK} [GeV/c^{2}];weighted pairs / 4 MeV/c^{2}", 55, 0.98, 1.20);
        hMass[g]->Sumw2();
    }

    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);

        // event and track cuts, no BBC veto
        if (nPrimary != 2) continue;
        if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
        if (std::hypot(vx, vy) > vrMax) continue;
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
        if (std::abs(pairY) >= pairYMax) continue;
        if (mass <= massLow || mass >= massHigh) continue;

        // sample
        int sample = -1;
        if (pairPt <= cohPairPtMax) sample = 0;
        if (pairPt > incPairPtMin && pairPt < incPairPtMax) sample = 1;
        if (sample < 0) continue;
        if (sample == 1 && chi2PiPi < incChi2PiPiMin) continue; // pion rejection, incoherent only

        // kaon PID: chi2 of the two shifted nSigmaKaon values
        double p1 = pt1 * std::cosh(eta1);
        double p2 = pt2 * std::cosh(eta2);
        if (p1 < shiftPMin) p1 = shiftPMin;
        if (p1 > shiftPMax) p1 = shiftPMax;
        if (p2 < shiftPMin) p2 = shiftPMin;
        if (p2 > shiftPMax) p2 = shiftPMax;
        double corrected1 = nSigmaKaon1 - nSigmaKaonShift->Interpolate(p1);
        double corrected2 = nSigmaKaon2 - nSigmaKaonShift->Interpolate(p2);
        double chi2KK = corrected1 * corrected1 + corrected2 * corrected2;
        if (chi2KK > (sample == 0 ? cohChi2KKMax : incChi2KKMax)) continue;

        // pileup weight
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        double w = 1;
        if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz - vzCentre)));

        // BBC pattern
        bool eastFired = bbcEast != 0;
        bool westFired = bbcWest != 0;
        int pattern = 0;
        if (eastFired && !westFired) pattern = 1;
        if (!eastFired && westFired) pattern = 2;
        if (eastFired && westFired) pattern = 3;

        // pT bin and mass region
        int bin = -1;
        for (int b = 0; b < nBins[sample]; b++)
            if (pairPt >= edges[sample][b] && pairPt <= edges[sample][b + 1]) bin = b;
        if (bin < 0) continue;
        int region = (mass > windowLow && mass < windowHigh) ? 0 : 1;

        sumW[sample][bin][pattern][region] += w;
        sumW2[sample][bin][pattern][region] += w * w;

        if (sample == 1)
        {
            int classEast = 0, classWest = 0;
            if (zdcEast >= zdcFew) classEast = 1;
            if (zdcEast >= zdcMany) classEast = 2;
            if (zdcWest >= zdcFew) classWest = 1;
            if (zdcWest >= zdcMany) classWest = 2;
            zdcW[classEast][classWest][pattern][region] += w;
            zdcW2[classEast][classWest][pattern][region] += w * w;

            int group = 1;
            if (pattern == 0) group = 0;
            if (pattern == 3) group = 2;
            hMass[group]->Fill(mass, w);
        }
    }

    FILE *out = fopen(outDir + "bbc_phi.txt", "w");
    fprintf(out, "# BBC veto study with phi -> K K, nominal selection without the BBC veto\n");
    fprintf(out, "# signal S = sum of w in the mass window - R x sum of w outside\n");
    fprintf(out, "# veto either side: pass = neither side fired.  veto both sides: pass = not both fired.\n");

    // ---------------------------------------------------------------------------------
    // 1. signal for the three vetoes against pT, and the pass fractions
    // ---------------------------------------------------------------------------------
    TGraphErrors *gEither[2], *gBoth[2];
    // totals of the two samples: [sample][0 either-side veto, 1 both-sides veto, 2 no veto], signal and error^2
    double total[2][3] = {{0, 0, 0}, {0, 0, 0}}, totalVar[2][3] = {{0, 0, 0}, {0, 0, 0}};
    double totalFired[2] = {0, 0}, totalFiredVar[2] = {0, 0}; // signal of the pairs with at least one side fired
    double totalBothFired[2] = {0, 0}, totalBothFiredVar[2] = {0, 0};
    static double binSignal[2][7][3], binError[2][7][3];
    for (int s = 0; s < 2; s++)
    {
        gEither[s] = new TGraphErrors();
        gBoth[s] = new TGraphErrors();
        fprintf(out, "\n1. %s\n%-15s | %-15s %-15s %-15s | %-17s %-17s\n", sampleName[s], "pT [GeV/c]", "S, veto either", "S, veto both", "S, no veto", "pass either-side",
                "pass both-sides");
        for (int b = 0; b < nBins[s]; b++)
        {
            // window and outside sums of: neither (pattern 0), one side (1 + 2), both (3)
            double win[3] = {sumW[s][b][0][0], sumW[s][b][1][0] + sumW[s][b][2][0], sumW[s][b][3][0]};
            double outside[3] = {sumW[s][b][0][1], sumW[s][b][1][1] + sumW[s][b][2][1], sumW[s][b][3][1]};
            double win2[3] = {sumW2[s][b][0][0], sumW2[s][b][1][0] + sumW2[s][b][2][0], sumW2[s][b][3][0]};
            double outside2[3] = {sumW2[s][b][0][1], sumW2[s][b][1][1] + sumW2[s][b][2][1], sumW2[s][b][3][1]};

            // either-side veto: the neither group with the R of the nominal analysis
            double sEither = win[0] - rVeto[s] * outside[0];
            double vEither = win2[0] + rVeto[s] * rVeto[s] * outside2[0];
            // no veto: all pairs with the R of the no-veto sample
            double sNone = (win[0] + win[1] + win[2]) - rNoVeto[s] * (outside[0] + outside[1] + outside[2]);
            double vNone = (win2[0] + win2[1] + win2[2]) + rNoVeto[s] * rNoVeto[s] * (outside2[0] + outside2[1] + outside2[2]);
            // both-sides veto: neither + one side, same R as no veto
            double sBoth = (win[0] + win[1]) - rNoVeto[s] * (outside[0] + outside[1]);
            double vBoth = (win2[0] + win2[1]) + rNoVeto[s] * rNoVeto[s] * (outside2[0] + outside2[1]);
            // the pairs rejected by each veto
            double sFired = sNone - sEither; // at least one side fired
            double vFired = (win2[1] + win2[2]) + rNoVeto[s] * rNoVeto[s] * (outside2[1] + outside2[2]);
            double sBothFired = win[2] - rNoVeto[s] * outside[2];
            double vBothFired = win2[2] + rNoVeto[s] * rNoVeto[s] * outside2[2];

            double passEither = sEither / sNone;
            double passEitherErr = fractionErrorPhi(sEither, std::sqrt(vEither), sFired, std::sqrt(vFired));
            double passBoth = sBoth / sNone;
            double passBothErr = fractionErrorPhi(sBoth, std::sqrt(vBoth), sBothFired, std::sqrt(vBothFired));

            double centre = 0.5 * (edges[s][b] + edges[s][b + 1]), halfWidth = 0.5 * (edges[s][b + 1] - edges[s][b]);
            gEither[s]->SetPoint(b, centre, passEither);
            gEither[s]->SetPointError(b, halfWidth, passEitherErr);
            gBoth[s]->SetPoint(b, centre, passBoth);
            gBoth[s]->SetPointError(b, halfWidth, passBothErr);
            fprintf(out, "%5.3f - %5.3f   | %6.1f +- %5.1f %6.1f +- %5.1f %6.1f +- %5.1f | %.3f +- %.3f    %.3f +- %.3f\n", edges[s][b], edges[s][b + 1], sEither, std::sqrt(vEither),
                    sBoth, std::sqrt(vBoth), sNone, std::sqrt(vNone), passEither, passEitherErr, passBoth, passBothErr);

            binSignal[s][b][0] = sEither;
            binSignal[s][b][1] = sBoth;
            binSignal[s][b][2] = sNone;
            binError[s][b][0] = std::sqrt(vEither);
            binError[s][b][1] = std::sqrt(vBoth);
            binError[s][b][2] = std::sqrt(vNone);
            total[s][0] += sEither;
            total[s][1] += sBoth;
            total[s][2] += sNone;
            totalVar[s][0] += vEither;
            totalVar[s][1] += vBoth;
            totalVar[s][2] += vNone;
            totalFired[s] += sFired;
            totalFiredVar[s] += vFired;
            totalBothFired[s] += sBothFired;
            totalBothFiredVar[s] += vBothFired;
        }
        fprintf(out, "%-15s | %6.1f +- %5.1f %6.1f +- %5.1f %6.1f +- %5.1f | %.3f +- %.3f    %.3f +- %.3f\n", "all bins", total[s][0], std::sqrt(totalVar[s][0]), total[s][1],
                std::sqrt(totalVar[s][1]), total[s][2], std::sqrt(totalVar[s][2]), total[s][0] / total[s][2],
                fractionErrorPhi(total[s][0], std::sqrt(totalVar[s][0]), totalFired[s], std::sqrt(totalFiredVar[s])), total[s][1] / total[s][2],
                fractionErrorPhi(total[s][1], std::sqrt(totalVar[s][1]), totalBothFired[s], std::sqrt(totalBothFiredVar[s])));
    }

    // ---------------------------------------------------------------------------------
    // 2. test of the correction: yield / efficiency from rho, against the yield without a veto
    // ---------------------------------------------------------------------------------
    fprintf(out, "\n2. phi yield corrected with the veto efficiency from rho (bbc_rho_fit.C); the error of the efficiency is given apart\n");
    fprintf(out, "coherent,   veto either side: %6.1f / %.4f = %6.1f +- %4.1f (stat) +- %4.1f (eff)   no veto: %6.1f +- %4.1f\n", total[0][0], epsEitherCoherent,
            total[0][0] / epsEitherCoherent, std::sqrt(totalVar[0][0]) / epsEitherCoherent, total[0][0] / epsEitherCoherent * epsEitherCoherentErr / epsEitherCoherent, total[0][2],
            std::sqrt(totalVar[0][2]));
    fprintf(out, "incoherent, veto either side: %6.1f / %.4f = %6.1f +- %4.1f (stat) +- %4.1f (eff)\n", total[1][0], epsEitherIncoherent, total[1][0] / epsEitherIncoherent,
            std::sqrt(totalVar[1][0]) / epsEitherIncoherent, total[1][0] / epsEitherIncoherent * epsEitherIncoherentErr / epsEitherIncoherent);
    fprintf(out, "incoherent, veto both sides : %6.1f / %.4f = %6.1f +- %4.1f (stat) +- %4.1f (eff)\n", total[1][1], epsBothIncoherent, total[1][1] / epsBothIncoherent,
            std::sqrt(totalVar[1][1]) / epsBothIncoherent, total[1][1] / epsBothIncoherent * epsBothIncoherentErr / epsBothIncoherent);
    fprintf(out, "incoherent, no veto         : %6.1f          = %6.1f +- %4.1f (stat)\n", total[1][2], total[1][2], std::sqrt(totalVar[1][2]));
    fprintf(out, "incoherent, as in the analysis now (either-side veto, coherent efficiency %.4f): %6.1f\n", epsEitherCoherent, total[1][0] / epsEitherCoherent);

    // ---------------------------------------------------------------------------------
    // 4. incoherent phi: the two BBC sides against the ZDC classes
    // ---------------------------------------------------------------------------------
    fprintf(out, "\n4. incoherent phi: BBC against the ZDC class of the two sides (signal with R = %.4f)\n", rNoVeto[1]);
    fprintf(out, "%-6s %-6s %8s | %-10s %-10s | %-15s %-10s\n", "ZDC E", "ZDC W", "S", "P(E fired)", "P(W fired)", "both, observed", "P(E)xP(W)");
    double sumObserved = 0, sumProduct = 0, sumVar = 0;
    for (int e = 0; e < 3; e++)
    {
        for (int w = 0; w < 3; w++)
        {
            double s[4], classTotal = 0;
            for (int k = 0; k < 4; k++)
            {
                s[k] = zdcW[e][w][k][0] - rNoVeto[1] * zdcW[e][w][k][1];
                classTotal += s[k];
            }
            double pE = (s[1] + s[3]) / classTotal;
            double pW = (s[2] + s[3]) / classTotal;
            fprintf(out, "%-6s %-6s %8.1f | %10.3f %10.3f | %15.3f %10.3f\n", className[e], className[w], classTotal, pE, pW, s[3] / classTotal, pE * pW);
            sumObserved += s[3] / total[1][2];
            sumProduct += pE * pW * classTotal / total[1][2];
            sumVar += (zdcW2[e][w][3][0] + rNoVeto[1] * rNoVeto[1] * zdcW2[e][w][3][1]) / (total[1][2] * total[1][2]);
        }
    }
    fprintf(out, "both sides fired, all classes: observed %.3f +- %.3f, expected if independent %.3f\n", sumObserved, std::sqrt(sumVar), sumProduct);
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Plots
    // ---------------------------------------------------------------------------------
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);

    // pass fractions against pT, phi points on the rho histograms of bbc_rho.C
    TFile *rhoFile = TFile::Open("output_rho/bbc_rho.root");
    TH1D *rhoEither = (TH1D *)rhoFile->Get("rho_eps_either_vs_pt");
    TH1D *rhoBoth = (TH1D *)rhoFile->Get("rho_eps_both_vs_pt");
    TCanvas *cPt = new TCanvas("cPt", "", 900, 650);
    cPt->SetLeftMargin(0.12);
    cPt->SetBottomMargin(0.12);
    TH1D *framePt = new TH1D("framePt", ";pair p_{T} [GeV/c];fraction passing the veto", 10, 0, 0.9);
    framePt->GetYaxis()->SetRangeUser(0.3, 1.35);
    framePt->Draw();
    rhoEither->SetLineColor(kBlack);
    rhoEither->SetFillColorAlpha(kBlack, 0.25);
    rhoBoth->SetLineColor(kRed + 1);
    rhoBoth->SetFillColorAlpha(kRed + 1, 0.25);
    rhoEither->Draw("E2 SAME");
    rhoBoth->Draw("E2 SAME");
    for (int s = 0; s < 2; s++)
    {
        gEither[s]->SetMarkerStyle(20);
        gEither[s]->SetMarkerColor(kBlack);
        gEither[s]->SetLineColor(kBlack);
        gBoth[s]->SetMarkerStyle(21);
        gBoth[s]->SetMarkerColor(kRed + 1);
        gBoth[s]->SetLineColor(kRed + 1);
        gEither[s]->Draw("P SAME");
        gBoth[s]->Draw("P SAME");
    }
    TLegend *legPt = new TLegend(0.15, 0.14, 0.75, 0.32);
    legPt->SetBorderSize(0);
    legPt->AddEntry(gBoth[1], "#phi, veto only if both sides fired", "pe");
    legPt->AddEntry(gEither[1], "#phi, veto if either side fired (analysis now)", "pe");
    legPt->AddEntry(rhoBoth, "#rho^{0}, both-sides veto (ULS #minus LS count)", "f");
    legPt->AddEntry(rhoEither, "#rho^{0}, either-side veto (ULS #minus LS count)", "f");
    legPt->Draw();
    text.DrawLatex(0.12, 0.92, "#phi #rightarrow K^{+}K^{-}, sideband subtracted: BBC veto against pair p_{T}");
    cPt->Print(outDir + "phi_veto_vs_pt.png");
    cPt->Print(outDir + "phi_veto_vs_pt.pdf");

    // corrected yield of every incoherent bin, relative to the yield without a veto
    TCanvas *cYield = new TCanvas("cYield", "", 900, 650);
    cYield->SetLeftMargin(0.12);
    cYield->SetBottomMargin(0.12);
    TH1D *frameYield = new TH1D("frameYield", ";pair p_{T} [GeV/c];corrected #phi yield / yield without BBC veto", 10, 0.3, 0.9);
    frameYield->GetYaxis()->SetRangeUser(0.4, 1.8);
    frameYield->Draw();
    TLine *one = new TLine(0.3, 1, 0.9, 1);
    one->SetLineStyle(2);
    one->Draw();
    TGraphErrors *gNow = new TGraphErrors(), *gEitherCorrected = new TGraphErrors(), *gBothCorrected = new TGraphErrors();
    for (int b = 0; b < nBins[1]; b++)
    {
        double centre = 0.5 * (edges[1][b] + edges[1][b + 1]);
        double passEither = gEither[1]->GetPointY(b), passEitherErr = gEither[1]->GetErrorY(b);
        double passBoth = gBoth[1]->GetPointY(b), passBothErr = gBoth[1]->GetErrorY(b);
        gNow->SetPoint(b, centre - 0.012, passEither / epsEitherCoherent);
        gNow->SetPointError(b, 0, passEitherErr / epsEitherCoherent);
        gEitherCorrected->SetPoint(b, centre, passEither / epsEitherIncoherent);
        gEitherCorrected->SetPointError(b, 0, passEitherErr / epsEitherIncoherent);
        gBothCorrected->SetPoint(b, centre + 0.012, passBoth / epsBothIncoherent);
        gBothCorrected->SetPointError(b, 0, passBothErr / epsBothIncoherent);
    }
    gNow->SetMarkerStyle(24);
    gNow->SetMarkerColor(kGray + 2);
    gNow->SetLineColor(kGray + 2);
    gEitherCorrected->SetMarkerStyle(20);
    gEitherCorrected->SetMarkerColor(kBlack);
    gEitherCorrected->SetLineColor(kBlack);
    gBothCorrected->SetMarkerStyle(21);
    gBothCorrected->SetMarkerColor(kRed + 1);
    gBothCorrected->SetLineColor(kRed + 1);
    gNow->Draw("P SAME");
    gEitherCorrected->Draw("P SAME");
    gBothCorrected->Draw("P SAME");
    TLegend *legYield = new TLegend(0.15, 0.70, 0.88, 0.88);
    legYield->SetBorderSize(0);
    legYield->AddEntry(gBothCorrected, Form("veto both sides, #varepsilon = %.3f (incoherent #rho^{0})", epsBothIncoherent), "pe");
    legYield->AddEntry(gEitherCorrected, Form("veto either side, #varepsilon = %.3f (incoherent #rho^{0})", epsEitherIncoherent), "pe");
    legYield->AddEntry(gNow, Form("veto either side, #varepsilon = %.3f (coherent #rho^{0}), analysis now", epsEitherCoherent), "pe");
    legYield->Draw();
    text.DrawLatex(0.12, 0.92, "Incoherent #phi: does the #rho^{0} efficiency bring the yield back?");
    cYield->Print(outDir + "phi_corrected_yield.png");
    cYield->Print(outDir + "phi_corrected_yield.pdf");

    // mass spectra of the three groups
    TCanvas *cMass = new TCanvas("cMass", "", 1800, 600);
    cMass->Divide(3, 1);
    for (int g = 0; g < 3; g++)
    {
        cMass->cd(g + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetBottomMargin(0.12);
        hMass[g]->SetMarkerStyle(20);
        hMass[g]->SetMarkerSize(0.8);
        hMass[g]->SetLineColor(kBlack);
        hMass[g]->SetMinimum(0);
        hMass[g]->SetMaximum(1.4 * hMass[g]->GetMaximum());
        hMass[g]->Draw("E1");
        TBox *window = new TBox(windowLow, 0, windowHigh, hMass[g]->GetMaximum());
        window->SetFillColorAlpha(kAzure + 2, 0.12);
        window->Draw();
        text.DrawLatex(0.13, 0.92, Form("Incoherent #phi candidates: %s", groupName[g]));
    }
    cMass->Print(outDir + "phi_mass_by_pattern.png");
    cMass->Print(outDir + "phi_mass_by_pattern.pdf");

    printf("wrote %sbbc_phi.txt and the plots\n", outDir.Data());
}
