// Run from plots/efficiency/:   root -l -b -q bbc_study_figures.C
//
// FIGURES OF THE BBC VETO STUDY for the analysis note, in the note style. The study itself is
// data_analysis/incoherent_bbc_veto_study/ (bbc_rho.C, bbc_rho_background.C, bbc_phi.C); this macro repeats
// its counting with rho0 -> pi+ pi- and draws it, and takes the phi yields from the chain.
// The Soding fits that give eps_BBC of the incoherent chain are already drawn in the note style by step 8:
// results/incoherent/output/nominal/bbc_efficiency/BBC_veto_{pre,post,rejected,compare,eff_mass,eff_rapidity}.pdf
//
// BBC pattern of an event: neither side fired, East only, West only, both sides.
//     veto "either side" (coherent analysis):  pass = neither side fired
//     veto "both sides"  (incoherent analysis): pass = not both sides fired
//
// rho selection (as bbc_rho.C): exactly 2 primary tracks, |vz + 5| <= 45 cm, vr <= 5 cm, |nSigmaPion| < 3 on both
// tracks, at least one TOF-matched track, |pair y| < 0.5; counts are ULS - LS in 0.60 < M < 0.95 GeV/c^2.
// Regions: coherent pair pT < 0.1 GeV/c, incoherent 0.3 < pair pT < 0.9 GeV/c.
// ZDC class of one side from its ADC sum (the single-neutron peak is near 130): "1n" < 200, "few" 200-700, "many" >= 700.
//
// Writes, in this folder:
//   bbc_zdc_adc.pdf                   ZDC ADC sum of one side for incoherent rho, with the boundaries of the neutron classes
//   bbc_rho_pass_vs_pt.pdf            fraction of rho passing the two vetoes against pair pT
//   bbc_rho_pass_vs_rate.pdf          the same against the ZDC coincidence rate (a random veto would fall with the rate)
//   bbc_fired_vs_zdc_coherent.pdf     how often a BBC side fires, against the ZDC class of the same side and of the other side
//   bbc_fired_vs_zdc_incoherent.pdf
//   bbc_both_vs_product.pdf           both sides fired: observed against P(East) x P(West), in the nine ZDC classes
//   bbc_phi_pass_vs_pt.pdf            incoherent phi: yield with a veto / yield without, against pair pT, with rho
//   bbc_phi_pass_vs_pt_coherent.pdf   the same for the coherent phi
//   bbc_rho_mass_coherent.pdf         pi pi mass, ULS, LS and ULS - LS, no BBC veto
//   bbc_rho_mass_incoherent.pdf
//   bbc_rho_ls_fraction_vs_pt.pdf     LS / ULS in the rho window and the low-mass plateau, against pair pT, no BBC veto
//   bbc_study_figures.txt             the numbers of the plots
//
// Reads   ../../data/rho_pipi_mudst.root     trees uls_data, ls_data
//         ../../results/incoherent/output/{nominal, bbc_either_side, no_bbc_veto}/yield_2d/yield_2d.root    proj_pt_sub
//         ../../results/coherent/output/{nominal, bbc_both_sides, no_bbc_veto}/yield_2d/yield_2d.root       proj_pt_sub
#include "../NoteStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include <cmath>
#include <cstdio>

// Error of the fraction a / (a + b) for two independent counts a, b with variances varA, varB
double fractionError(double a, double varA, double b, double varB)
{
    double sum = a + b;
    return std::sqrt(b * b * varA + a * a * varB) / (sum * sum);
}

void bbc_study_figures()
{
    setNoteStyle();
    FILE *out = fopen("bbc_study_figures.txt", "w");

    // ---------------------------------------------------------------------------------
    // Cuts and bins
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm
    const double nSigmaPionMax = 3;
    const double pairYMax = 0.5;
    const double massLow = 0.60, massHigh = 0.95; // GeV/c^2, rho window
    const double zdcFew = 200, zdcMany = 700;     // ADC, class boundaries
    const int nPt = 12;                           // fine below 0.3, then the 7 bins of the incoherent phi analysis
    double ptEdges[nPt + 1] = {0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9};
    const int nRate = 4;
    double rateEdges[nRate + 1] = {1.0, 2.5, 3.0, 3.5, 5.0}; // ZDC coincidence rate [kHz]
    const char *className[3] = {"1n", "few", "many"};
    const char *regionName[2] = {"coherent", "incoherent"};
    const char *regionLine[2] = {"p_{T}^{#pi#pi} < 0.1 GeV/c", "0.3 < p_{T}^{#pi#pi} < 0.9 GeV/c"};

    // Counters: [sign: 0 uls, 1 ls] ... [pattern: 0 neither, 1 East only, 2 West only, 3 both]
    static double countPt[2][nPt][4];
    static double countRate[2][2][nRate][4];
    static double countZdc[2][2][3][3][4]; // [sign][region][ZDC East class][ZDC West class][pattern]
    // low-mass plateau (0.50-0.60) and peak (0.70-0.85), without mass window: [sign][pT bin]
    static double countLow[2][nPt], countPeak[2][nPt];
    TH1D *massHist[2][2]; // [sign][region], no BBC veto
    TH1D *zdcAdc[2][2];   // [region][0 East, 1 West]: ZDC ADC sum of the pairs in the rho window, ULS - LS
    for (int r = 0; r < 2; r++)
        for (int side = 0; side < 2; side++)
        {
            zdcAdc[r][side] = new TH1D(Form("zdc_adc_%d_%d", r, side), "", 75, 0, 1500);
            zdcAdc[r][side]->Sumw2();
        }
    for (int sign = 0; sign < 2; sign++)
        for (int r = 0; r < 2; r++)
        {
            massHist[sign][r] = new TH1D(Form("mass_%d_%d", sign, r), "", 54, 0.50, 1.04);
            massHist[sign][r]->Sumw2();
        }

    TFile *file = TFile::Open("../../data/rho_pipi_mudst.root");
    const char *signName[2] = {"uls", "ls"};
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign];
        TTree *tree = (TTree *)file->Get(p + "_data");
        Double_t mass, pairPt, pairY, vx, vy, vz, nSigmaPion1, nSigmaPion2, zdcRate;
        Int_t nTofMatched;
        UInt_t nPrimary;
        UShort_t bbcEast, bbcWest, zdcEast, zdcWest;
        tree->SetBranchStatus("*", 0);
        const char *used[15] = {"_phi_mass", "_phi_pt", "_phi_rapidity", "_pair_event_vx", "_pair_event_vy", "_pair_event_vz", "_kaon1_nsigma_pion", "_kaon2_nsigma_pion",
                                "_pair_n_tof_matched", "_pair_event_n_primary_tracks", "_pair_BBC_Veto_East", "_pair_BBC_Veto_West", "_pair_ZDC_UA_East", "_pair_ZDC_UA_West",
                                "_pair_ZDC_CoincidenceRate"};
        for (int i = 0; i < 15; i++) tree->SetBranchStatus(p + used[i], 1);
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_pt", &pairPt);
        tree->SetBranchAddress(p + "_phi_rapidity", &pairY);
        tree->SetBranchAddress(p + "_pair_event_vx", &vx);
        tree->SetBranchAddress(p + "_pair_event_vy", &vy);
        tree->SetBranchAddress(p + "_pair_event_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_nsigma_pion", &nSigmaPion1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_pion", &nSigmaPion2);
        tree->SetBranchAddress(p + "_pair_n_tof_matched", &nTofMatched);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress(p + "_pair_ZDC_UA_East", &zdcEast);
        tree->SetBranchAddress(p + "_pair_ZDC_UA_West", &zdcWest);
        tree->SetBranchAddress(p + "_pair_ZDC_CoincidenceRate", &zdcRate);

        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);
            if (nPrimary != 2) continue;
            if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
            if (std::hypot(vx, vy) > vrMax) continue;
            if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue;
            if (nTofMatched < 1) continue;
            if (std::abs(pairY) >= pairYMax) continue;

            int ptBin = -1;
            for (int b = 0; b < nPt; b++)
                if (pairPt >= ptEdges[b] && pairPt < ptEdges[b + 1]) ptBin = b;
            int region = -1;
            if (pairPt < 0.1) region = 0;
            if (pairPt > 0.3 && pairPt < 0.9) region = 1;

            // no BBC veto, no mass window: the mass spectra and the mass-shape ratios
            if (region >= 0) massHist[sign][region]->Fill(mass);
            if (ptBin >= 0 && mass > 0.50 && mass < 0.60) countLow[sign][ptBin] += 1;
            if (ptBin >= 0 && mass > 0.70 && mass < 0.85) countPeak[sign][ptBin] += 1;

            if (mass <= massLow || mass >= massHigh) continue;
            bool eastFired = bbcEast != 0, westFired = bbcWest != 0;
            int pattern = 0;
            if (eastFired && !westFired) pattern = 1;
            if (!eastFired && westFired) pattern = 2;
            if (eastFired && westFired) pattern = 3;
            if (ptBin >= 0) countPt[sign][ptBin][pattern] += 1;
            if (region < 0) continue;
            for (int b = 0; b < nRate; b++)
                if (zdcRate / 1000 >= rateEdges[b] && zdcRate / 1000 < rateEdges[b + 1]) countRate[sign][region][b][pattern] += 1;
            zdcAdc[region][0]->Fill(zdcEast, sign == 0 ? 1 : -1);
            zdcAdc[region][1]->Fill(zdcWest, sign == 0 ? 1 : -1);
            int classEast = 0, classWest = 0;
            if (zdcEast >= zdcFew) classEast = 1;
            if (zdcEast >= zdcMany) classEast = 2;
            if (zdcWest >= zdcFew) classWest = 1;
            if (zdcWest >= zdcMany) classWest = 2;
            countZdc[sign][region][classEast][classWest][pattern] += 1;
        }
    }
    file->Close();
    gROOT->cd();

    const char *rhoLine = "ZDCMB, #rho^{0} #rightarrow #pi^{+}#pi^{-}, ULS #minus LS";
    const char *windowLine = "0.60 < M_{#pi#pi} < 0.95 GeV/c^{2}, |y| < 0.5";

    // ---------------------------------------------------------------------------------
    // bbc_zdc_adc.pdf: the ZDC ADC sum of one side, with the boundaries of the three neutron classes
    // ---------------------------------------------------------------------------------
    {
        TCanvas *c = noteCanvas("c_zdc_adc");
        c->SetLogy();
        double top = 0;
        for (int side = 0; side < 2; side++)
        {
            zdcAdc[1][side]->Scale(1.0 / zdcAdc[1][side]->Integral(0, 76)); // fraction of the events, overflow included
            top = std::max(top, zdcAdc[1][side]->GetMaximum());
        }
        noteFrame(c, 0, 2e-4, 1500, 60 * top, "ZDC ADC sum of one side", "Fraction of events / 20");
        noteHist(zdcAdc[1][0], 0, true);
        noteHist(zdcAdc[1][1], 2, true);
        zdcAdc[1][1]->SetMarkerStyle(24);
        zdcAdc[1][0]->SetMarkerSize(1.0);
        zdcAdc[1][1]->SetMarkerSize(1.0);
        zdcAdc[1][0]->Draw("E1 SAME");
        zdcAdc[1][1]->Draw("E1 SAME");
        noteCutLine(zdcFew, 2e-4, 1.5 * top);
        noteCutLine(zdcMany, 2e-4, 1.5 * top);
        noteText(0.19, 0.68, "1n", 13);
        noteText(0.33, 0.68, "few", 13);
        noteText(0.62, 0.68, "many", 13);
        noteLabel(rhoLine, regionLine[1]);
        TLegend *legend = noteLegend(0.72, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(zdcAdc[1][0], "ZDC East", "lep");
        legend->AddEntry(zdcAdc[1][1], "ZDC West", "lep");
        legend->Draw();
        c->Print("bbc_zdc_adc.pdf");
        for (int side = 0; side < 2; side++)
            fprintf(out, "incoherent rho, ZDC %s: fraction with ADC < 200: %.3f, 200-700: %.3f, >= 700: %.3f\n", side == 0 ? "East" : "West", zdcAdc[1][side]->Integral(1, 10), zdcAdc[1][side]->Integral(11, 35),
                    zdcAdc[1][side]->Integral(36, 76));
    }

    // ---------------------------------------------------------------------------------
    // bbc_rho_pass_vs_pt.pdf
    // ---------------------------------------------------------------------------------
    TGraphErrors *rhoEither = new TGraphErrors(), *rhoBoth = new TGraphErrors();
    fprintf(out, "rho: fraction passing the veto against pair pT\npT [GeV/c]       either side         both sides\n");
    for (int b = 0; b < nPt; b++)
    {
        double n[4], var[4];
        for (int k = 0; k < 4; k++)
        {
            n[k] = countPt[0][b][k] - countPt[1][b][k];
            var[k] = countPt[0][b][k] + countPt[1][b][k];
        }
        double total = n[0] + n[1] + n[2] + n[3];
        double centre = 0.5 * (ptEdges[b] + ptEdges[b + 1]), half = 0.5 * (ptEdges[b + 1] - ptEdges[b]);
        double either = n[0] / total, both = (n[0] + n[1] + n[2]) / total;
        double eitherErr = fractionError(n[0], var[0], n[1] + n[2] + n[3], var[1] + var[2] + var[3]);
        double bothErr = fractionError(n[0] + n[1] + n[2], var[0] + var[1] + var[2], n[3], var[3]);
        rhoEither->SetPoint(b, centre, either);
        rhoEither->SetPointError(b, half, eitherErr);
        rhoBoth->SetPoint(b, centre, both);
        rhoBoth->SetPointError(b, half, bothErr);
        fprintf(out, "%.3f - %.3f   %.4f +- %.4f   %.4f +- %.4f\n", ptEdges[b], ptEdges[b + 1], either, eitherErr, both, bothErr);
    }
    {
        TCanvas *c = noteCanvas("c_pass_pt");
        noteFrame(c, 0, 0.3, 0.9, 1.35, "p_{T}^{#pi#pi} [GeV/c]", "Fraction passing the BBC veto");
        noteGraph(rhoEither, 0);
        noteGraph(rhoBoth, 2);
        rhoBoth->SetMarkerStyle(24);
        rhoEither->Draw("PZ SAME");
        rhoBoth->Draw("PZ SAME");
        noteLabel(rhoLine, windowLine);
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(rhoBoth, "veto only if both sides fired", "lep");
        legend->AddEntry(rhoEither, "veto if either side fired", "lep");
        legend->Draw();
        c->Print("bbc_rho_pass_vs_pt.pdf");
    }

    // ---------------------------------------------------------------------------------
    // bbc_rho_pass_vs_rate.pdf
    // ---------------------------------------------------------------------------------
    {
        TGraphErrors *graph[3]; // 0 coherent either side, 1 incoherent either side, 2 incoherent both sides
        int region[3] = {0, 1, 1};
        fprintf(out, "\nrho: fraction passing the veto against the ZDC coincidence rate [kHz]\n");
        for (int g = 0; g < 3; g++)
        {
            graph[g] = new TGraphErrors();
            for (int b = 0; b < nRate; b++)
            {
                double n[4], var[4];
                for (int k = 0; k < 4; k++)
                {
                    n[k] = countRate[0][region[g]][b][k] - countRate[1][region[g]][b][k];
                    var[k] = countRate[0][region[g]][b][k] + countRate[1][region[g]][b][k];
                }
                double pass = g < 2 ? n[0] : n[0] + n[1] + n[2], varPass = g < 2 ? var[0] : var[0] + var[1] + var[2];
                double fail = g < 2 ? n[1] + n[2] + n[3] : n[3], varFail = g < 2 ? var[1] + var[2] + var[3] : var[3];
                graph[g]->SetPoint(b, 0.5 * (rateEdges[b] + rateEdges[b + 1]), pass / (pass + fail));
                graph[g]->SetPointError(b, 0.5 * (rateEdges[b + 1] - rateEdges[b]), fractionError(pass, varPass, fail, varFail));
                fprintf(out, "series %d, %.1f - %.1f: %.4f +- %.4f\n", g, rateEdges[b], rateEdges[b + 1], pass / (pass + fail), fractionError(pass, varPass, fail, varFail));
            }
        }
        noteGraph(graph[0], 0); // coherent range, either side: black filled circles
        noteGraph(graph[1], 3); // incoherent range, either side: green filled squares
        graph[1]->SetMarkerStyle(21);
        noteGraph(graph[2], 2); // incoherent range, both sides: blue open circles
        graph[2]->SetMarkerStyle(24);
        TCanvas *c = noteCanvas("c_pass_rate");
        noteFrame(c, 1.0, 0.3, 5.0, 1.45, "ZDC coincidence rate [kHz]", "Fraction passing the BBC veto");
        for (int g = 0; g < 3; g++) graph[g]->Draw("PZ SAME");
        noteLabel(rhoLine, windowLine);
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(graph[2], "0.3 < p_{T} < 0.9, both sides", "lep");
        legend->AddEntry(graph[0], "p_{T} < 0.1, either side", "lep");
        legend->AddEntry(graph[1], "0.3 < p_{T} < 0.9, either side", "lep");
        legend->Draw();
        c->Print("bbc_rho_pass_vs_rate.pdf");
    }

    // ---------------------------------------------------------------------------------
    // bbc_fired_vs_zdc_<region>.pdf: P(BBC side fired) against the ZDC class of the same side and of the other side
    // bbc_both_vs_product.pdf:      observed "both" fraction against P(East fired) x P(West fired), per ZDC class
    // ---------------------------------------------------------------------------------
    TGraphErrors *bothObserved[2], *bothProduct[2];
    for (int r = 0; r < 2; r++)
    {
        // net counts [ZDC East class][ZDC West class][pattern] and their variances
        double n[3][3][4], var[3][3][4];
        for (int e = 0; e < 3; e++)
            for (int w = 0; w < 3; w++)
                for (int k = 0; k < 4; k++)
                {
                    n[e][w][k] = countZdc[0][r][e][w][k] - countZdc[1][r][e][w][k];
                    var[e][w][k] = countZdc[0][r][e][w][k] + countZdc[1][r][e][w][k];
                }
        // series: 0 BBC East vs ZDC East (same side), 1 BBC East vs ZDC West (other side),
        //         2 BBC West vs ZDC West (same side), 3 BBC West vs ZDC East (other side)
        TGraphErrors *graph[4];
        fprintf(out, "\n%s: P(BBC side fired) against the ZDC class (1n, few, many)\n", regionName[r]);
        for (int g = 0; g < 4; g++)
        {
            graph[g] = new TGraphErrors();
            bool bbcIsEast = g < 2;
            bool classOfEast = (g == 0 || g == 3); // which ZDC side defines the class on the x axis
            for (int c = 0; c < 3; c++)
            {
                double fired = 0, varFired = 0, quiet = 0, varQuiet = 0;
                for (int o = 0; o < 3; o++) // sum over the classes of the other ZDC side
                {
                    int e = classOfEast ? c : o, w = classOfEast ? o : c;
                    for (int k = 0; k < 4; k++)
                    {
                        bool thisSideFired = bbcIsEast ? (k == 1 || k == 3) : (k == 2 || k == 3);
                        if (thisSideFired)
                        {
                            fired += n[e][w][k];
                            varFired += var[e][w][k];
                        }
                        else
                        {
                            quiet += n[e][w][k];
                            varQuiet += var[e][w][k];
                        }
                    }
                }
                double shift = 0.06 * (g - 1.5);
                graph[g]->SetPoint(c, c + 0.5 + shift, fired / (fired + quiet));
                graph[g]->SetPointError(c, 0, fractionError(fired, varFired, quiet, varQuiet));
                fprintf(out, "series %d, class %s: %.4f +- %.4f\n", g, className[c], fired / (fired + quiet), fractionError(fired, varFired, quiet, varQuiet));
            }
            noteGraph(graph[g], bbcIsEast ? 0 : 2);
            bool sameSide = (g == 0 || g == 2);
            graph[g]->SetMarkerStyle(sameSide ? (bbcIsEast ? 20 : 21) : (bbcIsEast ? 24 : 25));
            graph[g]->SetLineStyle(sameSide ? 1 : 2);
        }
        TCanvas *c = noteCanvas(Form("c_fired_%d", r));
        TH1F *frame = new TH1F(Form("frame_fired_%d", r), "", 3, 0, 3);
        for (int k = 0; k < 3; k++) frame->GetXaxis()->SetBinLabel(k + 1, className[k]);
        noteAxis(frame->GetXaxis());
        noteAxis(frame->GetYaxis());
        frame->GetXaxis()->SetLabelSize(0.055);
        frame->GetXaxis()->SetTitle("ZDC neutron class");
        frame->GetYaxis()->SetTitle("Fraction with the BBC side fired");
        frame->GetXaxis()->SetTitleOffset(1.15);
        frame->GetYaxis()->SetTitleOffset(1.40);
        frame->SetMinimum(0);
        frame->SetMaximum(r == 0 ? 0.45 : 0.70);
        frame->Draw("AXIS");
        for (int g = 0; g < 4; g++) graph[g]->Draw("LPZ SAME");
        noteLabel(rhoLine, regionLine[r]);
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 4, 0.93, 0.925);
        legend->AddEntry(graph[2], "BBC West, class of ZDC West", "lp");
        legend->AddEntry(graph[3], "BBC West, class of ZDC East", "lp");
        legend->AddEntry(graph[0], "BBC East, class of ZDC East", "lp");
        legend->AddEntry(graph[1], "BBC East, class of ZDC West", "lp");
        legend->Draw();
        c->Print(Form("bbc_fired_vs_zdc_%s.pdf", regionName[r]));

        // both sides fired, per (East class, West class)
        bothObserved[r] = new TGraphErrors();
        bothProduct[r] = new TGraphErrors();
        double sumObserved = 0, sumProduct = 0, sumAll = 0;
        for (int e = 0; e < 3; e++)
            for (int w = 0; w < 3; w++)
            {
                double total = n[e][w][0] + n[e][w][1] + n[e][w][2] + n[e][w][3];
                double pEast = (n[e][w][1] + n[e][w][3]) / total, pWest = (n[e][w][2] + n[e][w][3]) / total;
                double observed = n[e][w][3] / total;
                double observedErr = fractionError(n[e][w][3], var[e][w][3], n[e][w][0] + n[e][w][1] + n[e][w][2], var[e][w][0] + var[e][w][1] + var[e][w][2]);
                int point = 3 * e + w;
                bothObserved[r]->SetPoint(point, point + 0.5 + (r == 0 ? -0.12 : 0.12), observed);
                bothObserved[r]->SetPointError(point, 0, observedErr);
                bothProduct[r]->SetPoint(point, point + 0.5 + (r == 0 ? -0.12 : 0.12), pEast * pWest);
                sumObserved += n[e][w][3];
                sumProduct += pEast * pWest * total;
                sumAll += total;
            }
        fprintf(out, "%s: both sides fired, all classes: observed %.4f, expected if independent %.4f\n", regionName[r], sumObserved / sumAll, sumProduct / sumAll);
    }
    {
        TCanvas *c = noteCanvas("c_both");
        c->SetBottomMargin(0.33);
        TH1F *frame = new TH1F("frame_both", "", 9, 0, 9);
        for (int e = 0; e < 3; e++)
            for (int w = 0; w < 3; w++) frame->GetXaxis()->SetBinLabel(3 * e + w + 1, Form("%s / %s", className[e], className[w]));
        noteAxis(frame->GetXaxis());
        noteAxis(frame->GetYaxis());
        frame->GetXaxis()->SetLabelSize(0.060);
        frame->GetXaxis()->LabelsOption("v");
        frame->GetXaxis()->SetTitle("ZDC neutron class East / West");
        frame->GetYaxis()->SetTitle("Fraction with both BBC sides fired");
        frame->GetXaxis()->SetTitleOffset(3.55);
        frame->GetYaxis()->SetTitleOffset(1.40);
        frame->SetMinimum(-0.005);
        frame->SetMaximum(0.125);
        frame->Draw("AXIS");
        for (int r = 0; r < 2; r++)
        {
            noteGraph(bothObserved[r], r == 0 ? 0 : 2);
            bothObserved[r]->SetMarkerStyle(r == 0 ? 20 : 24);
            noteGraph(bothProduct[r], 1); // the expectation for independent sides: red crosses
            bothProduct[r]->SetMarkerStyle(5);
            bothProduct[r]->SetMarkerSize(1.8);
            bothProduct[r]->Draw("P SAME");
            bothObserved[r]->Draw("PZ SAME");
        }
        noteLabel(rhoLine, windowLine);
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(bothObserved[0], "observed, p_{T} < 0.1 GeV/c", "lep");
        legend->AddEntry(bothObserved[1], "observed, 0.3 < p_{T} < 0.9 GeV/c", "lep");
        legend->AddEntry(bothProduct[0], "P(East fired) #times P(West fired)", "p");
        legend->Draw();
        c->Print("bbc_both_vs_product.pdf");
    }

    // ---------------------------------------------------------------------------------
    // bbc_phi_pass_vs_pt.pdf (incoherent), bbc_phi_pass_vs_pt_coherent.pdf: phi yields of the chain with the two
    // vetoes over the yield without a veto, with rho in the same pT range.
    // The pairs with a veto are a subset of those without: fraction a / n with b = n - a, sigma_b^2 = |sigma_n^2 - sigma_a^2|.
    // ---------------------------------------------------------------------------------
    for (int sampleIndex = 0; sampleIndex < 2; sampleIndex++)
    {
        // [0] no veto, [1] both sides, [2] either side. The nominal run of a chain is its own veto.
        const char *variationCoherent[3] = {"no_bbc_veto", "bbc_both_sides", "nominal"};
        const char *variationIncoherent[3] = {"no_bbc_veto", "nominal", "bbc_either_side"};
        TH1D *yield[3];
        for (int v = 0; v < 3; v++)
        {
            TFile *yieldFile = TFile::Open(Form("../../results/%s/output/%s/yield_2d/yield_2d.root", regionName[sampleIndex], sampleIndex == 0 ? variationCoherent[v] : variationIncoherent[v]));
            yield[v] = (TH1D *)yieldFile->Get("proj_pt_sub");
            yield[v]->SetDirectory(0);
            yieldFile->Close();
        }
        gROOT->cd();
        TGraphErrors *phi[2]; // 0 both sides, 1 either side
        fprintf(out, "\n%s phi: yield with a veto / yield without, from the chain variations\npT [GeV/c]       both sides          either side\n", regionName[sampleIndex]);
        double sumAll = 0, sumPass[2] = {0, 0}, varAll = 0, varPass[2] = {0, 0};
        for (int g = 0; g < 2; g++) phi[g] = new TGraphErrors();
        double binShift = sampleIndex == 0 ? 0.0012 : 0.008;
        for (int b = 1; b <= yield[0]->GetNbinsX(); b++)
        {
            double all = yield[0]->GetBinContent(b), allErr = yield[0]->GetBinError(b);
            sumAll += all;
            varAll += allErr * allErr;
            fprintf(out, "%.3f - %.3f  ", yield[0]->GetBinLowEdge(b), yield[0]->GetBinLowEdge(b + 1));
            for (int g = 0; g < 2; g++)
            {
                double pass = yield[g + 1]->GetBinContent(b), passErr = yield[g + 1]->GetBinError(b);
                double fail = all - pass, failVar = std::abs(allErr * allErr - passErr * passErr);
                double error = fractionError(pass, passErr * passErr, fail, failVar);
                phi[g]->SetPoint(b - 1, yield[0]->GetBinCenter(b) + (g == 0 ? -binShift : binShift), pass / all);
                phi[g]->SetPointError(b - 1, 0, error);
                sumPass[g] += pass;
                varPass[g] += passErr * passErr;
                fprintf(out, " %.3f +- %.3f  ", pass / all, error);
            }
            fprintf(out, "\n");
        }
        for (int g = 0; g < 2; g++)
            fprintf(out, "all bins, %s: %.3f +- %.3f\n", g == 0 ? "both sides" : "either side", sumPass[g] / sumAll,
                    fractionError(sumPass[g], varPass[g], sumAll - sumPass[g], std::abs(varAll - varPass[g])));

        TCanvas *c = noteCanvas(Form("c_phi_pass_%d", sampleIndex));
        double xLow = sampleIndex == 0 ? 0 : 0.3, xHigh = sampleIndex == 0 ? 0.1 : 0.9;
        noteFrame(c, xLow, 0.2, xHigh, 1.75, "Pair p_{T} [GeV/c]", "Fraction passing the BBC veto");
        // rho of the same pT range, as bands: points 0 and 1 of the rho graphs for coherent, 5 to 11 for incoherent
        int firstRho = sampleIndex == 0 ? 0 : 5, lastRho = sampleIndex == 0 ? 2 : nPt;
        TGraphErrors *rhoBand[2] = {new TGraphErrors(), new TGraphErrors()};
        for (int b = firstRho; b < lastRho; b++)
        {
            rhoBand[0]->SetPoint(b - firstRho, rhoBoth->GetPointX(b), rhoBoth->GetPointY(b));
            rhoBand[0]->SetPointError(b - firstRho, rhoBoth->GetErrorX(b), rhoBoth->GetErrorY(b));
            rhoBand[1]->SetPoint(b - firstRho, rhoEither->GetPointX(b), rhoEither->GetPointY(b));
            rhoBand[1]->SetPointError(b - firstRho, rhoEither->GetErrorX(b), rhoEither->GetErrorY(b));
        }
        for (int g = 0; g < 2; g++)
        {
            int color = g == 0 ? 2 : 0; // both sides blue, either side black
            rhoBand[g]->SetFillColorAlpha(noteColor(color), 0.30);
            rhoBand[g]->SetLineWidth(0);
            rhoBand[g]->Draw("2 SAME");
            noteGraph(phi[g], color);
            phi[g]->SetMarkerStyle(g == 0 ? 24 : 20);
        }
        phi[1]->Draw("PZ SAME");
        phi[0]->Draw("PZ SAME");
        noteLabel(Form("ZDCMB, %s selection", regionName[sampleIndex]), "#phi: sideband-subtracted yields");
        TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 4, 0.93, 0.925);
        legend->AddEntry(phi[0], "#phi, veto only if both sides fired", "lep");
        legend->AddEntry(rhoBand[0], "#rho^{0}, the same veto", "f");
        legend->AddEntry(phi[1], "#phi, veto if either side fired", "lep");
        legend->AddEntry(rhoBand[1], "#rho^{0}, the same veto", "f");
        legend->Draw();
        c->RedrawAxis();
        c->Print(sampleIndex == 0 ? "bbc_phi_pass_vs_pt_coherent.pdf" : "bbc_phi_pass_vs_pt.pdf");
    }

    // ---------------------------------------------------------------------------------
    // bbc_rho_mass_<region>.pdf: pi pi mass without a BBC veto
    // ---------------------------------------------------------------------------------
    for (int r = 0; r < 2; r++)
    {
        TH1D *difference = (TH1D *)massHist[0][r]->Clone(Form("mass_difference_%d", r));
        difference->Add(massHist[1][r], -1);
        TCanvas *c = noteCanvas(Form("c_mass_%d", r));
        noteFrame(c, 0.50, 0, 1.04, 1.55 * massHist[0][r]->GetMaximum(), "M_{#pi#pi} [GeV/c^{2}]", "Pairs / 10 MeV/c^{2}");
        noteHist(massHist[0][r], 5, false);
        massHist[0][r]->SetLineStyle(1);
        noteHist(massHist[1][r], 2, false);
        massHist[1][r]->SetLineStyle(2);
        noteHist(difference, 0, true);
        massHist[0][r]->Draw("HIST SAME");
        massHist[1][r]->Draw("HIST SAME");
        difference->Draw("E1 SAME");
        noteLabel("ZDCMB, no BBC veto", Form("#pi^{+}#pi^{-}, %s, |y| < 0.5", regionLine[r]));
        TLegend *legend = noteLegend(0.72, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(massHist[0][r], "ULS", "l");
        legend->AddEntry(massHist[1][r], "LS", "l");
        legend->AddEntry(difference, "ULS #minus LS", "lep");
        legend->Draw();
        c->Print(Form("bbc_rho_mass_%s.pdf", regionName[r]));
        fprintf(out, "\n%s, no BBC veto, 0.60 < M < 0.95: ULS %.0f, LS %.0f, LS/ULS %.4f\n", regionName[r], massHist[0][r]->Integral(11, 45), massHist[1][r]->Integral(11, 45),
                massHist[1][r]->Integral(11, 45) / massHist[0][r]->Integral(11, 45));
    }

    // ---------------------------------------------------------------------------------
    // bbc_rho_ls_fraction_vs_pt.pdf: LS / ULS in the rho window, and (ULS - LS) low-mass plateau / peak, no BBC veto
    // ---------------------------------------------------------------------------------
    {
        TGraphErrors *lsFraction = new TGraphErrors(), *lowOverPeak = new TGraphErrors();
        fprintf(out, "\nno BBC veto, against pair pT: LS/ULS in the window; (ULS-LS) in 0.50-0.60 over 0.70-0.85\n");
        for (int b = 0; b < nPt; b++)
        {
            double uls = 0, ls = 0;
            for (int k = 0; k < 4; k++)
            {
                uls += countPt[0][b][k];
                ls += countPt[1][b][k];
            }
            double centre = 0.5 * (ptEdges[b] + ptEdges[b + 1]), half = 0.5 * (ptEdges[b + 1] - ptEdges[b]);
            lsFraction->SetPoint(b, centre, ls / uls);
            lsFraction->SetPointError(b, half, std::sqrt(ls) / uls);
            double low = countLow[0][b] - countLow[1][b], peak = countPeak[0][b] - countPeak[1][b];
            double lowVar = countLow[0][b] + countLow[1][b], peakVar = countPeak[0][b] + countPeak[1][b];
            double ratio = low / peak;
            lowOverPeak->SetPoint(b, centre, ratio);
            lowOverPeak->SetPointError(b, half, ratio * std::sqrt(lowVar / (low * low) + peakVar / (peak * peak)));
            fprintf(out, "%.3f - %.3f   %.4f   %.3f\n", ptEdges[b], ptEdges[b + 1], ls / uls, ratio);
        }
        TCanvas *c = noteCanvas("c_ls_fraction");
        noteFrame(c, 0, 0, 0.9, 1.0, "p_{T}^{#pi#pi} [GeV/c]", "Ratio");
        noteGraph(lsFraction, 2);
        lsFraction->SetMarkerStyle(24);
        noteGraph(lowOverPeak, 0);
        lowOverPeak->Draw("PZ SAME");
        lsFraction->Draw("PZ SAME");
        noteLabel("ZDCMB, no BBC veto", "#pi^{+}#pi^{-}, |y| < 0.5");
        TLegend *legend = noteLegend(0.47, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(lowOverPeak, "ULS #minus LS: low-mass plateau / peak", "lep");
        legend->AddEntry(lsFraction, "LS / ULS in the #rho^{0} window", "lep");
        legend->Draw();
        c->Print("bbc_rho_ls_fraction_vs_pt.pdf");
    }
    fclose(out);
}
