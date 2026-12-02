// Run from data_analysis/incoherent_bbc_veto_study/:   root -l -b -q bbc_rho.C
//
// BBC veto study, part 1: rho0 -> pi+ pi- (large statistics).
//
// Question: the BBC veto of the analysis rejects an event when BBC East OR BBC West fired.
// How much signal does it remove against pair pT, why, and what would a veto that rejects
// only events with BOTH sides fired remove?
//
// Every pair is put into one of four BBC patterns:
//     0 neither side fired     1 East only     2 West only     3 both sides
// and the numbers below are ULS - LS counts in the rho mass window.
//
//     veto "either side" (the analysis now):  the pair passes if pattern == 0
//     veto "both sides":                      the pair passes if pattern != 3
//
// What is made (text in output_rho/bbc_rho.txt, plots in output_rho/):
//   1. the four fractions against pair pT                       -> rho_veto_vs_pt
//   2. the pass fraction against the ZDC coincidence rate       -> rho_veto_vs_rate
//      (a random veto from other collisions would grow with the rate)
//   3. how often a BBC side fires against the ZDC signal of the same side and of the
//      other side                                               -> rho_bbc_vs_zdc
//   4. are the two sides independent? observed "both" fraction against the product
//      P(East fired) x P(West fired) in every ZDC class         -> rho_both_vs_product
//      (a hadronic collision fires both sides together: it would show as an excess)
//
// Selection (the event cuts of the phi analysis, pions in place of kaons):
//     exactly 2 primary tracks; |vz + 5| <= 45 cm; vr <= 5 cm; |nSigmaPion| < 3 on both tracks;
//     at least one TOF-matched track; |pair y| < 0.5; 0.60 < M_pipi < 0.95 GeV/c^2
//     coherent region: pair pT < 0.1;  incoherent region: 0.3 < pair pT < 0.9 GeV/c
//
// ZDC classes of one side, from the ADC sum (the single-neutron peak is near 130, see
// rho_zdc_adc):   "1n" ADC < 200,   "few" 200 <= ADC < 700,   "many" ADC >= 700
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

// Error of the fraction a / (a + b) for two independent counts a, b with variances varA, varB.
double fractionError(double a, double varA, double b, double varB)
{
    double sum = a + b;
    return std::sqrt(b * b * varA + a * a * varB) / (sum * sum);
}

void bbc_rho(TString input_file = "../../data/rho_pipi_mudst.root")
{
    gStyle->SetOptStat(0);
    TString outDir = "output_rho/";
    gSystem->mkdir(outDir, true);

    // ---------------------------------------------------------------------------------
    // Cuts and bins
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm
    const double nSigmaPionMax = 3;
    const double pairYMax = 0.5;
    const double massLow = 0.60, massHigh = 0.95;            // GeV/c^2, rho window
    const double zdcFew = 200, zdcMany = 700;                // ADC, class boundaries

    // pair pT bins: fine below 0.3, then the 7 bins of the incoherent phi analysis
    const int nPt = 12;
    double ptEdges[nPt + 1] = {0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9};
    // regions: 0 coherent (pT < 0.1), 1 incoherent (0.3 < pT < 0.9)
    const char *regionName[2] = {"coherent, pT < 0.1", "incoherent, 0.3 < pT < 0.9"};
    // ZDC coincidence rate bins [Hz]
    const int nRate = 4;
    double rateEdges[nRate + 1] = {1000, 2500, 3000, 3500, 5000};
    const char *className[3] = {"1n", "few", "many"};
    const char *patternName[4] = {"neither", "East only", "West only", "both"};

    // ---------------------------------------------------------------------------------
    // Counters: [sign: 0 uls, 1 ls] ... [pattern]
    // ---------------------------------------------------------------------------------
    static double countPt[2][nPt][4];
    static double countRate[2][2][nRate][4];
    static double countZdc[2][2][3][3][4]; // [sign][region][ZDC East class][ZDC West class][pattern]
    TH1D *hZdcAdc[2];
    hZdcAdc[0] = new TH1D("hZdcAdc_coherent", ";ZDC East ADC sum;pairs (normalised)", 100, 0, 1000);
    hZdcAdc[1] = new TH1D("hZdcAdc_incoherent", ";ZDC East ADC sum;pairs (normalised)", 100, 0, 1000);

    TFile *file = TFile::Open(input_file, "READ");
    const char *signName[2] = {"uls", "ls"};
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign];
        TTree *tree = (TTree *)file->Get(p + "_data");

        Double_t mass, pairPt, pairY, vx, vy, vz, nSigmaPion1, nSigmaPion2, zdcRate;
        Int_t nTofMatched;
        UInt_t nPrimary;
        UShort_t bbcEast, bbcWest, zdcEast, zdcWest;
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

            // selection
            if (nPrimary != 2) continue;
            if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
            if (std::hypot(vx, vy) > vrMax) continue;
            if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue;
            if (nTofMatched < 1) continue;
            if (std::abs(pairY) >= pairYMax) continue;
            if (mass <= massLow || mass >= massHigh) continue;

            // BBC pattern
            bool eastFired = bbcEast != 0;
            bool westFired = bbcWest != 0;
            int pattern = 0;
            if (eastFired && !westFired) pattern = 1;
            if (!eastFired && westFired) pattern = 2;
            if (eastFired && westFired) pattern = 3;

            // pT bin
            for (int b = 0; b < nPt; b++)
                if (pairPt >= ptEdges[b] && pairPt < ptEdges[b + 1]) countPt[sign][b][pattern] += 1;

            // region
            int region = -1;
            if (pairPt < 0.1) region = 0;
            if (pairPt > 0.3 && pairPt < 0.9) region = 1;
            if (region < 0) continue;

            for (int b = 0; b < nRate; b++)
                if (zdcRate >= rateEdges[b] && zdcRate < rateEdges[b + 1]) countRate[sign][region][b][pattern] += 1;

            int classEast = 0, classWest = 0;
            if (zdcEast >= zdcFew) classEast = 1;
            if (zdcEast >= zdcMany) classEast = 2;
            if (zdcWest >= zdcFew) classWest = 1;
            if (zdcWest >= zdcMany) classWest = 2;
            countZdc[sign][region][classEast][classWest][pattern] += 1;

            if (sign == 0) hZdcAdc[region]->Fill(zdcEast);
        }
    }

    FILE *out = fopen(outDir + "bbc_rho.txt", "w");
    fprintf(out, "# BBC veto study with rho0 -> pi pi, ULS - LS counts, 0.60 < M < 0.95 GeV/c^2, |y| < 0.5\n");
    fprintf(out, "# veto either side: pass = neither side fired.  veto both sides: pass = not both fired.\n");

    // ---------------------------------------------------------------------------------
    // 1. against pair pT
    // ---------------------------------------------------------------------------------
    TH1D *hEither = new TH1D("rho_eps_either_vs_pt", ";pair p_{T} [GeV/c];fraction of #rho^{0} passing the veto", nPt, ptEdges);
    TH1D *hBoth = new TH1D("rho_eps_both_vs_pt", "", nPt, ptEdges);
    fprintf(out, "\n1. against pair pT\n%-15s %8s | %8s %9s %9s %8s | %-17s %-17s\n", "pT [GeV/c]", "pairs", "neither", "East only", "West only", "both",
            "pass either-side", "pass both-sides");
    for (int b = 0; b < nPt; b++)
    {
        double n[4], var[4], total = 0;
        for (int k = 0; k < 4; k++)
        {
            n[k] = countPt[0][b][k] - countPt[1][b][k];   // ULS - LS
            var[k] = countPt[0][b][k] + countPt[1][b][k]; // its variance
            total += n[k];
        }
        // either-side veto: pass = pattern 0, fail = 1 + 2 + 3
        double epsEither = n[0] / total;
        double errEither = fractionError(n[0], var[0], n[1] + n[2] + n[3], var[1] + var[2] + var[3]);
        // both-sides veto: pass = 0 + 1 + 2, fail = 3
        double epsBoth = (n[0] + n[1] + n[2]) / total;
        double errBoth = fractionError(n[0] + n[1] + n[2], var[0] + var[1] + var[2], n[3], var[3]);
        hEither->SetBinContent(b + 1, epsEither);
        hEither->SetBinError(b + 1, errEither);
        hBoth->SetBinContent(b + 1, epsBoth);
        hBoth->SetBinError(b + 1, errBoth);
        fprintf(out, "%5.3f - %5.3f   %8.0f | %8.4f %9.4f %9.4f %8.4f | %.4f +- %.4f  %.4f +- %.4f\n", ptEdges[b], ptEdges[b + 1], total, n[0] / total, n[1] / total, n[2] / total,
                n[3] / total, epsEither, errEither, epsBoth, errBoth);
    }

    // ---------------------------------------------------------------------------------
    // 2. against the ZDC coincidence rate
    // ---------------------------------------------------------------------------------
    TGraphErrors *gRate[2];
    fprintf(out, "\n2. pass fraction of the either-side veto against the ZDC coincidence rate\n");
    for (int r = 0; r < 2; r++)
    {
        gRate[r] = new TGraphErrors();
        fprintf(out, "%s\n", regionName[r]);
        for (int b = 0; b < nRate; b++)
        {
            double pass = countRate[0][r][b][0] - countRate[1][r][b][0];
            double varPass = countRate[0][r][b][0] + countRate[1][r][b][0];
            double fail = 0, varFail = 0;
            for (int k = 1; k < 4; k++)
            {
                fail += countRate[0][r][b][k] - countRate[1][r][b][k];
                varFail += countRate[0][r][b][k] + countRate[1][r][b][k];
            }
            double eps = pass / (pass + fail);
            double err = fractionError(pass, varPass, fail, varFail);
            gRate[r]->SetPoint(b, 0.5 * (rateEdges[b] + rateEdges[b + 1]), eps);
            gRate[r]->SetPointError(b, 0.5 * (rateEdges[b + 1] - rateEdges[b]), err);
            fprintf(out, "  %5.0f - %5.0f Hz   %8.0f pairs   %.4f +- %.4f\n", rateEdges[b], rateEdges[b + 1], pass + fail, eps, err);
        }
    }

    // ---------------------------------------------------------------------------------
    // 3. and 4. by ZDC class: which side fires, and are the two sides independent
    // ---------------------------------------------------------------------------------
    static double pEast[2][3][3], pWest[2][3][3], bothObserved[2][3][3], bothError[2][3][3], bothProduct[2][3][3];
    for (int r = 0; r < 2; r++)
    {
        double regionTotal = 0;
        for (int e = 0; e < 3; e++)
            for (int w = 0; w < 3; w++)
                for (int k = 0; k < 4; k++) regionTotal += countZdc[0][r][e][w][k] - countZdc[1][r][e][w][k];

        fprintf(out, "\n3. %s: BBC against the ZDC class of the two sides (%.0f pairs)\n", regionName[r], regionTotal);
        fprintf(out, "%-6s %-6s %7s %8s | %-10s %-10s | %-17s %-10s | %s\n", "ZDC E", "ZDC W", "share", "pairs", "P(E fired)", "P(W fired)", "both, observed", "P(E)xP(W)",
                "pass either-side");
        double sumObserved = 0, sumProduct = 0, sumVar = 0;
        for (int e = 0; e < 3; e++)
        {
            for (int w = 0; w < 3; w++)
            {
                double n[4], var[4], total = 0;
                for (int k = 0; k < 4; k++)
                {
                    n[k] = countZdc[0][r][e][w][k] - countZdc[1][r][e][w][k];
                    var[k] = countZdc[0][r][e][w][k] + countZdc[1][r][e][w][k];
                    total += n[k];
                }
                pEast[r][e][w] = (n[1] + n[3]) / total; // East fired = East only + both
                pWest[r][e][w] = (n[2] + n[3]) / total;
                bothObserved[r][e][w] = n[3] / total;
                bothError[r][e][w] = fractionError(n[3], var[3], n[0] + n[1] + n[2], var[0] + var[1] + var[2]);
                bothProduct[r][e][w] = pEast[r][e][w] * pWest[r][e][w];
                fprintf(out, "%-6s %-6s %7.3f %8.0f | %10.4f %10.4f | %.4f +- %.4f  %10.4f | %.4f\n", className[e], className[w], total / regionTotal, total, pEast[r][e][w],
                        pWest[r][e][w], bothObserved[r][e][w], bothError[r][e][w], bothProduct[r][e][w], n[0] / total);
                // sums over the classes, in units of the whole region
                sumObserved += n[3] / regionTotal;
                sumProduct += bothProduct[r][e][w] * total / regionTotal;
                sumVar += var[3] / (regionTotal * regionTotal);
            }
        }
        fprintf(out, "4. %s: both sides fired, all classes: observed %.4f +- %.4f, expected if independent %.4f, excess %+.4f\n", regionName[r], sumObserved, std::sqrt(sumVar),
                sumProduct, sumObserved - sumProduct);
    }
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Plots
    // ---------------------------------------------------------------------------------
    TLatex text;
    text.SetNDC();
    text.SetTextSize(0.04);
    int regionColor[2] = {kAzure + 2, kRed + 1};

    // ZDC ADC spectrum with the class boundaries
    TCanvas *cAdc = new TCanvas("cAdc", "", 800, 600);
    cAdc->SetLeftMargin(0.13);
    cAdc->SetBottomMargin(0.12);
    TLegend *legAdc = new TLegend(0.50, 0.70, 0.88, 0.85);
    legAdc->SetBorderSize(0);
    for (int r = 0; r < 2; r++)
    {
        hZdcAdc[r]->Scale(1.0 / hZdcAdc[r]->Integral(0, hZdcAdc[r]->GetNbinsX() + 1)); // overflow included
        hZdcAdc[r]->SetLineColor(regionColor[r]);
        hZdcAdc[r]->SetLineWidth(2);
        hZdcAdc[r]->Draw(r == 0 ? "HIST" : "HIST SAME");
        legAdc->AddEntry(hZdcAdc[r], regionName[r], "l");
    }
    TLine *lineFew = new TLine(zdcFew, 0, zdcFew, hZdcAdc[0]->GetMaximum());
    TLine *lineMany = new TLine(zdcMany, 0, zdcMany, hZdcAdc[0]->GetMaximum());
    lineFew->SetLineStyle(2);
    lineMany->SetLineStyle(2);
    lineFew->Draw();
    lineMany->Draw();
    legAdc->Draw();
    text.DrawLatex(0.13, 0.92, "#rho^{0} #rightarrow #pi#pi (ULS): ZDC East signal, classes 1n | few | many");
    cAdc->Print(outDir + "rho_zdc_adc.png");
    cAdc->Print(outDir + "rho_zdc_adc.pdf");

    // pass fractions against pT
    TCanvas *cPt = new TCanvas("cPt", "", 800, 600);
    cPt->SetLeftMargin(0.13);
    cPt->SetBottomMargin(0.12);
    hEither->GetYaxis()->SetRangeUser(0.4, 1.15);
    hEither->SetMarkerStyle(20);
    hEither->SetMarkerColor(kBlack);
    hEither->SetLineColor(kBlack);
    hBoth->SetMarkerStyle(21);
    hBoth->SetMarkerColor(kRed + 1);
    hBoth->SetLineColor(kRed + 1);
    hEither->Draw("E1");
    hBoth->Draw("E1 SAME");
    TLegend *legPt = new TLegend(0.16, 0.16, 0.80, 0.30);
    legPt->SetBorderSize(0);
    legPt->AddEntry(hBoth, "veto only if both sides fired", "pe");
    legPt->AddEntry(hEither, "veto if either side fired (analysis now)", "pe");
    legPt->Draw();
    text.DrawLatex(0.13, 0.92, "#rho^{0} #rightarrow #pi#pi, ULS #minus LS, 0.60 < M < 0.95 GeV/c^{2}, |y| < 0.5");
    cPt->Print(outDir + "rho_veto_vs_pt.png");
    cPt->Print(outDir + "rho_veto_vs_pt.pdf");

    // pass fraction against the rate
    TCanvas *cRate = new TCanvas("cRate", "", 800, 600);
    cRate->SetLeftMargin(0.13);
    cRate->SetBottomMargin(0.12);
    TH1D *frameRate = new TH1D("frameRate", ";ZDC coincidence rate [Hz];fraction passing the either-side veto", 10, rateEdges[0], rateEdges[nRate]);
    frameRate->GetYaxis()->SetRangeUser(0.4, 1.0);
    frameRate->Draw();
    TLegend *legRate = new TLegend(0.16, 0.16, 0.70, 0.30);
    legRate->SetBorderSize(0);
    for (int r = 0; r < 2; r++)
    {
        gRate[r]->SetMarkerStyle(20 + r);
        gRate[r]->SetMarkerColor(regionColor[r]);
        gRate[r]->SetLineColor(regionColor[r]);
        gRate[r]->Draw("P SAME");
        legRate->AddEntry(gRate[r], regionName[r], "pe");
    }
    legRate->Draw();
    text.DrawLatex(0.13, 0.92, "#rho^{0}: BBC veto against collision rate (a random veto would fall)");
    cRate->Print(outDir + "rho_veto_vs_rate.png");
    cRate->Print(outDir + "rho_veto_vs_rate.pdf");

    // BBC side fired against the ZDC class of the same side, one curve per class of the other side
    TCanvas *cZdc = new TCanvas("cZdc", "", 1500, 600);
    cZdc->Divide(2, 1);
    int classColor[3] = {kGreen + 2, kOrange + 7, kViolet + 1};
    for (int side = 0; side < 2; side++) // 0: BBC West against ZDC West, 1: BBC East against ZDC East
    {
        cZdc->cd(side + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetBottomMargin(0.12);
        TH1D *frame = new TH1D(Form("frameZdc%d", side), "", 3, 0, 3);
        frame->SetTitle(side == 0 ? ";ZDC West class (same side);fraction with BBC West fired" : ";ZDC East class (same side);fraction with BBC East fired");
        for (int c = 0; c < 3; c++) frame->GetXaxis()->SetBinLabel(c + 1, className[c]);
        frame->GetXaxis()->SetLabelSize(0.06);
        frame->GetYaxis()->SetRangeUser(0, 0.5);
        frame->Draw();
        TLegend *leg = new TLegend(0.16, 0.62, 0.72, 0.86);
        leg->SetBorderSize(0);
        for (int r = 0; r < 2; r++)
        {
            for (int other = 0; other < 3; other++)
            {
                TGraph *g = new TGraph();
                for (int same = 0; same < 3; same++)
                {
                    // side 0: same = West class, other = East class; side 1: the reverse
                    double value = side == 0 ? pWest[r][other][same] : pEast[r][same][other];
                    g->SetPoint(same, same + 0.5, value);
                }
                g->SetMarkerStyle(r == 0 ? 24 : 20);
                g->SetMarkerSize(1.3);
                g->SetMarkerColor(classColor[other]);
                g->SetLineColor(classColor[other]);
                g->SetLineStyle(r == 0 ? 2 : 1);
                g->Draw("PL SAME");
                leg->AddEntry(g, Form("%s, other side %s", r == 0 ? "coherent" : "incoherent", className[other]), "pl");
            }
        }
        leg->Draw();
        text.DrawLatex(0.13, 0.92, side == 0 ? "#rho^{0}: BBC West follows ZDC West, not ZDC East" : "#rho^{0}: BBC East follows ZDC East, not ZDC West");
    }
    cZdc->Print(outDir + "rho_bbc_vs_zdc.png");
    cZdc->Print(outDir + "rho_bbc_vs_zdc.pdf");

    // both sides fired: observed against the product, per ZDC class
    TCanvas *cBoth = new TCanvas("cBoth", "", 900, 600);
    cBoth->SetLeftMargin(0.13);
    cBoth->SetBottomMargin(0.14);
    TH1D *frameBoth = new TH1D("frameBoth", ";ZDC class East / West;fraction with both BBC sides fired", 9, 0, 9);
    for (int e = 0; e < 3; e++)
        for (int w = 0; w < 3; w++) frameBoth->GetXaxis()->SetBinLabel(3 * e + w + 1, Form("%s / %s", className[e], className[w]));
    frameBoth->GetXaxis()->SetLabelSize(0.045);
    frameBoth->GetYaxis()->SetRangeUser(0, 0.11);
    frameBoth->Draw();
    TLegend *legBoth = new TLegend(0.16, 0.66, 0.70, 0.86);
    legBoth->SetBorderSize(0);
    for (int r = 0; r < 2; r++)
    {
        TGraphErrors *gObserved = new TGraphErrors();
        TGraph *gProduct = new TGraph();
        for (int e = 0; e < 3; e++)
            for (int w = 0; w < 3; w++)
            {
                int c = 3 * e + w;
                gObserved->SetPoint(c, c + 0.5 + 0.1 * (r - 0.5), bothObserved[r][e][w]);
                gObserved->SetPointError(c, 0, bothError[r][e][w]);
                gProduct->SetPoint(c, c + 0.5 + 0.1 * (r - 0.5), bothProduct[r][e][w]);
            }
        gObserved->SetMarkerStyle(20 + r);
        gObserved->SetMarkerColor(regionColor[r]);
        gObserved->SetLineColor(regionColor[r]);
        gProduct->SetMarkerStyle(5);
        gProduct->SetMarkerSize(1.6);
        gProduct->SetMarkerColor(kBlack);
        gObserved->Draw("P SAME");
        gProduct->Draw("P SAME");
        legBoth->AddEntry(gObserved, Form("observed, %s", regionName[r]), "pe");
        if (r == 1) legBoth->AddEntry(gProduct, "P(East fired) #times P(West fired)", "p");
    }
    legBoth->Draw();
    text.DrawLatex(0.13, 0.92, "#rho^{0}: are the two BBC sides independent?");
    cBoth->Print(outDir + "rho_both_vs_product.png");
    cBoth->Print(outDir + "rho_both_vs_product.pdf");

    // histograms for bbc_phi.C (overlay)
    TFile *outFile = new TFile(outDir + "bbc_rho.root", "RECREATE");
    hEither->Write();
    hBoth->Write();
    outFile->Close();

    printf("wrote %sbbc_rho.txt and the plots\n", outDir.Data());
}
