// Run from results/intermediate/:   root -l -b -q 'step10_luminosity.C("nominal")'
//
// STEP 10. Integrated luminosity of the zdcmb trigger (trigger 700001), in ub^-1.
// This step does not use the phi cuts: it gives the same result for every variation.
//
// Reads
//   inputLumiTable    text table, one line per run, from the STAR luminosity database:
//                     run, start time, end time [s], fill, L_int [ub^-1], prescale, livetime,
//                     detector, livetime, number of events
//   inputPhiData      per-run histograms of the trigger-700001 events in the MuDst:
//                       hLumiBeforeBadRunEventsByRun               events per run, all runs
//                       hLumiGoodRunEventsByRun                    events per run, good runs only
//                       pLumiBeforeBadRunZDCCoincidenceRateVsRun   mean ZDC coincidence rate per run [Hz]
// Writes
//   output/<variation>/luminosity/luminosity.root
//       lumi_nominal            TParameter<double>, ub^-1, after bad-run removal
//       lumi_before_bad_runs    TParameter<double>, ub^-1, all runs of the table
//   output/<variation>/luminosity/lumi_vs_events.pdf (.png)     events per run versus L_int
//   output/<variation>/luminosity/zdc_rate_vs_lumi.pdf (.png)   live ZDC coincidences versus L_int
//   output/<variation>/luminosity/luminosity.txt                the run table and the sums
//
// Method (copied from plots/events/lumi_vs_events.C):
//   A run of the table is "good" if it has events in hLumiGoodRunEventsByRun, the histogram that
//   is filled after the bad-run rejection of the data production (BES-II QA bad-run list).
//       lumi_before_bad_runs = sum of L_int over all runs of the table
//       lumi_nominal         = sum of L_int over the good runs
//   The runs that are not good are the bad runs of the analysis note (Sec. 2, table of bad runs).
//   Plots: events per run versus L_int with a proportional fit to the good runs; and the live
//   ZDC coincidences per run, <R_ZDC> x (t_end - t_start) x livetime, versus L_int (the slope is
//   the ZDC cross section).
#include "TAxis.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TParameter.h"
#include "TProfile.h"
#include "TString.h"
#include "TVirtualPad.h"
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include "cuts.h"
#include "inputs.h"

// Axis style of the two frames of a figure.
void styleAxes(TAxis *x, TAxis *y)
{
    x->SetLabelFont(42);
    x->SetTitleFont(42);
    x->SetLabelSize(0.040);
    x->SetTitleSize(0.047);
    x->SetTickLength(0.025);
    x->SetNdivisions(505);
    y->SetLabelFont(42);
    y->SetTitleFont(42);
    y->SetLabelSize(0.040);
    y->SetTitleSize(0.047);
    y->SetTickLength(0.025);
    y->SetNdivisions(505);
    x->SetTitleOffset(1.15);
    y->SetTitleOffset(1.40);
}

// Margins and ticks of a pad.
void stylePad(TVirtualPad *pad, double bottom)
{
    pad->SetMargin(0.14, 0.045, bottom, 0.055);
    pad->SetTicks(1, 1);
}

// Text in the upper left corner of a pad.
void annotate()
{
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.040);
    t.DrawLatex(0.18, 0.88, "Au+Au, Run 19");
    t.SetTextSize(0.034);
    t.DrawLatex(0.18, 0.83, "#sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(0.18, 0.78, "ZDCMB");
}

void step10_luminosity(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "luminosity");

    TString lumiUnit = "#mub^{-1}"; // unit of L_int in the table

    // ---------------------------------------------------------------------------------
    // Read the luminosity table: one line per run
    // ---------------------------------------------------------------------------------
    const int maxRuns = 1000;
    int tableRun[maxRuns];
    double tableLumi[maxRuns];       // L_int [ub^-1]
    double tableLumiEvents[maxRuns]; // number of events in the database
    double tableDuration[maxRuns];   // end time - start time [s]
    double tableLivetime[maxRuns];
    int nRuns = 0;

    std::ifstream in(inputLumiTable);
    std::string line;
    while (std::getline(in, line))
    {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        int run, fill;
        double t0, t1, lumi, prescale, livetime, live2, lumiEvents;
        std::string det;
        if (ss >> run >> t0 >> t1 >> fill >> lumi >> prescale >> livetime >> det >> live2 >> lumiEvents)
        {
            tableRun[nRuns] = run;
            tableLumi[nRuns] = lumi;
            tableLumiEvents[nRuns] = lumiEvents;
            tableDuration[nRuns] = t1 - t0;
            tableLivetime[nRuns] = livetime;
            nRuns++;
        }
    }
    if (nRuns == 0)
    {
        printf("No runs read from %s\n", inputLumiTable);
        return;
    }

    // ---------------------------------------------------------------------------------
    // Per-run histograms of the data
    // ---------------------------------------------------------------------------------
    TFile *inputFile = TFile::Open(inputPhiData, "READ");
    TH1 *hAll = (TH1 *)inputFile->Get("hLumiBeforeBadRunEventsByRun");
    TH1 *hGood = (TH1 *)inputFile->Get("hLumiGoodRunEventsByRun");
    TProfile *pZdc = (TProfile *)inputFile->Get("pLumiBeforeBadRunZDCCoincidenceRateVsRun");
    if (!hAll || !hGood || !pZdc)
    {
        printf("Missing per-run event histograms in %s\n", inputPhiData);
        return;
    }

    // ---------------------------------------------------------------------------------
    // Loop over the runs: good or bad, events per run, sums of the luminosity
    // ---------------------------------------------------------------------------------
    FILE *summary = fopen(outDir + "luminosity.txt", "w");
    fprintf(summary, "# Integrated luminosity of the zdcmb trigger, table %s\n", inputLumiTable);
    fprintf(summary, "# good = the run has events in hLumiGoodRunEventsByRun of %s\n", inputPhiData);
    fprintf(summary, "#     run  L_int[ub^-1]    N_mudst     N_lumi     good          N/L\n");

    double lumiBeforeBadRuns = 0; // all runs of the table
    double lumiNominal = 0;       // good runs
    double lumiBadRuns = 0;       // runs that are not good
    int nGoodRuns = 0;

    TGraph *gGood = new TGraph();
    TGraph *gDropped = new TGraph();
    TGraph *gRatio = new TGraph();
    TGraph *gRatioDropped = new TGraph();
    printf("%9s %12s %10s %10s %8s %12s\n", "run", "L_int", "N_mudst", "N_lumi", "good", "N/L");
    for (int i = 0; i < nRuns; i++)
    {
        double n = hAll->GetBinContent(hAll->FindFixBin(tableRun[i]));
        bool good = hGood->GetBinContent(hGood->FindFixBin(tableRun[i])) > 0;
        double ratio = tableLumi[i] > 0 ? n / tableLumi[i] : 0;
        printf("%9d %12.6g %10.0f %10.0f %8s %12.4g\n", tableRun[i], tableLumi[i], n, tableLumiEvents[i],
               good ? "yes" : "no", ratio);
        fprintf(summary, "%9d %13.6f %10.0f %10.0f %8s %12.4g\n", tableRun[i], tableLumi[i], n, tableLumiEvents[i],
                good ? "yes" : "no", ratio);

        // Sums of the luminosity.
        lumiBeforeBadRuns += tableLumi[i];
        if (good)
        {
            lumiNominal += tableLumi[i];
            nGoodRuns++;
        }
        else
        {
            lumiBadRuns += tableLumi[i];
        }

        // Points of the plots.
        TGraph *g = good ? gGood : gDropped;
        g->SetPoint(g->GetN(), tableLumi[i], n);
        TGraph *gr = good ? gRatio : gRatioDropped;
        gr->SetPoint(gr->GetN(), i, ratio);
    }

    // ---------------------------------------------------------------------------------
    // The result
    // ---------------------------------------------------------------------------------
    printf("\nRuns removed (not in the good-run histogram):\n");
    fprintf(summary, "\n# Runs removed (not in the good-run histogram): run, L_int [ub^-1]\n");
    for (int i = 0; i < nRuns; i++)
    {
        bool good = hGood->GetBinContent(hGood->FindFixBin(tableRun[i])) > 0;
        if (good) continue;
        printf("  %d  %.6f\n", tableRun[i], tableLumi[i]);
        fprintf(summary, "%d  %.6f\n", tableRun[i], tableLumi[i]);
    }
    printf("Luminosity of the removed runs:        %.6f ub^-1 (%d runs)\n", lumiBadRuns, nRuns - nGoodRuns);
    printf("Luminosity before bad-run removal:     %.6f ub^-1 (%d runs)\n", lumiBeforeBadRuns, nRuns);
    printf("Nominal luminosity (good runs):        %.6f ub^-1 (%d runs)\n", lumiNominal, nGoodRuns);
    fprintf(summary, "\nlumi_bad_runs         %.6f ub^-1 (%d runs)\n", lumiBadRuns, nRuns - nGoodRuns);
    fprintf(summary, "lumi_before_bad_runs  %.6f ub^-1 (%d runs)\n", lumiBeforeBadRuns, nRuns);
    fprintf(summary, "lumi_nominal          %.6f ub^-1 (%d runs)\n", lumiNominal, nGoodRuns);

    TFile *outFile = new TFile(outDir + "luminosity.root", "RECREATE");
    TParameter<double> parNominal("lumi_nominal", lumiNominal);
    TParameter<double> parBefore("lumi_before_bad_runs", lumiBeforeBadRuns);
    parNominal.Write();
    parBefore.Write();
    outFile->Close();

    // Marker styles: good runs full blue, removed runs open orange.
    int blue = TColor::GetColor("#0072B2");
    int orange = TColor::GetColor("#D55E00");
    gGood->SetMarkerStyle(20);
    gGood->SetMarkerSize(1.4);
    gGood->SetMarkerColor(blue);
    gRatio->SetMarkerStyle(20);
    gRatio->SetMarkerSize(1.4);
    gRatio->SetMarkerColor(blue);
    gDropped->SetMarkerStyle(24);
    gDropped->SetMarkerSize(1.6);
    gDropped->SetMarkerColor(orange);
    gDropped->SetLineColor(orange);
    gRatioDropped->SetMarkerStyle(24);
    gRatioDropped->SetMarkerSize(1.6);
    gRatioDropped->SetMarkerColor(orange);
    gRatioDropped->SetLineColor(orange);

    // ---------------------------------------------------------------------------------
    // Figure 1, left: events per run versus L_int, with a proportional fit to the good runs
    // ---------------------------------------------------------------------------------
    TCanvas *c = new TCanvas("cLumiVsEvents", "cLumiVsEvents", 2200, 1000);
    c->Divide(2, 1, 0.001, 0.001);
    TVirtualPad *c1 = c->cd(1);
    stylePad(c1, 0.13);
    double lmax = 0, nmax = 0;
    for (int i = 0; i < nRuns; i++) lmax = std::max(lmax, tableLumi[i]);
    for (int i = 1; i <= hAll->GetNbinsX(); i++) nmax = std::max(nmax, hAll->GetBinContent(i));
    TH1 *frame = c1->DrawFrame(0, 0, 1.1 * lmax, 1.45 * nmax);
    frame->GetXaxis()->SetTitle(TString::Format("Integrated luminosity [%s]", lumiUnit.Data()));
    frame->GetYaxis()->SetTitle("Events per run (MuDST)");
    styleAxes(frame->GetXaxis(), frame->GetYaxis());

    TF1 *fit = new TF1("fLumiProp", "[0]*x", 0, 1.1 * lmax);
    fit->SetLineColor(kGray + 2);
    fit->SetLineStyle(2);
    fit->SetLineWidth(2);
    gGood->Fit(fit, "QN");
    fit->Draw("SAME");
    gGood->Draw("P SAME");
    if (gDropped->GetN() > 0) gDropped->Draw("P SAME");

    TLegend *leg = new TLegend(0.50, 0.74, 0.93, 0.925);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.033);
    leg->AddEntry(gGood, TString::Format("Good runs (%d)", gGood->GetN()), "P");
    if (gDropped->GetN() > 0) leg->AddEntry(gDropped, TString::Format("Not in GoodRun list (%d)", gDropped->GetN()), "P");
    leg->AddEntry(fit, TString::Format("N = %.4g #times L", fit->GetParameter(0)), "L");
    leg->Draw();
    annotate();

    // ---------------------------------------------------------------------------------
    // Figure 1, right: events per unit luminosity, run by run
    // ---------------------------------------------------------------------------------
    TVirtualPad *c2 = c->cd(2);
    stylePad(c2, 0.20); // room for the vertical run labels
    double rmax = 0;
    for (int i = 0; i < gRatio->GetN(); i++) rmax = std::max(rmax, gRatio->GetY()[i]);
    for (int i = 0; i < gRatioDropped->GetN(); i++) rmax = std::max(rmax, gRatioDropped->GetY()[i]);
    TH1 *frame2 = c2->DrawFrame(-0.5, 0, nRuns - 0.5, 1.45 * rmax);
    TString inverseUnit = lumiUnit.EndsWith("^{-1}") ? TString(lumiUnit(0, lumiUnit.Length() - 5)) : "(" + lumiUnit + ")^{-1}";
    frame2->GetYaxis()->SetTitle(TString::Format("Events / L_{int} [%s]", inverseUnit.Data()));
    styleAxes(frame2->GetXaxis(), frame2->GetYaxis());
    frame2->GetXaxis()->SetNdivisions(nRuns, false);
    frame2->GetXaxis()->SetLabelSize(0);
    TLatex lab;
    lab.SetTextFont(42);
    lab.SetTextSize(0.022);
    lab.SetTextAngle(90);
    lab.SetTextAlign(32);
    for (int i = 0; i < nRuns; i++) lab.DrawLatex(i, -0.02 * 1.45 * rmax, TString::Format("%d", tableRun[i]));
    TF1 *mean = new TF1("fMean", "[0]", -0.5, nRuns - 0.5);
    mean->SetParameter(0, fit->GetParameter(0));
    mean->SetLineColor(kGray + 2);
    mean->SetLineStyle(2);
    mean->SetLineWidth(2);
    mean->Draw("SAME");
    gRatio->Draw("P SAME");
    if (gRatioDropped->GetN() > 0) gRatioDropped->Draw("P SAME");
    TLegend *leg2 = new TLegend(0.50, 0.74, 0.93, 0.925);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetTextFont(42);
    leg2->SetTextSize(0.033);
    leg2->AddEntry(gRatio, "Good runs", "P");
    if (gRatioDropped->GetN() > 0) leg2->AddEntry(gRatioDropped, "Not in GoodRun list", "P");
    leg2->AddEntry(mean, "Fit slope (good runs)", "L");
    leg2->Draw();
    annotate();
    c->Print(outDir + "lumi_vs_events.png");
    c->Print(outDir + "lumi_vs_events.pdf");

    // ---------------------------------------------------------------------------------
    // Figure 2: ZDC coincidence rate x live time versus L_int
    // ---------------------------------------------------------------------------------
    // Runs below minLumi (20191015, 20193019: ~no events) have an ill-defined event-averaged
    // rate and are left out of the cross-section panel.
    const double minLumi = 0.01;
    TGraph *zGood = new TGraph();
    TGraph *zDropped = new TGraph();
    TGraph *sGood = new TGraph();
    TGraph *sDropped = new TGraph();
    int nSkipped = 0;
    printf("\n%9s %10s %8s %10s %12s %12s\n", "run", "<R_ZDC>", "dt[s]", "livetime", "N_ZDC,live", "sigma[b]");
    fprintf(summary, "\n#     run    <R_ZDC>    dt[s]   livetime   N_ZDC,live     sigma[b]\n");
    for (int i = 0; i < nRuns; i++)
    {
        int bin = pZdc->FindFixBin(tableRun[i]);
        double rate = pZdc->GetBinContent(bin);
        double nZdc = rate * tableDuration[i] * tableLivetime[i];
        double sigma = tableLumi[i] > 0 ? nZdc / tableLumi[i] * 1e-6 : 0; // ub -> b
        bool good = hGood->GetBinContent(hGood->FindFixBin(tableRun[i])) > 0;
        printf("%9d %10.1f %8.0f %10.4f %12.4g %12.4g\n", tableRun[i], rate, tableDuration[i], tableLivetime[i], nZdc, sigma);
        fprintf(summary, "%9d %10.1f %8.0f %10.4f %12.4g %12.4g\n", tableRun[i], rate, tableDuration[i], tableLivetime[i], nZdc, sigma);
        TGraph *g = good ? zGood : zDropped;
        g->SetPoint(g->GetN(), tableLumi[i], nZdc);
        if (tableLumi[i] < minLumi || pZdc->GetBinEntries(bin) <= 0)
        {
            nSkipped++;
            continue;
        }
        TGraph *gs = good ? sGood : sDropped;
        gs->SetPoint(gs->GetN(), rate, sigma);
    }
    zGood->SetMarkerStyle(20);
    zGood->SetMarkerSize(1.4);
    zGood->SetMarkerColor(blue);
    sGood->SetMarkerStyle(20);
    sGood->SetMarkerSize(1.4);
    sGood->SetMarkerColor(blue);
    zDropped->SetMarkerStyle(24);
    zDropped->SetMarkerSize(1.6);
    zDropped->SetMarkerColor(orange);
    sDropped->SetMarkerStyle(24);
    sDropped->SetMarkerSize(1.6);
    sDropped->SetMarkerColor(orange);

    // Left: live ZDC coincidences versus L_int, proportional fit to the good runs.
    TCanvas *cz = new TCanvas("cZdcVsLumi", "cZdcVsLumi", 2200, 1000);
    cz->Divide(2, 1, 0.001, 0.001);
    TVirtualPad *z1 = cz->cd(1);
    stylePad(z1, 0.13);
    double zmax = 0;
    for (int i = 0; i < zGood->GetN(); i++) zmax = std::max(zmax, zGood->GetY()[i]);
    for (int i = 0; i < zDropped->GetN(); i++) zmax = std::max(zmax, zDropped->GetY()[i]);
    TH1 *zframe = z1->DrawFrame(0, 0, 1.1 * lmax, 1.45 * zmax);
    zframe->GetXaxis()->SetTitle(TString::Format("Integrated luminosity [%s]", lumiUnit.Data()));
    zframe->GetYaxis()->SetTitle("#LT R_{ZDC} #GT #times t_{run} #times livetime");
    styleAxes(zframe->GetXaxis(), zframe->GetYaxis());
    TF1 *zfit = new TF1("fZdcProp", "[0]*x", 0, 1.1 * lmax);
    zfit->SetLineColor(kGray + 2);
    zfit->SetLineStyle(2);
    zfit->SetLineWidth(2);
    zGood->Fit(zfit, "QN");
    zfit->Draw("SAME");
    zGood->Draw("P SAME");
    if (zDropped->GetN() > 0) zDropped->Draw("P SAME");
    TLegend *zleg = new TLegend(0.50, 0.74, 0.93, 0.925);
    zleg->SetBorderSize(0);
    zleg->SetFillStyle(0);
    zleg->SetTextFont(42);
    zleg->SetTextSize(0.033);
    zleg->AddEntry(zGood, TString::Format("Good runs (%d)", zGood->GetN()), "P");
    if (zDropped->GetN() > 0) zleg->AddEntry(zDropped, TString::Format("Not in GoodRun list (%d)", zDropped->GetN()), "P");
    zleg->AddEntry(zfit, TString::Format("slope = %.3g b", zfit->GetParameter(0) * 1e-6), "L");
    zleg->Draw();
    annotate();

    // Right: implied ZDC cross section per run versus its mean coincidence rate.
    TVirtualPad *z2 = cz->cd(2);
    stylePad(z2, 0.13);
    double smax = 0, rmaxZ = 0;
    for (int i = 0; i < sGood->GetN(); i++)
    {
        smax = std::max(smax, sGood->GetY()[i]);
        rmaxZ = std::max(rmaxZ, sGood->GetX()[i]);
    }
    for (int i = 0; i < sDropped->GetN(); i++)
    {
        smax = std::max(smax, sDropped->GetY()[i]);
        rmaxZ = std::max(rmaxZ, sDropped->GetX()[i]);
    }
    TH1 *sframe = z2->DrawFrame(0, 0, 1.1 * rmaxZ, 1.45 * smax); // y axis from zero
    sframe->GetXaxis()->SetTitle("#LT R_{ZDC} #GT [Hz]");
    sframe->GetYaxis()->SetTitle("#LT R_{ZDC} #GT t_{run} livetime / L_{int} [b]");
    styleAxes(sframe->GetXaxis(), sframe->GetYaxis());
    TF1 *sline = new TF1("fZdcSigma", "[0]", 0, 1.1 * rmaxZ);
    sline->SetParameter(0, zfit->GetParameter(0) * 1e-6);
    sline->SetLineColor(kGray + 2);
    sline->SetLineStyle(2);
    sline->SetLineWidth(2);
    sline->Draw("SAME");
    sGood->Draw("P SAME");
    if (sDropped->GetN() > 0) sDropped->Draw("P SAME");
    TLegend *sleg = new TLegend(0.50, 0.74, 0.93, 0.925);
    sleg->SetBorderSize(0);
    sleg->SetFillStyle(0);
    sleg->SetTextFont(42);
    sleg->SetTextSize(0.033);
    sleg->AddEntry(sGood, "Good runs", "P");
    if (sDropped->GetN() > 0) sleg->AddEntry(sDropped, "Not in GoodRun list", "P");
    sleg->AddEntry(sline, "Fit slope (left panel)", "L");
    sleg->Draw();
    annotate();
    if (nSkipped > 0)
    {
        TLatex note;
        note.SetNDC();
        note.SetTextFont(42);
        note.SetTextSize(0.028);
        note.DrawLatex(0.18, 0.17, TString::Format("%d run(s) with L_{int} < %g %s not shown", nSkipped, minLumi, lumiUnit.Data()));
    }
    cz->Print(outDir + "zdc_rate_vs_lumi.png");
    cz->Print(outDir + "zdc_rate_vs_lumi.pdf");

    // Slopes of the two proportional fits, for the summary.
    printf("\nEvents per unit luminosity (fit, good runs): %.6g per ub^-1\n", fit->GetParameter(0));
    printf("ZDC cross section (fit, good runs): %.4f b\n", zfit->GetParameter(0) * 1e-6);
    fprintf(summary, "\nevents_per_lumi  %.6g per ub^-1 (proportional fit, good runs)\n", fit->GetParameter(0));
    fprintf(summary, "zdc_cross_section  %.4f b (proportional fit, good runs)\n", zfit->GetParameter(0) * 1e-6);
    fclose(summary);
}
