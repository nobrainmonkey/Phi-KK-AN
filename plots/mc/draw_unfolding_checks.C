// Run from plots/mc/, after the check steps of both chains:   root -l -b -q draw_unfolding_checks.C
//     (cd results/<sample>; root -l -b -q 'check_unfolding_closure.C("nominal")'; root -l -b -q 'check_unfolding_toys.C("nominal")')
//
// CHECKS OF THE UNFOLDING: closure, stress test, prior check and toy experiments.
// The MC is split in two independent halves: A (even source entries) gives the response and the
// prior, B (odd entries) plays the data. R (the sideband ratio) is fixed in all of these checks.
//
//   3A  same-slope closure:   A unfolds B, both with the nominal generated pT shape
//   3B  reweighted stress:    A (nominal shape) unfolds B generated with another slope
//   3C  prior check on data:  the data unfolded with the response and prior of another slope,
//                             divided by the nominal result
//   toys  10000 experiments at the statistics of the data, A unfolds B
// Alternative slopes: coherent: the slope fitted to the phi data ("phi"). Incoherent: the lower and
// upper bound of the slope fitted to the phi data ("low", "high"), and the rho slope ("rho"), which
// is a DELIBERATE SABOTAGE: a slope known to be wrong, shown to see the method fail in rapidity.
//
// Reads   ../../results/<sample>/output/nominal/unfolding_checks/unfolding_closure.root, unfolding_toys.root
// Writes, for <sample> = coherent, incoherent and <x> = pt, y
//   closure_3A_<x>_<sample>.pdf             3A for 1, 2, 3, 5 iterations
//   stress_3B_<x>_<sample>[_<model>].pdf    3B (coherent: phi; incoherent: one file per model low, high, rho)
//   prior_3C_<x>_<sample>[_<model>].pdf     3C
//   toys_bias_<x>_<sample>.pdf              mean of (unfolded - truth) at 3 iterations, for every truth
//   toys_bias_iterations_<x>_<sample>.pdf   the same against the number of iterations, for the reweighted truth
//   toys_error_<x>_<sample>.pdf             reported error over the spread of the toys
//   toys_pull_<x>_<sample>.pdf              pull width with each toy's own error and with one fixed error per bin
//   toys_coverage_<x>_<sample>.pdf          fraction of toys with the truth inside +- the reported error
//   unfolding_checks_numbers.txt            the numbers of the plots
#include "../NoteStyle.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

// One panel: a quantity per analysis bin for the iterations 1, 2, 3, 5 (histograms <prefix>_iter<k> of the file).
// The points of 3 iterations (the number used in the analysis) are black and carry the error bars.
void drawIterations(TFile *file, TString prefix, TString fileName, const char *xTitle, const char *yTitle, double yLow, double yHigh, const char *line3, const char *line4,
                    FILE *numbers)
{
    const int nShown = 4;
    const int iterations[nShown] = {1, 2, 3, 5};
    const int color[nShown] = {5, 2, 0, 1};        // grey, blue, black, red
    const int marker[nShown] = {24, 25, 20, 26};   // open circle, open square, filled circle, open triangle
    TH1D *first = (TH1D *)file->Get(prefix + "_iter1");
    if (!first)
    {
        printf("draw_unfolding_checks.C: %s_iter1 is missing\n", prefix.Data());
        return;
    }
    double xLow = first->GetXaxis()->GetXmin(), xHigh = first->GetXaxis()->GetXmax();
    TCanvas *c = noteCanvas("c_" + fileName);
    noteFrame(c, xLow, yLow, xHigh, yHigh, xTitle, yTitle);
    TLine *zero = new TLine(xLow, 0, xHigh, 0);
    zero->SetLineColor(noteColor(5));
    zero->SetLineStyle(2);
    zero->Draw();
    TLegend *legend = noteLegend(0.66, 0.925 - 0.051 * nShown, 0.93, 0.925);
    fprintf(numbers, "%s\n", fileName.Data());
    for (int k = 0; k < nShown; k++)
    {
        TH1D *hist = (TH1D *)file->Get(prefix + Form("_iter%d", iterations[k]));
        TGraphErrors *graph = new TGraphErrors();
        fprintf(numbers, "  %d iteration(s):", iterations[k]);
        for (int b = 1; b <= hist->GetNbinsX(); b++)
        {
            graph->SetPoint(b - 1, hist->GetBinCenter(b), hist->GetBinContent(b));
            graph->SetPointError(b - 1, 0, iterations[k] == 3 ? hist->GetBinError(b) : 0);
            fprintf(numbers, "  %+.2f", hist->GetBinContent(b));
            if (hist->GetBinError(b) > 0) fprintf(numbers, " +- %.2f", hist->GetBinError(b));
        }
        fprintf(numbers, "\n");
        noteGraph(graph, color[k]);
        graph->SetMarkerStyle(marker[k]);
        graph->SetLineStyle(iterations[k] == 3 ? 1 : 2);
        graph->Draw("LP SAME");
        legend->AddEntry(graph, Form("%d iteration%s", iterations[k], iterations[k] == 1 ? "" : "s"), "lp");
    }
    legend->Draw();
    noteLabel(line3, line4);
    c->Print(fileName + ".pdf");
}

void draw_unfolding_checks()
{
    setNoteStyle();
    FILE *numbers = fopen("unfolding_checks_numbers.txt", "w");
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}, embedding", "Incoherent #phi #rightarrow K^{+}K^{-}, embedding"};
    const char *dataLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}, data", "Incoherent #phi #rightarrow K^{+}K^{-}, data"};
    const char *variable[2] = {"pt", "y"};
    const char *axis[2] = {"Pair p_{T} [GeV/c]", "Pair y"};
    // range of the vertical axis in percent: [sample][variable]
    const double range[2][2] = {{9, 9}, {7, 7}};

    // alternative slopes of each sample: name in the files, text on the plot
    const int nModels[2] = {1, 3};
    const char *modelName[2][3] = {{"phi", "", ""}, {"low", "high", "rho"}};
    const char *stressText[2][3] = {{"A: #rho^{0} shape; B: slope fitted to #phi", "", ""},
                                    {"B: lower bound of the #phi slope", "B: upper bound of the #phi slope", "B: #rho^{0} slope (deliberate sabotage)"}};
    const char *priorText[2][3] = {{"Prior: slope fitted to #phi / #rho^{0} shape", "", ""},
                                   {"Prior: lower bound of the #phi slope / nominal", "Prior: upper bound of the #phi slope / nominal", "Prior: #rho^{0} slope (sabotage) / nominal"}};

    for (int s = 0; s < 2; s++)
    {
        TFile *closureFile = TFile::Open(Form("../../results/%s/output/nominal/unfolding_checks/unfolding_closure.root", sample[s]));
        TFile *toyFile = TFile::Open(Form("../../results/%s/output/nominal/unfolding_checks/unfolding_toys.root", sample[s]));
        for (int v = 0; v < 2; v++)
        {
            // 3A, 3B, 3C
            drawIterations(closureFile, Form("closure_%s", variable[v]), Form("closure_3A_%s_%s", variable[v], sample[s]), axis[v], "Unfolded / generated #minus 1 [%]", -range[s][v],
                           2 * range[s][v], sampleLine[s], "Half A unfolds half B, same shape", numbers);
            for (int m = 0; m < nModels[s]; m++)
            {
                TString suffix = s == 0 ? "" : Form("_%s", modelName[s][m]);
                drawIterations(closureFile, Form("stress_%s_%s", modelName[s][m], variable[v]), Form("stress_3B_%s_%s", variable[v], sample[s]) + suffix, axis[v],
                               "Unfolded / generated #minus 1 [%]", -range[s][v], 2 * range[s][v], sampleLine[s], stressText[s][m], numbers);
                drawIterations(closureFile, Form("prior_%s_%s", modelName[s][m], variable[v]), Form("prior_3C_%s_%s", variable[v], sample[s]) + suffix, axis[v],
                               "Alternative / nominal #minus 1 [%]", -range[s][v], 2 * range[s][v], dataLine[s], priorText[s][m], numbers);
            }

            // ---------------------------------------------------------------------------------
            // Toys. Truths of the toys: coherent rho (nominal), phi; incoherent phi (nominal), low, high.
            // ---------------------------------------------------------------------------------
            const int nTruths = s == 0 ? 2 : 3;
            const char *truthName[3] = {s == 0 ? "rho" : "phi", s == 0 ? "phi" : "low", "high"};
            const char *truthLabel[3] = {"Truth: nominal shape", s == 0 ? "Truth: slope fitted to #phi" : "Truth: lower bound of the slope", "Truth: upper bound of the slope"};
            const int truthColor[3] = {0, 1, 2};
            const int truthMarker[3] = {20, 24, 25};
            TH1D *reference = (TH1D *)toyFile->Get(Form("toys_bias_%s_%s_iter3", variable[v], truthName[0]));
            double xLow = reference->GetXaxis()->GetXmin(), xHigh = reference->GetXaxis()->GetXmax();
            int nBins = reference->GetNbinsX();

            // bias, reported error over spread, coverage: one point per bin and truth, 3 iterations
            const int nPlots = 3;
            const char *plotName[nPlots] = {"bias", "error", "coverage"};
            const char *plotTitle[nPlots] = {"Mean of (unfolded #minus truth) [% of truth]", "Reported error / spread of the toys", "Truth inside #pm reported error [% of toys]"};
            const double plotLow[nPlots] = {-range[s][v], 0.90, 60}, plotHigh[nPlots] = {2 * range[s][v], 1.14, 78};
            const double plotReference[nPlots] = {0, 1, 68.27};
            for (int k = 0; k < nPlots; k++)
            {
                TCanvas *c = noteCanvas(Form("c_toys_%s_%s_%d", plotName[k], variable[v], s));
                noteFrame(c, xLow, plotLow[k], xHigh, plotHigh[k], axis[v], plotTitle[k]);
                TLine *line = new TLine(xLow, plotReference[k], xHigh, plotReference[k]);
                line->SetLineColor(noteColor(5));
                line->SetLineStyle(2);
                line->Draw();
                TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * nTruths, 0.93, 0.925);
                fprintf(numbers, "toys_%s_%s_%s (3 iterations)\n", plotName[k], variable[v], sample[s]);
                for (int t = 0; t < nTruths; t++)
                {
                    TH1D *hist = (TH1D *)toyFile->Get(Form("toys_%s_%s_%s_iter3", k == 1 ? "pullfixed" : plotName[k], variable[v], truthName[t]));
                    TGraphErrors *graph = new TGraphErrors();
                    fprintf(numbers, "  truth %s:", truthName[t]);
                    for (int b = 1; b <= nBins; b++)
                    {
                        // "pullfixed" is spread / reported error; the plot shows its inverse
                        double value = k == 1 ? 1.0 / hist->GetBinContent(b) : hist->GetBinContent(b);
                        double shift = (t - 0.5 * (nTruths - 1)) * 0.10 * hist->GetBinWidth(b);
                        graph->SetPoint(b - 1, hist->GetBinCenter(b) + shift, value);
                        graph->SetPointError(b - 1, 0, k == 1 ? 0 : hist->GetBinError(b));
                        fprintf(numbers, "  %.3f", value);
                    }
                    fprintf(numbers, "\n");
                    noteGraph(graph, truthColor[t]);
                    graph->SetMarkerStyle(truthMarker[t]);
                    graph->Draw("P SAME");
                    legend->AddEntry(graph, truthLabel[t], "p");
                }
                legend->Draw();
                noteLabel(sampleLine[s], "10000 toys at the data statistics", "3 iterations");
                c->Print(Form("toys_%s_%s_%s.pdf", plotName[k], variable[v], sample[s]));
            }

            // pull width with each toy's own error and with one fixed error per bin (nominal truth, 3 iterations)
            {
                TH1D *own = (TH1D *)toyFile->Get(Form("toys_pull_%s_%s_iter3", variable[v], truthName[0]));
                TH1D *fixed = (TH1D *)toyFile->Get(Form("toys_pullfixed_%s_%s_iter3", variable[v], truthName[0]));
                TCanvas *c = noteCanvas(Form("c_toys_pull_%s_%d", variable[v], s));
                noteFrame(c, xLow, 0.8, xHigh, 1.7, axis[v], "Width of (unfolded #minus truth) / error");
                TLine *line = new TLine(xLow, 1, xHigh, 1);
                line->SetLineColor(noteColor(5));
                line->SetLineStyle(2);
                line->Draw();
                TGraphErrors *graphOwn = new TGraphErrors(), *graphFixed = new TGraphErrors();
                fprintf(numbers, "toys_pull_%s_%s (3 iterations, nominal truth): own error, fixed error\n ", variable[v], sample[s]);
                for (int b = 1; b <= nBins; b++)
                {
                    graphOwn->SetPoint(b - 1, own->GetBinCenter(b) - 0.06 * own->GetBinWidth(b), own->GetBinContent(b));
                    graphFixed->SetPoint(b - 1, own->GetBinCenter(b) + 0.06 * own->GetBinWidth(b), fixed->GetBinContent(b));
                    fprintf(numbers, "  %.3f %.3f", own->GetBinContent(b), fixed->GetBinContent(b));
                }
                fprintf(numbers, "\n");
                noteGraph(graphOwn, 2);
                graphOwn->SetMarkerStyle(24);
                noteGraph(graphFixed, 0);
                graphFixed->SetMarkerStyle(20);
                graphOwn->Draw("P SAME");
                graphFixed->Draw("P SAME");
                TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 2, 0.93, 0.925);
                legend->AddEntry(graphOwn, "Error of each toy", "p");
                legend->AddEntry(graphFixed, "One error per bin", "p");
                legend->Draw();
                noteLabel(sampleLine[s], "10000 toys at the data statistics", "3 iterations, nominal truth");
                c->Print(Form("toys_pull_%s_%s.pdf", variable[v], sample[s]));
            }

            // bias against the number of iterations, for the reweighted truth (coherent: phi; incoherent: upper bound)
            {
                const int nIterations = 5;
                const int iterations[nIterations] = {1, 2, 3, 5, 10};
                const char *truth = s == 0 ? "phi" : "high";
                TCanvas *c = noteCanvas(Form("c_toys_bias_iterations_%s_%d", variable[v], s));
                TH1F *frame = noteFrame(c, 0.5, -range[s][v], 10.5, 2 * range[s][v], "Number of iterations", "Mean of (unfolded #minus truth) [% of truth]");
                frame->GetXaxis()->SetNdivisions(10);
                TLine *line = new TLine(0.5, 0, 10.5, 0);
                line->SetLineColor(noteColor(5));
                line->SetLineStyle(2);
                line->Draw();
                // one column on the right, so that the legend stays clear of the text on the left
                TLegend *legend = noteLegend(0.66, 0.925 - 0.051 * nBins, 0.93, 0.925);
                fprintf(numbers, "toys_bias_iterations_%s_%s (truth %s): rows = bins, columns = 1, 2, 3, 5, 10 iterations\n", variable[v], sample[s], truth);
                for (int b = 1; b <= nBins; b++)
                {
                    TGraphErrors *graph = new TGraphErrors();
                    fprintf(numbers, " ");
                    for (int k = 0; k < nIterations; k++)
                    {
                        TH1D *hist = (TH1D *)toyFile->Get(Form("toys_bias_%s_%s_iter%d", variable[v], truth, iterations[k]));
                        graph->SetPoint(k, iterations[k], hist->GetBinContent(b));
                        graph->SetPointError(k, 0, hist->GetBinError(b));
                        fprintf(numbers, "  %+.2f +- %.2f", hist->GetBinContent(b), hist->GetBinError(b));
                    }
                    fprintf(numbers, "\n");
                    noteGraph(graph, (b - 1) % 5);
                    graph->SetMarkerStyle(noteMarkerStyle((b - 1) % 6));
                    graph->SetLineStyle(b <= 5 ? 1 : 2);
                    graph->Draw("LP SAME");
                    if (v == 0) legend->AddEntry(graph, Form("%.3f #minus %.3f", reference->GetXaxis()->GetBinLowEdge(b), reference->GetXaxis()->GetBinUpEdge(b)), "lp");
                    else legend->AddEntry(graph, Form("%.2f to %.2f", reference->GetXaxis()->GetBinLowEdge(b), reference->GetXaxis()->GetBinUpEdge(b)), "lp");
                }
                noteCutLine(3, -range[s][v], 0.55 * range[s][v]);
                legend->Draw();
                noteLabel(sampleLine[s], "10000 toys at the data statistics", s == 0 ? "Truth: slope fitted to #phi" : "Truth: upper bound of the slope");
                c->Print(Form("toys_bias_iterations_%s_%s.pdf", variable[v], sample[s]));
            }
        }
    }
    fclose(numbers);
}
