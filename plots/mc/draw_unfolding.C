// Run from plots/mc/:   root -l -b -q draw_unfolding.C
//
// RESPONSE MATRICES, UNFOLDING AND THE COMPARISON OF THE CORRECTIONS (steps 16-18 of the coherent chain;
// 17-19 of the incoherent chain). Nominal correction: coherent = 1-D unfolding with 3 iterations (the
// pair-pT resolution is comparable to the bins), incoherent = 1-D bin by bin (no migration). The other
// corrections are cross-checks; the largest difference is the "correction method" systematic uncertainty.
//
//   Migration matrix: for the selected pairs generated in truth bin j, the fraction reconstructed in bin i.
//   Truth bins = the analysis bins plus outer bins (pT: one bin above the measured range; y: one on each side).
//   Unfolding: iterative (D'Agostini), 3 iterations, prior = the weighted generated spectrum of the
//   embedding; the data yields are first multiplied by the fraction of selected pairs generated inside
//   the truth acceptance (feed-in correction). The statistical covariance is propagated through the iterations.
//
// Reads   ../../results/<sample>/output/nominal/cross_section/cross_section.root   corrected_<x>_sideband_<binbybin|binbybin2d|unfolding>
//         ../../results/<sample>/output/nominal/response/response.root     hMigration (pT at the top, y in rapidity/)
//         ../../results/<sample>/output/nominal/unfolding/unfolding.root   dN_d<x>_sideband, bbb_dN_d<x>_sideband,
//             the result with the alternative prior, data_<x>_sideband, folded_<x>_sideband, relErr_<x>_bin<k>_sideband, corr_<x>_sideband
// Writes, for <sample> = coherent, incoherent and <x> = pt, y
//   migration_<x>_<sample>.pdf             the migration matrix
//   unfolding_<x>_<sample>.pdf             the three corrections and the alternative prior; the nominal one of the sample in black
//   unfolding_ratio_<x>_<sample>.pdf       the cross-checks divided by the nominal correction
//   correction_errors_<x>_<sample>.pdf     relative statistical error of every bin for the three corrections
//   unfolding_refolding_<x>_<sample>.pdf   the unfolded spectrum folded back, against the data yields
//   unfolding_iterations_<x>_<sample>.pdf  relative statistical error of every bin against the number of iterations
//   unfolding_correlation_<x>_<sample>.pdf correlation matrix of the unfolded bins
//   unfolding_numbers.txt                  ratios unfolded / bin by bin, refolding chi2
#include "../NoteStyle.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

void draw_unfolding()
{
    setNoteStyle();
    FILE *numbers = fopen("unfolding_numbers.txt", "w");
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}", "Incoherent #phi #rightarrow K^{+}K^{-}"};
    const char *altPrior[2] = {"phi_prior", "alt_prior"};                                  // name of the alternative-prior result in the two chains
    const char *altLabel[2] = {"Unfolding, prior with the #phi slope", "Unfolding, prior at the upper b"};
    const char *variable[2] = {"pt", "y"};
    const char *recoAxis[2] = {"Reconstructed pair p_{T} [GeV/c]", "Reconstructed pair y"};
    const char *truthAxis[2] = {"Generated pair p_{T} [GeV/c]", "Generated pair y"};
    const char *axis[2] = {"Pair p_{T} [GeV/c]", "Pair y"};
    const char *yieldAxis[2] = {"dN/dp_{T} [(GeV/c)^{-1}]", "dN/dy"};

    for (int s = 0; s < 2; s++)
    {
        TFile *response = TFile::Open(Form("../../results/%s/output/nominal/response/response.root", sample[s]));
        TFile *unfolding = TFile::Open(Form("../../results/%s/output/nominal/unfolding/unfolding.root", sample[s]));
        TFile *crossSection = TFile::Open(Form("../../results/%s/output/nominal/cross_section/cross_section.root", sample[s]));
        int nIterations = ((TParameter<int> *)unfolding->Get("nIter"))->GetVal();
        fprintf(numbers, "=== %s: %d iterations ===\n", sample[s], nIterations);

        for (int v = 0; v < 2; v++)
        {
            // -------------------------------------------------------------------------
            // Migration matrix
            // -------------------------------------------------------------------------
            TH2D *migration = (TH2D *)response->Get(v == 0 ? "hMigration" : "rapidity/hMigration");
            {
                TCanvas *c = noteCanvas(Form("c_migration_%s_%d", variable[v], s), true);
                noteHist2D(migration);
                migration->GetXaxis()->SetTitle(recoAxis[v]);
                migration->GetYaxis()->SetTitle(truthAxis[v]);
                migration->GetZaxis()->SetTitle("Fraction of the selected pairs of a truth bin");
                migration->GetZaxis()->SetTitleOffset(1.25);
                migration->GetZaxis()->SetTitleSize(0.040);
                migration->SetMinimum(0);
                migration->SetMaximum(1);
                migration->SetMarkerSize(s == 0 ? 1.6 : 1.1);
                migration->SetMarkerColor(kBlack);
                gStyle->SetPaintTextFormat(".2f");
                migration->Draw("COLZ TEXT");
                c->Print(Form("migration_%s_%s.pdf", variable[v], sample[s]));
                // diagonal elements: reco bin i against truth bin of the same range
                fprintf(numbers, "migration %s, fraction reconstructed in the bin it was generated in:", variable[v]);
                for (int ix = 1; ix <= migration->GetNbinsX(); ix++)
                {
                    int iy = migration->GetYaxis()->FindBin(migration->GetXaxis()->GetBinCenter(ix));
                    fprintf(numbers, " %.3f", migration->GetBinContent(ix, iy));
                }
                fprintf(numbers, "\n");
            }

            // -------------------------------------------------------------------------
            // The three corrections side by side: 1-D bin by bin, 2-D bin by bin (cells corrected, then
            // projected), unfolding with 3 iterations; and the unfolding with the alternative prior.
            // The nominal one of the sample is drawn as the result (black filled circles):
            // coherent = unfolding, incoherent = 1-D bin by bin. All with the sideband yield.
            // -------------------------------------------------------------------------
            TH1D *unfolded = (TH1D *)unfolding->Get(Form("dN_d%s_sideband", variable[v]));
            TH1D *alternative = (TH1D *)unfolding->Get(Form("%s_dN_d%s_sideband", altPrior[s], variable[v]));
            const int nMethods = 3;
            const char *methodName[nMethods] = {"binbybin", "binbybin2d", "unfolding"};
            const char *methodLabel[nMethods] = {"1-D bin by bin", "2-D bin by bin, projected", Form("Unfolding, %d iterations", nIterations)};
            const int nominalMethod = s == 0 ? 2 : 0;
            TH1D *corrected[nMethods];
            for (int k = 0; k < nMethods; k++) corrected[k] = (TH1D *)crossSection->Get(Form("corrected_%s_sideband_%s", variable[v], methodName[k]));
            int nBinsX = unfolded->GetNbinsX();
            fprintf(numbers, "corrected yields per bin, %s (nominal: %s)\n", variable[v], methodName[nominalMethod]);
            for (int k = 0; k < nMethods; k++)
            {
                fprintf(numbers, "  %-11s", methodName[k]);
                for (int b = 1; b <= nBinsX; b++) fprintf(numbers, "  %8.1f +- %6.1f", corrected[k]->GetBinContent(b), corrected[k]->GetBinError(b));
                fprintf(numbers, "\n  %-11s", "  / nominal");
                for (int b = 1; b <= nBinsX; b++) fprintf(numbers, "  %8.3f          ", corrected[k]->GetBinContent(b) / corrected[nominalMethod]->GetBinContent(b));
                fprintf(numbers, "\n  %-11s", "  rel. err.");
                for (int b = 1; b <= nBinsX; b++) fprintf(numbers, "  %7.1f%%          ", 100 * corrected[k]->GetBinError(b) / corrected[k]->GetBinContent(b));
                fprintf(numbers, "\n");
            }
            fprintf(numbers, "  alternative prior / unfolded:");
            for (int b = 1; b <= nBinsX; b++) fprintf(numbers, " %.4f", alternative->GetBinContent(b) / unfolded->GetBinContent(b));
            fprintf(numbers, "\n");
            // order of drawing and style: the nominal first in the legend, black filled circles
            int order[nMethods] = {nominalMethod, 0, 0};
            int next = 1;
            for (int k = 0; k < nMethods; k++)
                if (k != nominalMethod) order[next++] = k;
            const int styleColor[nMethods] = {0, 1, 2};      // black, red, blue
            const int styleMarker[nMethods] = {20, 24, 25};  // filled circle, open circle, open square
            const double offset[nMethods] = {0.0, -0.14, 0.14}; // in units of the bin width
            {
                double top = 0;
                for (int k = 0; k < nMethods; k++)
                    for (int b = 1; b <= nBinsX; b++) top = std::max(top, (corrected[k]->GetBinContent(b) + corrected[k]->GetBinError(b)) / unfolded->GetBinWidth(b));
                double xLow = unfolded->GetXaxis()->GetXmin(), xHigh = unfolded->GetXaxis()->GetXmax();
                TCanvas *c = noteCanvas(Form("c_unfolded_%s_%d", variable[v], s));
                noteFrame(c, xLow, 0, xHigh, 1.65 * top, axis[v], yieldAxis[v]);
                noteHist(alternative, 5, false);
                alternative->SetLineStyle(2);
                alternative->Draw("HIST SAME");
                TLegend *legend = noteLegend(0.46, 0.925 - 0.051 * 4, 0.93, 0.925);
                TGraphErrors *graph[nMethods];
                for (int n = nMethods - 1; n >= 0; n--)
                {
                    int k = order[n];
                    graph[n] = new TGraphErrors();
                    for (int b = 1; b <= nBinsX; b++)
                    {
                        double width = unfolded->GetBinWidth(b);
                        graph[n]->SetPoint(b - 1, unfolded->GetBinCenter(b) + offset[n] * width, corrected[k]->GetBinContent(b) / width);
                        graph[n]->SetPointError(b - 1, 0, corrected[k]->GetBinError(b) / width);
                    }
                    noteGraph(graph[n], styleColor[n]);
                    graph[n]->SetMarkerStyle(styleMarker[n]);
                    graph[n]->Draw("P SAME");
                }
                for (int n = 0; n < nMethods; n++) legend->AddEntry(graph[n], Form("%s%s", methodLabel[order[n]], n == 0 ? " (nominal)" : ""), "lep");
                legend->AddEntry(alternative, altLabel[s], "l");
                legend->Draw();
                noteLabel(sampleLine[s], "Statistical errors");
                c->Print(Form("unfolding_%s_%s.pdf", variable[v], sample[s]));

                // ratio of the two cross-checks and of the alternative prior to the nominal
                TCanvas *cRatio = noteCanvas(Form("c_unfolded_ratio_%s_%d", variable[v], s));
                double ratioLow = s == 0 ? 0.80 : 0.85, ratioHigh = s == 0 ? 1.25 : 1.20;
                noteFrame(cRatio, xLow, ratioLow, xHigh, ratioHigh, axis[v], "Ratio to the nominal correction");
                TLine *one = new TLine(xLow, 1, xHigh, 1);
                one->SetLineColor(noteColor(5));
                one->SetLineStyle(2);
                one->Draw();
                TLegend *legendRatio = noteLegend(0.46, 0.925 - 0.051 * 3, 0.93, 0.925);
                for (int n = 1; n < nMethods; n++)
                {
                    int k = order[n];
                    TGraphErrors *ratioGraph = new TGraphErrors();
                    for (int b = 1; b <= nBinsX; b++)
                    {
                        ratioGraph->SetPoint(b - 1, unfolded->GetBinCenter(b) + offset[n] * unfolded->GetBinWidth(b), corrected[k]->GetBinContent(b) / corrected[nominalMethod]->GetBinContent(b));
                        ratioGraph->SetPointError(b - 1, 0, 0);
                    }
                    noteGraph(ratioGraph, styleColor[n]);
                    ratioGraph->SetMarkerStyle(styleMarker[n]);
                    ratioGraph->SetMarkerSize(1.6);
                    ratioGraph->Draw("P SAME");
                    legendRatio->AddEntry(ratioGraph, methodLabel[k], "p");
                }
                // the alternative prior is an unfolded result: its ratio to the unfolded one, times unfolded / nominal
                TH1D *alternativeRatio = (TH1D *)alternative->Clone(Form("alternative_ratio_%s_%d", variable[v], s));
                for (int b = 1; b <= nBinsX; b++)
                    alternativeRatio->SetBinContent(b, alternative->GetBinContent(b) / unfolded->GetBinContent(b) * corrected[2]->GetBinContent(b) / corrected[nominalMethod]->GetBinContent(b));
                noteHist(alternativeRatio, 5, false);
                alternativeRatio->SetLineStyle(2);
                alternativeRatio->Draw("HIST SAME");
                legendRatio->AddEntry(alternativeRatio, altLabel[s], "l");
                legendRatio->Draw();
                noteLabel(sampleLine[s], Form("Nominal: %s", s == 0 ? "unfolding" : "1-D bin by bin"));
                cRatio->Print(Form("unfolding_ratio_%s_%s.pdf", variable[v], sample[s]));

                // relative statistical error of every bin for the three corrections
                TCanvas *cError = noteCanvas(Form("c_correction_errors_%s_%d", variable[v], s));
                double topError = 0;
                TH1D *relativeError[nMethods];
                for (int n = 0; n < nMethods; n++)
                {
                    int k = order[n];
                    relativeError[n] = (TH1D *)corrected[k]->Clone(Form("relative_error_%s_%d_%d", variable[v], s, n));
                    for (int b = 1; b <= nBinsX; b++)
                    {
                        relativeError[n]->SetBinContent(b, 100 * corrected[k]->GetBinError(b) / corrected[k]->GetBinContent(b));
                        relativeError[n]->SetBinError(b, 0);
                        topError = std::max(topError, relativeError[n]->GetBinContent(b));
                    }
                }
                noteFrame(cError, xLow, 0, xHigh, 1.6 * topError, axis[v], "Relative statistical error [%]");
                TLegend *legendError = noteLegend(0.46, 0.925 - 0.051 * 3, 0.93, 0.925);
                for (int n = nMethods - 1; n >= 0; n--)
                {
                    noteHist(relativeError[n], styleColor[n], false);
                    relativeError[n]->SetLineStyle(n == 0 ? 1 : (n == 1 ? 2 : 7));
                    relativeError[n]->Draw("HIST SAME");
                }
                for (int n = 0; n < nMethods; n++) legendError->AddEntry(relativeError[n], Form("%s%s", methodLabel[order[n]], n == 0 ? " (nominal)" : ""), "l");
                legendError->Draw();
                noteLabel(sampleLine[s]);
                cError->Print(Form("correction_errors_%s_%s.pdf", variable[v], sample[s]));
            }

            // -------------------------------------------------------------------------
            // Refolding check
            // -------------------------------------------------------------------------
            {
                TH1D *data = (TH1D *)unfolding->Get(Form("data_%s_sideband", variable[v]))->Clone(Form("refold_data_%s_%d", variable[v], s));
                TH1D *folded = (TH1D *)unfolding->Get(Form("folded_%s_sideband", variable[v]))->Clone(Form("refold_folded_%s_%d", variable[v], s));
                double chi2 = 0, top = 0;
                for (int b = 1; b <= data->GetNbinsX(); b++)
                {
                    chi2 += std::pow((data->GetBinContent(b) - folded->GetBinContent(b)) / data->GetBinError(b), 2);
                    top = std::max(top, data->GetBinContent(b) + data->GetBinError(b));
                }
                fprintf(numbers, "refolding chi2, %s: %.4f for %d bins\n", variable[v], chi2, data->GetNbinsX());
                TCanvas *c = noteCanvas(Form("c_refold_%s_%d", variable[v], s));
                noteFrame(c, data->GetXaxis()->GetXmin(), 0, data->GetXaxis()->GetXmax(), 1.6 * top, recoAxis[v], "Pairs per bin");
                noteHist(folded, 1, false);
                folded->SetLineStyle(1);
                noteHist(data, 0, true);
                folded->Draw("HIST SAME");
                data->Draw("E1 SAME");
                TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 2, 0.93, 0.925);
                legend->AddEntry(data, "Data yields", "lep");
                legend->AddEntry(folded, "Unfolded result, folded back", "l");
                legend->Draw();
                noteLabel(sampleLine[s]);
                c->Print(Form("unfolding_refolding_%s_%s.pdf", variable[v], sample[s]));
            }

            // -------------------------------------------------------------------------
            // Statistical error against the number of iterations
            // -------------------------------------------------------------------------
            {
                int nBins = unfolded->GetNbinsX();
                double top = 0;
                TH1D *relative[10];
                for (int k = 0; k < nBins; k++)
                {
                    relative[k] = (TH1D *)unfolding->Get(Form("relErr_%s_bin%d_sideband", variable[v], k + 1));
                    top = std::max(top, relative[k]->GetMaximum());
                }
                TCanvas *c = noteCanvas(Form("c_iterations_%s_%d", variable[v], s));
                TH1F *frame = noteFrame(c, 0.5, 0, 10.5, 1.7 * top, "Number of iterations", "Relative statistical error [%]");
                frame->GetXaxis()->SetNdivisions(10);
                int nColumns = nBins > 4 ? 2 : 1;
                int nRows = (nBins + nColumns - 1) / nColumns;
                TLegend *legend = noteLegend(nColumns == 2 ? 0.50 : 0.62, 0.925 - 0.051 * nRows, 0.93, 0.925);
                legend->SetNColumns(nColumns);
                for (int k = 0; k < nBins; k++)
                {
                    noteHist(relative[k], k % 5, false);
                    relative[k]->SetLineStyle(k < 5 ? 1 : 2);
                    relative[k]->SetMarkerStyle(noteMarkerStyle(k % 6));
                    relative[k]->SetMarkerSize(1.2);
                    relative[k]->Draw("LP HIST SAME");
                    if (v == 0) legend->AddEntry(relative[k], Form("%.3f #minus %.3f", unfolded->GetXaxis()->GetBinLowEdge(k + 1), unfolded->GetXaxis()->GetBinUpEdge(k + 1)), "lp");
                    else legend->AddEntry(relative[k], Form("%.2f to %.2f", unfolded->GetXaxis()->GetBinLowEdge(k + 1), unfolded->GetXaxis()->GetBinUpEdge(k + 1)), "lp");
                }
                noteCutLine(nIterations, 0, 1.05 * top);
                legend->Draw();
                noteLabel(sampleLine[s], v == 0 ? "Bins of pair p_{T} [GeV/c]" : "Bins of pair y");
                c->Print(Form("unfolding_iterations_%s_%s.pdf", variable[v], sample[s]));
            }

            // -------------------------------------------------------------------------
            // Correlation matrix of the unfolded bins
            // -------------------------------------------------------------------------
            {
                // the chain's histogram has text labels on its axes; copy it to one with the bin numbers 1..n
                TH2D *saved = (TH2D *)unfolding->Get(Form("corr_%s_sideband", variable[v]));
                int n = saved->GetNbinsX();
                TH2D *correlation = new TH2D(Form("correlation_%s_%d", variable[v], s), "", n, 0.5, n + 0.5, n, 0.5, n + 0.5);
                for (int ix = 1; ix <= n; ix++)
                    for (int iy = 1; iy <= n; iy++) correlation->SetBinContent(ix, iy, saved->GetBinContent(ix, iy));
                TCanvas *c = noteCanvas(Form("c_correlation_%s_%d", variable[v], s), true);
                noteHist2D(correlation);
                correlation->GetXaxis()->SetTitle(v == 0 ? "p_{T} bin" : "y bin");
                correlation->GetYaxis()->SetTitle(v == 0 ? "p_{T} bin" : "y bin");
                for (int b = 1; b <= n; b++)
                {
                    correlation->GetXaxis()->SetBinLabel(b, Form("%d", b));
                    correlation->GetYaxis()->SetBinLabel(b, Form("%d", b));
                }
                correlation->GetXaxis()->SetLabelSize(0.05);
                correlation->GetYaxis()->SetLabelSize(0.05);
                correlation->GetZaxis()->SetTitle("Correlation");
                correlation->GetZaxis()->SetTitleOffset(1.1);
                correlation->SetMinimum(-1);
                correlation->SetMaximum(1);
                correlation->SetMarkerSize(1.6);
                correlation->SetMarkerColor(kBlack);
                gStyle->SetPaintTextFormat("+.2f");
                correlation->Draw("COLZ TEXT");
                c->Print(Form("unfolding_correlation_%s_%s.pdf", variable[v], sample[s]));
            }
        }
        fprintf(numbers, "\n");
    }
    fclose(numbers);
}
