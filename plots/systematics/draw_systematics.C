// Run from plots/systematics/, after results/<sample>/systematics.C:   root -l -b -q draw_systematics.C
//
// SYSTEMATIC UNCERTAINTIES of the two cross sections, drawn from the outputs of results/<sample>/systematics.C.
// The rules and every decision are in results/SYSTEMATICS.md; this macro only draws.
//
//   sources_<sample>.pdf       integrated assignments by source (upward and downward), the total
//                              systematic uncertainty (sources in quadrature) and the statistical error
//   uncertainty_pt_<sample>.pdf, uncertainty_y_<sample>.pdf
//                              use the same binwise prescription for pT and rapidity.
//                              The pT and pT^2 distributions share the same relative errors.
//   variations_<sample>.pdf    every variation of the chain: shift of the integrated cross section
//                              Delta = sigma_var - sigma_nom in percent of the nominal. For a variation
//                              that changes the sample (a cut) the bar is sigma_Delta, with
//                              sigma_Delta^2 = |sigma_var^2 - sigma_nom^2|, and the marker shows the Barlow
//                              test |Delta| / sigma_Delta: <= 1 pass, 1 - 2 grey zone, > 2 fail. For a
//                              comparison without a subset test, show the signed shift alone.
//                              Source decisions, including overrides, are in systematics.txt.
//   systematics_numbers.txt    the numbers drawn
//
// Reads   ../../results/<sample>/output/systematics/systematics.root        rel_up_total_pt, ..., dsigma_dpt, dsigma_dy, stat, syst_up, syst_down
//         ../../results/<sample>/output/systematics/sources/<tag>.root      up, down (TParameter<double>)
//         ../../results/<sample>/output/systematics/systematics.txt         PART 1, the table of every variation
#include "../NoteStyle.h"
#include "TBox.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>
#include <cstring>

void draw_systematics()
{
    setNoteStyle();
    FILE *numbers = fopen("systematics_numbers.txt", "w");
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}", "Incoherent #phi #rightarrow K^{+}K^{-}"};

    // The sources of the two samples, in the order of systematics.C: file tag and name on the plot
    const int nSources = 20;
    const char *tag[2][nSources] = {{"nprim_cut", "vertex_r", "vertex_z", "nhits", "chi2_kk", "bbc_veto", "mass_window", "signal_shape", "fit_range", "yield_method", "correction_method",
                                     "background_shape", "pileup_weight", "generated_pt_shape", "generated_y_shape", "incoherent_overlap", "eps_bbc", "eps_vz", "kaon_pid", "branching_ratio"},
                                    {"nprim_cut", "vertex_r", "vertex_z", "nhits", "chi2_kk", "chi2_pipi", "bbc_veto", "mass_window", "signal_shape", "fit_range", "yield_method",
                                     "correction_method", "background_shape", "pileup_weight", "generated_pt_shape", "generated_y_shape", "coherent_overlap", "eps_bbc", "eps_vz", "branching_ratio"}};
    const char *name[2][nSources] = {{"N_{prim} = 2", "Vertex r", "Vertex z", "N_{hits}", "#chi^{2}_{KK}", "BBC veto", "Mass window", "Signal shape", "Fit range", "Yield method",
                                      "Correction method", "Background shape", "Pileup weight", "Generated p_{T} shape", "Generated y shape", "Incoherent overlap", "#varepsilon_{BBC}",
                                      "#varepsilon_{V_{z}}", "Kaon PID", "Branching ratio"},
                                     {"N_{prim} = 2", "Vertex r", "Vertex z", "N_{hits}", "#chi^{2}_{KK}", "#chi^{2}_{#pi#pi}", "BBC veto", "Mass window", "Signal shape", "Fit range", "Yield method",
                                      "Correction method", "Background shape", "Pileup weight", "Generated p_{T} shape", "Generated y shape", "Coherent overlap", "#varepsilon_{BBC}",
                                      "#varepsilon_{V_{z}}", "Branching ratio"}};

    for (int s = 0; s < 2; s++)
    {
        TString dir = Form("../../results/%s/output/systematics/", sample[s]);
        TFile *file = TFile::Open(dir + "systematics.root");
        double statistical = ((TParameter<double> *)file->Get("stat"))->GetVal();
        double totalUp = ((TParameter<double> *)file->Get("syst_up"))->GetVal();
        double totalDown = ((TParameter<double> *)file->Get("syst_down"))->GetVal();
        fprintf(numbers, "=== %s: statistical %.2f%%, total systematic +%.2f -%.2f%% ===\n", sample[s], 100 * statistical, 100 * totalUp, 100 * totalDown);

        // -----------------------------------------------------------------------------
        // Every source: bars from 0 to +up and from 0 to -down, in percent
        // -----------------------------------------------------------------------------
        {
            double up[nSources + 2], down[nSources + 2];
            for (int k = 0; k < nSources; k++)
            {
                TFile *source = TFile::Open(dir + Form("sources/%s.root", tag[s][k]));
                up[k] = 100 * ((TParameter<double> *)source->Get("up"))->GetVal();
                down[k] = 100 * ((TParameter<double> *)source->Get("down"))->GetVal();
                fprintf(numbers, "%-22s +%.2f -%.2f%%\n", tag[s][k], up[k], down[k]);
                source->Close();
            }
            up[nSources] = 100 * totalUp;
            down[nSources] = 100 * totalDown;
            up[nSources + 1] = down[nSources + 1] = 100 * statistical;
            const int nRows = nSources + 2;
            double range = 1.15 * 100 * std::max(statistical, std::max(totalUp, totalDown));
            TCanvas *c = noteCanvas(Form("c_sources_%d", s));
            c->SetLeftMargin(0.27);
            c->SetTopMargin(0.075); // the sample name is written above the frame
            // one row per source, the first source at the top
            TH2F *frame = new TH2F(Form("frame_sources_%d", s), "", 10, -range, range, nRows, 0, nRows);
            noteAxis(frame->GetXaxis());
            noteAxis(frame->GetYaxis());
            frame->GetXaxis()->SetTitle("Uncertainty of the integrated cross section [%]");
            frame->GetXaxis()->SetTitleOffset(1.15);
            frame->GetXaxis()->SetNdivisions(510);
            for (int k = 0; k < nRows; k++)
            {
                const char *label = k < nSources ? name[s][k] : (k == nSources ? "Total systematic" : "Statistical");
                frame->GetYaxis()->SetBinLabel(nRows - k, label);
            }
            frame->GetYaxis()->SetLabelSize(0.036);
            frame->GetYaxis()->SetTickLength(0);
            frame->Draw("AXIS");
            for (int k = 0; k < nRows; k++)
            {
                double yLow = nRows - k - 1 + 0.2, yHigh = nRows - k - 0.2;
                int color = k < nSources ? noteColor(2) : (k == nSources ? noteColor(1) : noteColor(5));
                TBox *box = new TBox(-down[k], yLow, up[k], yHigh);
                box->SetFillColorAlpha(color, k < nSources ? 0.75 : 0.85);
                box->SetLineWidth(0);
                if (up[k] > 0 || down[k] > 0) box->Draw();
            }
            TLine *zero = new TLine(0, 0, 0, nRows);
            zero->SetLineColor(kBlack);
            zero->Draw();
            TLine *separator = new TLine(-range, 2, range, 2);
            separator->SetLineStyle(3);
            separator->Draw();
            noteText(0.955, 0.985, sampleLine[s], 33);
            noteText(0.27, 0.985, "Au+Au, Run 19, #sqrt{s_{NN}} = 200 GeV", 13);
            c->RedrawAxis();
            c->Print(Form("sources_%s.pdf", sample[s]));
        }

        // -----------------------------------------------------------------------------
        // Statistical error and total systematic uncertainty of every bin
        // -----------------------------------------------------------------------------
        const char *variable[2] = {"pt", "y"};
        const char *axis[2] = {"Pair p_{T} [GeV/c]", "Pair y"};
        for (int v = 0; v < 2; v++)
        {
            TH1D *cross = (TH1D *)file->Get(Form("dsigma_d%s", variable[v]));
            TH1D *up = (TH1D *)file->Get(Form("rel_up_total_%s", variable[v]))->Clone(Form("up_%s_%d", variable[v], s));
            TH1D *down = (TH1D *)file->Get(Form("rel_down_total_%s", variable[v]))->Clone(Form("down_%s_%d", variable[v], s));
            TH1D *stat = (TH1D *)up->Clone(Form("stat_%s_%d", variable[v], s));
            double top = 0;
            fprintf(numbers, "per bin in %s: statistical / systematic up / down [%%]:", variable[v]);
            for (int b = 1; b <= stat->GetNbinsX(); b++)
            {
                stat->SetBinContent(b, 100 * cross->GetBinError(b) / cross->GetBinContent(b));
                up->SetBinContent(b, 100 * up->GetBinContent(b));
                down->SetBinContent(b, 100 * down->GetBinContent(b));
                stat->SetBinError(b, 0);
                up->SetBinError(b, 0);
                down->SetBinError(b, 0);
                top = std::max({top, stat->GetBinContent(b), up->GetBinContent(b), down->GetBinContent(b)});
                fprintf(numbers, "  %.1f / %.1f / %.1f", stat->GetBinContent(b), up->GetBinContent(b), down->GetBinContent(b));
            }
            fprintf(numbers, "\n");
            TCanvas *c = noteCanvas(Form("c_uncertainty_%s_%d", variable[v], s));
            noteFrame(c, stat->GetXaxis()->GetXmin(), 0, stat->GetXaxis()->GetXmax(), 1.7 * top, axis[v], "Relative uncertainty [%]");
            noteHist(stat, 0, false);
            stat->SetLineStyle(1);
            noteHist(up, 1, false);
            up->SetLineStyle(1);
            noteHist(down, 2, false);
            down->SetLineStyle(2);
            stat->Draw("HIST SAME");
            up->Draw("HIST SAME");
            down->Draw("HIST SAME");
            TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(stat, "Statistical", "l");
            legend->AddEntry(up, "Systematic, upward", "l");
            legend->AddEntry(down, "Systematic, downward", "l");
            legend->Draw();
            noteLabel(sampleLine[s]);
            c->Print(Form("uncertainty_%s_%s.pdf", variable[v], sample[s]));
        }

        // -----------------------------------------------------------------------------
        // Every variation, from PART 1 of systematics.txt
        //   columns: source (20 characters), variation (20), Delta %, and for cut variations sigma_Delta %, ratio
        // -----------------------------------------------------------------------------
        {
            const int maxRows = 40;
            char label[maxRows][64];
            double delta[maxRows], sigmaDelta[maxRows], ratio[maxRows];
            bool hasTest[maxRows];
            int nRows = 0;
            FILE *table = fopen(dir + "systematics.txt", "r");
            char line[1024];
            bool inPart1 = false;
            while (fgets(line, sizeof(line), table))
            {
                if (strncmp(line, "PART 1", 6) == 0)
                {
                    inPart1 = true;
                    continue;
                }
                if (strncmp(line, "PART 2", 6) == 0) break;
                if (!inPart1 || strncmp(line, "source", 6) == 0 || strlen(line) < 45) continue;
                char variation[64];
                double d = 0, sd = 0, r = 0;
                sscanf(line + 21, "%63s", variation);
                int nRead = sscanf(line + 41, "%lf%% %lf%% %lf", &d, &sd, &r);
                TString text = variation;
                text.ReplaceAll("@", "");
                text.ReplaceAll("_", " ");
                strncpy(label[nRows], text.Data(), 63);
                delta[nRows] = d;
                hasTest[nRows] = nRead == 3;
                sigmaDelta[nRows] = hasTest[nRows] ? sd : 0;
                ratio[nRows] = hasTest[nRows] ? r : 0;
                if (hasTest[nRows]) fprintf(numbers, "variation %-22s Delta %+6.1f%%  sigma_Delta %5.1f%%  ratio %.2f\n", label[nRows], d, sd, r);
                else fprintf(numbers, "variation %-22s Delta %+6.1f%%  (no subset test)\n", label[nRows], d);
                nRows++;
            }
            fclose(table);

            double range = 0;
            for (int k = 0; k < nRows; k++) range = std::max(range, std::abs(delta[k]) + sigmaDelta[k]);
            range *= 1.15;
            TCanvas *c = noteCanvas(Form("c_variations_%d", s));
            c->SetLeftMargin(0.27);
            c->SetTopMargin(0.075); // the sample name is written above the frame
            TH2F *frame = new TH2F(Form("frame_variations_%d", s), "", 10, -range, 1.9 * range, nRows, 0, nRows);
            noteAxis(frame->GetXaxis());
            noteAxis(frame->GetYaxis());
            frame->GetXaxis()->SetTitle("Shift of the integrated cross section [%]");
            frame->GetXaxis()->SetTitleOffset(1.15);
            frame->GetXaxis()->SetNdivisions(510);
            for (int k = 0; k < nRows; k++) frame->GetYaxis()->SetBinLabel(nRows - k, label[k]);
            frame->GetYaxis()->SetLabelSize(0.034);
            frame->GetYaxis()->SetTickLength(0);
            frame->Draw("AXIS");
            TLine *zero = new TLine(0, 0, 0, nRows);
            zero->SetLineStyle(2);
            zero->SetLineColor(noteColor(5));
            zero->Draw();
            // four groups of points: pass, grey zone, fail (with sigma_Delta), and same events (no bar)
            TGraphErrors *group[4];
            const int groupColor[4] = {3, 4, 1, 0}; // pass green, grey zone orange, fail red, same events black
            const int groupMarker[4] = {20, 21, 22, 24};
            for (int g = 0; g < 4; g++)
            {
                group[g] = new TGraphErrors();
                noteGraph(group[g], groupColor[g]);
                group[g]->SetMarkerStyle(groupMarker[g]);
                group[g]->SetMarkerSize(1.2);
                group[g]->SetLineWidth(2);
            }
            for (int k = 0; k < nRows; k++)
            {
                int g = 3;
                if (hasTest[k]) g = ratio[k] <= 1 ? 0 : (ratio[k] <= 2 ? 1 : 2);
                int point = group[g]->GetN();
                group[g]->SetPoint(point, delta[k], nRows - k - 0.5);
                group[g]->SetPointError(point, sigmaDelta[k], 0);
            }
            for (int g = 0; g < 4; g++)
                if (group[g]->GetN() > 0) group[g]->Draw("P SAME");
            TLegend *legend = noteLegend(0.66, 0.16, 0.95, 0.16 + 0.051 * 4);
            legend->AddEntry(group[0], "Barlow ratio #leq 1", "lep");
            legend->AddEntry(group[1], "1 < ratio #leq 2", "lep");
            legend->AddEntry(group[2], "Ratio > 2", "lep");
            legend->AddEntry(group[3], "No subset test", "p");
            legend->Draw();
            noteText(0.955, 0.985, sampleLine[s], 33);
            noteText(0.27, 0.985, "Au+Au, Run 19, #sqrt{s_{NN}} = 200 GeV", 13);
            c->RedrawAxis();
            c->Print(Form("variations_%s.pdf", sample[s]));
        }
        fprintf(numbers, "\n");
    }
    fclose(numbers);
}
