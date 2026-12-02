// Run from plots/mc/, after fill_mc_checks.C for both samples:   root -l -b -q draw_mc_checks.C
//
// CHECKS OF THE EMBEDDING that the note text names: the event weights that were tried, the decay
// angle of the generated phi, the vertex r of the selected pairs, and the hits of the kaons.
// Everything is read from mc_checks_<sample>.root (fill_mc_checks.C); nothing is computed here.
//
// Writes, for <sample> = coherent, incoherent
//   weights_misplaced_<sample>.pdf       misplaced fraction of the weighted embedding against the data in rate, fill, run
//                                        and the ZDC East and West singles rates, for the five weightings that were tried
//   weights_closure_east_<sample>.pdf    embedding over data against the ZDC East singles rate, without a weight and with w(run, R)
//   weights_closure_west_<sample>.pdf    the same for ZDC West
//   decay_angle_<sample>.pdf             generated cos(theta) against 3/4 (1 - cos^2 theta)
//   decay_angle_efficiency_<sample>.pdf  efficiency of the selection against |cos(theta)|
//   vr_selected_<sample>.pdf             V_r of the selected embedded pairs without the V_r requirement
//   min_hits_<sample>.pdf                smaller N_hits of the two kaons, data (run nhits15) and embedding
// and once
//   vr_lost_fraction.pdf                 fraction of the selected pairs with 3 < V_r <= 5 cm, data and embedding, both samples
//   mc_checks_numbers.txt                the numbers on the plots (all numbers: mc_checks_<sample>.txt)
#include "../NoteStyle.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

void draw_mc_checks()
{
    setNoteStyle();
    FILE *numbers = fopen("mc_checks_numbers.txt", "w");
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}", "Incoherent #phi #rightarrow K^{+}K^{-}"};
    double vrLostMc[2], vrLostData[2], vrLostDataError[2];

    for (int s = 0; s < 2; s++)
    {
        TFile *file = TFile::Open(Form("mc_checks_%s.root", sample[s]));

        // ---------------------------------------------------------------------------------
        // Misplaced fraction for the five weightings
        // ---------------------------------------------------------------------------------
        {
            TH2D *misplaced = (TH2D *)file->Get("misplaced"); // x: variable, y: weighting
            const int nVariables = 5, nWeightings = 5;
            const char *variableLabel[nVariables] = {"ZDC rate", "Fill", "Run", "ZDC East", "ZDC West"};
            const char *weightingLabel[nWeightings] = {"No weight", "w(R)", "w(fill, R)", "w(run)", "w(run, R): used"};
            const int color[nWeightings] = {5, 3, 4, 2, 0};
            const int marker[nWeightings] = {24, 25, 26, 21, 20};
            TCanvas *c = noteCanvas(Form("c_misplaced_%d", s));
            c->SetLogy();
            TH1F *frame = noteFrame(c, 0, 0.05, nVariables, 300, "", "Misplaced events [%]");
            frame->GetXaxis()->SetNdivisions(nVariables, kFALSE);
            for (int v = 0; v < nVariables; v++) frame->GetXaxis()->SetBinLabel(frame->GetXaxis()->FindBin(v + 0.5), variableLabel[v]);
            // DrawFrame makes a 1000-bin axis: labels at the centre of every fifth are set through an own axis
            TH1D *axisHist = new TH1D(Form("misplaced_axis_%d", s), "", nVariables, 0, nVariables);
            for (int v = 0; v < nVariables; v++) axisHist->GetXaxis()->SetBinLabel(v + 1, variableLabel[v]);
            noteAxis(axisHist->GetXaxis());
            noteAxis(axisHist->GetYaxis());
            axisHist->GetXaxis()->SetLabelSize(0.05);
            axisHist->GetYaxis()->SetTitle("Misplaced events [%]");
            axisHist->GetYaxis()->SetTitleOffset(1.40);
            axisHist->SetMinimum(0.05);
            axisHist->SetMaximum(300);
            axisHist->Draw("AXIS");
            TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * nWeightings, 0.93, 0.925);
            fprintf(numbers, "%s, misplaced fraction [%%]: rate, fill, run, east, west\n", sample[s]);
            for (int k = 0; k < nWeightings; k++)
            {
                TGraph *graph = new TGraph();
                fprintf(numbers, "  %-18s", weightingLabel[k]);
                for (int v = 0; v < nVariables; v++)
                {
                    graph->SetPoint(v, v + 0.5 + 0.08 * (k - 2), std::max(0.06, misplaced->GetBinContent(v + 1, k + 1)));
                    fprintf(numbers, " %6.2f", misplaced->GetBinContent(v + 1, k + 1));
                }
                fprintf(numbers, "\n");
                noteGraph(graph, color[k]);
                graph->SetMarkerStyle(marker[k]);
                graph->SetMarkerSize(1.6);
                graph->Draw("P SAME");
                legend->AddEntry(graph, weightingLabel[k], "p");
            }
            legend->Draw();
            noteLabel(sampleLine[s], "Embedding against all zdcmb events");
            c->Print(Form("weights_misplaced_%s.pdf", sample[s]));
        }

        // ---------------------------------------------------------------------------------
        // ZDC East and West singles rates: embedding over data, no weight and w(run, R)
        // ---------------------------------------------------------------------------------
        const char *side[2] = {"east", "west"};
        const char *sideTitle[2] = {"ZDC East singles rate [kHz]", "ZDC West singles rate [kHz]"};
        for (int k = 0; k < 2; k++)
        {
            TH1D *data = (TH1D *)file->Get(Form("data_%s", side[k]));
            TH1D *mcNone = (TH1D *)file->Get(Form("mc_%s_none", side[k]));
            TH1D *mcUsed = (TH1D *)file->Get(Form("mc_%s_run_rate", side[k]));
            TGraphErrors *ratioNone = new TGraphErrors(), *ratioUsed = new TGraphErrors();
            double dataTotal = data->Integral(), noneTotal = mcNone->Integral(), usedTotal = mcUsed->Integral();
            double xLow = 1e9, xHigh = 0;
            for (int b = 1; b <= data->GetNbinsX(); b++)
            {
                if (data->GetBinContent(b) / dataTotal < 2e-3) continue; // skip the empty edges
                double x = data->GetBinCenter(b) / 1000;
                xLow = std::min(xLow, x);
                xHigh = std::max(xHigh, x);
                int n = ratioNone->GetN();
                ratioNone->SetPoint(n, x, (mcNone->GetBinContent(b) / noneTotal) / (data->GetBinContent(b) / dataTotal));
                ratioUsed->SetPoint(n, x, (mcUsed->GetBinContent(b) / usedTotal) / (data->GetBinContent(b) / dataTotal));
                ratioUsed->SetPointError(n, 0, mcUsed->GetBinError(b) / usedTotal / (data->GetBinContent(b) / dataTotal));
            }
            TCanvas *c = noteCanvas(Form("c_singles_%s_%d", side[k], s));
            noteFrame(c, xLow - 1, 0, xHigh + 1, 2.6, sideTitle[k], "Embedding / data");
            TLine *one = new TLine(xLow - 1, 1, xHigh + 1, 1);
            one->SetLineColor(noteColor(5));
            one->SetLineStyle(2);
            one->Draw();
            noteGraph(ratioNone, 2);
            ratioNone->SetMarkerStyle(24);
            noteGraph(ratioUsed, 0);
            ratioNone->Draw("P SAME");
            ratioUsed->Draw("P SAME");
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(ratioNone, "No weight", "p");
            legend->AddEntry(ratioUsed, "With w(run, R)", "p");
            legend->Draw();
            noteLabel(sampleLine[s], "Embedding against all zdcmb events");
            c->Print(Form("weights_closure_%s_%s.pdf", side[k], sample[s]));
        }

        // ---------------------------------------------------------------------------------
        // Decay angle as generated, and the efficiency against |cos(theta)|
        // ---------------------------------------------------------------------------------
        {
            TH1D *all = (TH1D *)file->Get("costheta_all");
            TH1D *lowPt = (TH1D *)file->Get("costheta_pt0"), *highPt = (TH1D *)file->Get("costheta_pt1");
            TH1D *hists[3] = {all, lowPt, highPt};
            for (int k = 0; k < 3; k++) hists[k]->Scale(1.0 / hists[k]->Integral() / hists[k]->GetBinWidth(1));
            TCanvas *c = noteCanvas(Form("c_decay_angle_%d", s));
            noteFrame(c, -1, 0, 1, 1.25, "Generated cos #theta of the K^{+} (beam axis, pair rest frame)", "Normalized");
            TF1 *expected = new TF1(Form("expected_%d", s), "0.75*(1-x*x)", -1, 1);
            noteFunction(expected, 1, 1);
            expected->Draw("SAME");
            noteHist(lowPt, 2, true);
            lowPt->SetMarkerStyle(24);
            noteHist(highPt, 3, true);
            highPt->SetMarkerStyle(25);
            noteHist(all, 0, true);
            lowPt->Draw("P HIST SAME");
            highPt->Draw("P HIST SAME");
            all->Draw("P HIST SAME");
            TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 4, 0.93, 0.925);
            legend->AddEntry(all, "All generated pairs", "p");
            legend->AddEntry(lowPt, "Lower half of the p_{T} range", "p");
            legend->AddEntry(highPt, "Upper half of the p_{T} range", "p");
            legend->AddEntry(expected, "3/4 (1 #minus cos^{2}#theta)", "l");
            legend->Draw();
            noteLabel(sampleLine[s], "Embedding, generated");
            c->Print(Form("decay_angle_%s.pdf", sample[s]));

            TH1D *selected = (TH1D *)file->Get("abscos_selected"), *generated = (TH1D *)file->Get("abscos_generated");
            TH1D *efficiency = (TH1D *)selected->Clone(Form("abscos_efficiency_%d", s));
            efficiency->Divide(selected, generated, 100, 1, "B");
            TCanvas *cEff = noteCanvas(Form("c_decay_angle_efficiency_%d", s));
            noteFrame(cEff, 0, 0, 1, 1.6 * efficiency->GetMaximum(), "Generated |cos #theta|", "Efficiency [%]");
            noteHist(efficiency, 0, true);
            efficiency->Draw("E1 SAME");
            noteLabel(sampleLine[s], "Embedding, weighted", "Full selection");
            cEff->Print(Form("decay_angle_efficiency_%s.pdf", sample[s]));
            fprintf(numbers, "%s, efficiency against |cos theta| [%%]:", sample[s]);
            for (int b = 1; b <= efficiency->GetNbinsX(); b++) fprintf(numbers, " %.3f", efficiency->GetBinContent(b));
            fprintf(numbers, "\n");
        }

        // ---------------------------------------------------------------------------------
        // Vertex r of the selected embedded pairs
        // ---------------------------------------------------------------------------------
        {
            TH1D *vr = (TH1D *)file->Get("mc_vr");
            vr->Scale(1.0 / vr->Integral(1, vr->FindBin(4.999)));
            vrLostMc[s] = ((TParameter<double> *)file->Get("vr_lost_mc"))->GetVal();
            vrLostData[s] = ((TParameter<double> *)file->Get("vr_lost_data"))->GetVal();
            vrLostDataError[s] = ((TParameter<double> *)file->Get("vr_lost_data_err"))->GetVal();
            TCanvas *c = noteCanvas(Form("c_vr_%d", s));
            c->SetLogy();
            noteFrame(c, 0, 2e-4, 10, 20, "Reconstructed V_{r} [cm]", "Fraction of the pairs with V_{r} #leq 5 cm / 0.25 cm");
            noteHist(vr, 0, false);
            vr->SetLineStyle(1);
            vr->Draw("HIST SAME");
            noteCutLine(3, 2e-4, 0.3);
            noteCutLine(5, 2e-4, 0.3);
            noteLabel(sampleLine[s], "Embedding, weighted", "All requirements except V_{r}");
            noteText(0.93, 0.915, Form("3 < V_{r} #leq 5 cm: embedding %.1f%%", 100 * vrLostMc[s]), 33);
            noteText(0.93, 0.865, Form("data %.1f #pm %.1f%%", 100 * vrLostData[s], 100 * vrLostDataError[s]), 33);
            c->Print(Form("vr_selected_%s.pdf", sample[s]));
            fprintf(numbers, "%s, fraction with 3 < V_r <= 5 cm: embedding %.4f, data %.4f +- %.4f\n", sample[s], vrLostMc[s], vrLostData[s], vrLostDataError[s]);
        }

        // ---------------------------------------------------------------------------------
        // Smaller N_hits of the two kaons
        // ---------------------------------------------------------------------------------
        {
            TH1D *mc = (TH1D *)file->Get("mc_min_hits"), *data = (TH1D *)file->Get("data_min_hits");
            double dataTotal = data->Integral(data->FindBin(20), data->GetNbinsX()), mcTotal = mc->Integral(mc->FindBin(20), mc->GetNbinsX());
            mc->Scale(dataTotal / mcTotal);
            double top = 0;
            for (int b = 1; b <= data->GetNbinsX(); b++) top = std::max(top, data->GetBinContent(b) + data->GetBinError(b));
            TCanvas *c = noteCanvas(Form("c_min_hits_%d", s));
            noteFrame(c, 9.5, 0, 45.5, 1.5 * top, "Smaller N_{hits} of the two kaons", "Weighted pairs");
            noteHist(mc, 1, false);
            mc->SetLineStyle(1);
            noteHist(data, 0, true);
            mc->Draw("HIST SAME");
            data->Draw("E1 SAME");
            noteCutLine(19.5, 0, 0.9 * top);
            TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(data, "Data, N_{hits} #geq 15 required", "lep");
            legend->AddEntry(mc, "Embedding, no requirement", "l");
            legend->Draw();
            noteLabel(sampleLine[s], "Pairs in the mass window");
            c->Print(Form("min_hits_%s.pdf", sample[s]));
        }
    }

    // ---------------------------------------------------------------------------------
    // Fraction of the selected pairs with 3 < V_r <= 5 cm: data and embedding, both samples
    // ---------------------------------------------------------------------------------
    {
        TCanvas *c = noteCanvas("c_vr_lost");
        TH1D *axisHist = new TH1D("vr_lost_axis", "", 2, 0, 2);
        axisHist->GetXaxis()->SetBinLabel(1, "Coherent");
        axisHist->GetXaxis()->SetBinLabel(2, "Incoherent");
        noteAxis(axisHist->GetXaxis());
        noteAxis(axisHist->GetYaxis());
        axisHist->GetXaxis()->SetLabelSize(0.06);
        axisHist->GetYaxis()->SetTitle("Pairs with 3 < V_{r} #leq 5 cm [%]");
        axisHist->GetYaxis()->SetTitleOffset(1.40);
        axisHist->SetMinimum(-4);
        axisHist->SetMaximum(34);
        axisHist->Draw("AXIS");
        TGraphErrors *data = new TGraphErrors(), *mc = new TGraphErrors();
        for (int s = 0; s < 2; s++)
        {
            data->SetPoint(s, s + 0.42, 100 * vrLostData[s]);
            data->SetPointError(s, 0, 100 * vrLostDataError[s]);
            mc->SetPoint(s, s + 0.58, 100 * vrLostMc[s]);
        }
        noteGraph(data, 0);
        noteGraph(mc, 1);
        mc->SetMarkerStyle(24);
        data->SetMarkerSize(1.6);
        mc->SetMarkerSize(1.6);
        data->Draw("P SAME");
        mc->Draw("P SAME");
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(data, "Data, sideband yields", "lep");
        legend->AddEntry(mc, "Embedding", "p");
        legend->Draw();
        noteLabel("#phi #rightarrow K^{+}K^{-}, all other requirements applied");
        c->Print("vr_lost_fraction.pdf");
    }
    fclose(numbers);
}
