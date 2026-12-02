// Run from plots/mc/, after fill_mc_histograms.C for both samples:   root -l -b -q draw_event_weights.C
//
// EVENT WEIGHTS OF THE EMBEDDING and their closure tests (step 11 of both chains).
//
//     w = w_run_zdc(run, R) * w_vz(generated vz)
//
// w_run_zdc makes the embedded events follow the run and ZDC-rate distribution of all good-run zdcmb
// events; w_vz turns the generated vertex mixture (Gaussians of 18.6 and 40 cm) into the in-time
// luminous region measured with TOF-matched di-pions.
//
// Reads   mc_histograms_coherent.root, mc_histograms_incoherent.root   (fill_mc_histograms.C)
//         ../../results/<sample>/output/nominal/mc_event_weights/mc_event_weights.root   w_vz
// Writes
//   run_zdc_weight_<sample>.pdf     the weight in bins of run (one column per run) and ZDC coincidence rate
//   weight_closure_rate.pdf         embedding / data against the ZDC coincidence rate, without and with the weight
//   weight_closure_fill.pdf         the same against the fill
//   weight_closure_run.pdf          the same against the run
//   vz_generated_<sample>.pdf       generated vertex z: the two generated widths, their sum, the luminous
//                                   region, and the weighted embedding
//   vz_weight.pdf                   w_vz of the two sample sets
//   vz_closure.pdf                  weighted embedding / luminous region
#include "../NoteStyle.h"
#include "TFile.h"
#include "TParameter.h"
#include <cmath>

// ratio of two normalized histograms, bin by bin; bins without data are left empty
TH1D *ratioHist(TH1D *numerator, TH1D *denominator, const char *name)
{
    TH1D *ratio = (TH1D *)numerator->Clone(name);
    ratio->Reset();
    for (int b = 1; b <= numerator->GetNbinsX(); b++)
    {
        if (denominator->GetBinContent(b) <= 0) continue;
        ratio->SetBinContent(b, numerator->GetBinContent(b) / denominator->GetBinContent(b));
        ratio->SetBinError(b, numerator->GetBinError(b) / denominator->GetBinContent(b));
    }
    return ratio;
}

void draw_event_weights()
{
    setNoteStyle();
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleTitle[2] = {"Coherent sample set", "Incoherent sample set"};
    TFile *file[2];
    for (int s = 0; s < 2; s++) file[s] = TFile::Open(Form("mc_histograms_%s.root", sample[s]));
    const double windowLow = -50, windowHigh = 40; // cm, the vertex window

    // ---------------------------------------------------------------------------------
    // The weight map, one column per run
    // ---------------------------------------------------------------------------------
    for (int s = 0; s < 2; s++)
    {
        TH2D *map = (TH2D *)file[s]->Get("weight_map");
        TCanvas *c = noteCanvas(Form("c_map_%d", s), true);
        noteHist2D(map);
        map->GetXaxis()->SetTitle("Run (in time order)");
        map->GetYaxis()->SetTitle("ZDC coincidence rate [Hz]");
        map->GetZaxis()->SetTitle("w_{run,ZDC}");
        map->GetZaxis()->SetTitleOffset(1.0);
        map->GetYaxis()->SetRangeUser(1300, 6700);
        map->SetMinimum(1e-3); // bins without embedded events stay white
        map->SetMaximum(4);
        map->Draw("COLZ");
        noteLabel("#phi #rightarrow K^{+}K^{-} embedding", sampleTitle[s]);
        c->Print(Form("run_zdc_weight_%s.pdf", sample[s]));
    }

    // ---------------------------------------------------------------------------------
    // Closure of w_run_zdc against the data in rate, fill and run
    // ---------------------------------------------------------------------------------
    const char *variable[3] = {"rate", "fill", "run"};
    const char *axisTitle[3] = {"ZDC coincidence rate [Hz]", "Fill (in time order)", "Run (in time order)"};
    for (int v = 0; v < 3; v++)
    {
        TCanvas *c = noteCanvas(Form("c_closure_%s", variable[v]));
        TH1D *data0 = (TH1D *)file[0]->Get(Form("data_%s", variable[v]));
        double xLow = data0->GetXaxis()->GetXmin(), xHigh = data0->GetXaxis()->GetXmax();
        if (v == 0)
        {
            xLow = 1300;
            xHigh = 5500;
        }
        TH1F *frame = noteFrame(c, xLow, 0.0, xHigh, 4.4, axisTitle[v], "Embedding / data");
        if (v > 0) frame->GetXaxis()->SetNdivisions(v == 1 ? 6 : 507);
        TLine *one = new TLine(xLow, 1, xHigh, 1);
        one->SetLineStyle(2);
        one->SetLineColor(noteColor(5));
        one->Draw();
        TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 4, 0.93, 0.925);
        for (int s = 0; s < 2; s++)
        {
            TH1D *data = (TH1D *)file[s]->Get(Form("data_%s", variable[v]));
            for (int k = 0; k < 2; k++) // 0 without, 1 with the weight
            {
                TH1D *mc = (TH1D *)file[s]->Get(Form("mc_%s_%d", variable[v], k));
                TH1D *ratio = ratioHist(mc, data, Form("ratio_%s_%d_%d", variable[v], s, k));
                noteHist(ratio, s == 0 ? 0 : 2, true); // coherent black, incoherent blue
                ratio->SetMarkerStyle(k == 0 ? (s == 0 ? 24 : 25) : (s == 0 ? 20 : 21));
                ratio->SetMarkerSize(k == 0 ? 1.3 : 1.0);
                ratio->SetLineWidth(1);
                // bins without content are not drawn
                for (int b = 1; b <= ratio->GetNbinsX(); b++)
                    if (ratio->GetBinContent(b) == 0) ratio->SetBinContent(b, -10);
                ratio->Draw("P SAME");
                legend->AddEntry(ratio, Form("%s, %s", s == 0 ? "Coherent" : "Incoherent", k == 0 ? "no weight" : "with w_{run,ZDC}"), "p");
            }
        }
        legend->Draw();
        noteLabel("#phi #rightarrow K^{+}K^{-} embedding", "Data: all good-run ZDCMB events");
        c->Print(Form("weight_closure_%s.pdf", variable[v]));
    }

    // ---------------------------------------------------------------------------------
    // Generated vertex z, the luminous region and the weighted embedding
    // ---------------------------------------------------------------------------------
    for (int s = 0; s < 2; s++)
    {
        TH1D *generated = (TH1D *)file[s]->Get("gen_vz_0"); // normalized / cm
        TH1D *weighted = (TH1D *)file[s]->Get("gen_vz_1");
        TH1D *luminous = (TH1D *)file[s]->Get("lum_vz");
        TH1D *narrow = (TH1D *)file[s]->Get("gen_vz_narrow");
        TH1D *wide = (TH1D *)file[s]->Get("gen_vz_wide");
        // the two generated widths as parts of the normalized sum
        double total = narrow->Integral() + wide->Integral();
        narrow->Scale(1.0 / total, "width");
        wide->Scale(1.0 / total, "width");

        TCanvas *c = noteCanvas(Form("c_vz_%d", s));
        c->SetLogy();
        noteFrame(c, -100, 2e-4, 100, 0.4, "Generated V_{z} [cm]", "Normalized / cm");
        noteHist(generated, 5, false);
        generated->SetLineStyle(1);
        noteHist(narrow, 3, false);
        narrow->SetLineStyle(2);
        noteHist(wide, 2, false);
        wide->SetLineStyle(2);
        noteHist(luminous, 1, false);
        luminous->SetLineStyle(1);
        noteHist(weighted, 0, true);
        weighted->SetMarkerSize(0.6);
        weighted->SetLineWidth(1);
        narrow->Draw("HIST SAME");
        wide->Draw("HIST SAME");
        generated->Draw("HIST SAME");
        luminous->Draw("HIST C SAME");
        weighted->Draw("P SAME");
        noteCutLine(windowLow, 2e-4, 0.012);
        noteCutLine(windowHigh, 2e-4, 0.012);
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 5, 0.93, 0.925);
        legend->AddEntry(narrow, "Generated, #sigma_{z} = 18.6 cm", "l");
        legend->AddEntry(wide, "Generated, #sigma_{z} = 40 cm", "l");
        legend->AddEntry(generated, "Generated, sum", "l");
        legend->AddEntry(luminous, "In-time luminous region", "l");
        legend->AddEntry(weighted, "Embedding #times w_{V_{z}}", "p");
        legend->Draw();
        noteLabel("#phi #rightarrow K^{+}K^{-} embedding", sampleTitle[s]);
        c->Print(Form("vz_generated_%s.pdf", sample[s]));
    }

    // ---------------------------------------------------------------------------------
    // w_vz of the two sample sets
    // ---------------------------------------------------------------------------------
    {
        TCanvas *c = noteCanvas("c_vz_weight");
        noteFrame(c, -100, 0, 100, 2.2, "Generated V_{z} [cm]", "w_{V_{z}}");
        TLegend *legend = noteLegend(0.62, 0.925 - 0.051 * 2, 0.93, 0.925);
        for (int s = 0; s < 2; s++)
        {
            TFile *chainFile = TFile::Open(Form("../../results/%s/output/nominal/mc_event_weights/mc_event_weights.root", sample[s]));
            TH1D *weight = (TH1D *)chainFile->Get("w_vz");
            weight->SetDirectory(0);
            noteHist(weight, s == 0 ? 0 : 2, false);
            weight->GetXaxis()->SetRangeUser(-100, 100);
            weight->Draw("HIST L SAME");
            legend->AddEntry(weight, s == 0 ? "Coherent sample set" : "Incoherent sample set", "l");
        }
        TLine *one = new TLine(-100, 1, 100, 1);
        one->SetLineStyle(3);
        one->SetLineColor(noteColor(5));
        one->Draw();
        noteCutLine(windowLow, 0, 1.5);
        noteCutLine(windowHigh, 0, 1.5);
        legend->Draw();
        noteLabel("#phi #rightarrow K^{+}K^{-} embedding", "w_{V_{z}} = luminous region / generated");
        c->Print("vz_weight.pdf");
    }

    // ---------------------------------------------------------------------------------
    // Closure of w_vz: weighted embedding / luminous region
    // ---------------------------------------------------------------------------------
    {
        TCanvas *c = noteCanvas("c_vz_closure");
        noteFrame(c, -100, 0.9, 100, 1.14, "Generated V_{z} [cm]", "Weighted embedding / luminous region");
        TLine *one = new TLine(-100, 1, 100, 1);
        one->SetLineStyle(2);
        one->SetLineColor(noteColor(5));
        one->Draw();
        TLegend *legend = noteLegend(0.62, 0.925 - 0.051 * 2, 0.93, 0.925);
        for (int s = 0; s < 2; s++)
        {
            TH1D *weighted = (TH1D *)file[s]->Get("gen_vz_1");
            TH1D *luminous = (TH1D *)file[s]->Get("lum_vz");
            TH1D *rebinnedWeighted = (TH1D *)weighted->Rebin(5, Form("vz_weighted_rebin_%d", s));
            TH1D *rebinnedLuminous = (TH1D *)luminous->Rebin(5, Form("vz_luminous_rebin_%d", s));
            TH1D *ratio = ratioHist(rebinnedWeighted, rebinnedLuminous, Form("vz_ratio_%d", s));
            noteHist(ratio, s == 0 ? 0 : 2, true); // coherent black, incoherent blue
            ratio->SetLineWidth(1);
            ratio->SetMarkerStyle(s == 0 ? 20 : 25);
            ratio->Draw("P SAME");
            legend->AddEntry(ratio, s == 0 ? "Coherent sample set" : "Incoherent sample set", "p");
        }
        noteCutLine(windowLow, 0.9, 1.07);
        noteCutLine(windowHigh, 0.9, 1.07);
        legend->Draw();
        noteLabel("#phi #rightarrow K^{+}K^{-} embedding");
        c->Print("vz_closure.pdf");
    }
}
