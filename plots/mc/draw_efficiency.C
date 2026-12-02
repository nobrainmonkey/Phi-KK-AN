// Run from plots/mc/, after fill_mc_histograms.C for both samples:   root -l -b -q draw_efficiency.C
//
// EFFICIENCY FROM THE EMBEDDING (step 14 of the coherent chain, step 16 of the incoherent chain).
//
//     rc / mc (bin) = weighted selected pairs in the bin of RECONSTRUCTED pT (or y)
//                     ----------------------------------------------------------------
//                     weighted generated pairs in the bin of GENERATED pT (or y)
//
// with the generated pairs inside the vertex window |vz + 5| <= 45 cm and inside the measured range
// of the other variable. It contains acceptance, tracking, vertex finding, N_prim = 2, the BBC veto
// of the zero-bias event, the hit cut, the mass window and the net migration between bins; for the
// incoherent sample also the kaon PID through the pass probability pid_p on every selected pair.
// The fine-binned curves are selected / generated against the GENERATED quantity (no migration).
//
// Reads   ../../results/<sample>/output/nominal/mc_efficiency/mc_efficiency.root   eff_pt, eff_y, eff_pt_y, rc_*, mc_*, eff_pid_*
//         ../../results/<sample>/output/nominal/yield_2d/yield_2d.root             proj_pt_sub, proj_y_sub (data yields)
//         mc_histograms_<sample>.root                                             fine_*, resolution_*, mc_sel_*
// Writes, for <sample> = coherent, incoherent
//   efficiency_pt_<sample>.pdf, efficiency_y_<sample>.pdf   rc / mc in the analysis bins, and the fine-binned efficiency
//   efficiency_2d_<sample>.pdf                              rc / mc in (pT, y) cells
//   efficiency_vz_<sample>.pdf, efficiency_rate_<sample>.pdf   efficiency against generated vertex z and ZDC rate
//   efficiency_pid_pt_incoherent.pdf, efficiency_pid_y_incoherent.pdf   the PID part alone (with / without pid_p)
//   closure_pt_<sample>.pdf, closure_y_<sample>.pdf         data yields against the weighted reconstructed embedding
//   resolution_pt_<sample>.pdf, resolution_y_<sample>.pdf   reconstructed minus generated, selected pairs
//   efficiency_numbers.txt                                  the numbers
#include "../NoteStyle.h"
#include "TFile.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

// selected / generated, bin by bin, with the error of the numerator only (the denominator is much larger)
TH1D *divide(TH1D *numerator, TH1D *denominator, const char *name)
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

void draw_efficiency()
{
    setNoteStyle();
    gStyle->SetPaintTextFormat(".3f");
    FILE *numbers = fopen("efficiency_numbers.txt", "w");
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}", "Incoherent #phi #rightarrow K^{+}K^{-}"};

    for (int s = 0; s < 2; s++)
    {
        TFile *chain = TFile::Open(Form("../../results/%s/output/nominal/mc_efficiency/mc_efficiency.root", sample[s]));
        TFile *yields = TFile::Open(Form("../../results/%s/output/nominal/yield_2d/yield_2d.root", sample[s]));
        TFile *fill = TFile::Open(Form("mc_histograms_%s.root", sample[s]));
        fprintf(numbers, "=== %s ===\n", sample[s]);

        // -----------------------------------------------------------------------------
        // rc / mc against pT and y, in percent
        // -----------------------------------------------------------------------------
        const char *variable[2] = {"pt", "y"};
        const char *axis[2] = {"Pair p_{T} [GeV/c]", "Pair y"};
        for (int v = 0; v < 2; v++)
        {
            TH1D *eff = (TH1D *)chain->Get(Form("eff_%s", variable[v]))->Clone(Form("eff_%s_%d", variable[v], s));
            eff->Scale(100);
            TH1D *fineSelected = (TH1D *)fill->Get(Form("fine_%s_selected", variable[v]));
            TH1D *fineGenerated = (TH1D *)fill->Get(Form("fine_%s_generated", variable[v]));
            TH1D *fine = divide(fineSelected, fineGenerated, Form("fine_%s_%d", variable[v], s));
            fine->Scale(100);
            TH1D *effNoPid = 0;
            if (s == 1)
            {
                effNoPid = divide((TH1D *)chain->Get(Form("rc_%s_no_pid", variable[v])), (TH1D *)chain->Get(Form("mc_%s", variable[v])), Form("eff_no_pid_%s", variable[v]));
                effNoPid->Scale(100);
            }
            double xLow = eff->GetXaxis()->GetXmin(), xHigh = eff->GetXaxis()->GetXmax();
            if (v == 0) xHigh = fine->GetXaxis()->GetXmax(); // show the efficiency over the generated range
            if (v == 0) xLow = 0;
            double top = 0;
            for (int b = 1; b <= fine->GetNbinsX(); b++) top = std::max(top, fine->GetBinContent(b));
            TCanvas *c = noteCanvas(Form("c_eff_%s_%d", variable[v], s));
            noteFrame(c, xLow, 0, xHigh, 1.55 * top, v == 0 ? "Pair p_{T} [GeV/c]" : "Pair y", "Efficiency [%]");
            noteHist(fine, 5, false);
            fine->SetLineStyle(1);
            fine->SetLineWidth(2);
            noteHist(eff, 0, true);
            fine->Draw("HIST SAME");
            if (effNoPid)
            {
                noteHist(effNoPid, 2, true);
                effNoPid->SetMarkerStyle(24);
                effNoPid->Draw("E1 SAME");
            }
            eff->Draw("E1 SAME");
            TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * (s == 1 ? 3 : 2), 0.93, 0.925);
            legend->AddEntry(eff, s == 1 ? "rc / mc, analysis bins (with PID)" : "rc / mc, analysis bins", "lep");
            if (effNoPid) legend->AddEntry(effNoPid, "Without the PID weight", "lep");
            legend->AddEntry(fine, v == 0 ? "Against generated p_{T}" : "Against generated y", "l");
            legend->Draw();
            noteLabel(sampleLine[s], "Embedding, weighted");
            c->Print(Form("efficiency_%s_%s.pdf", variable[v], sample[s]));

            fprintf(numbers, "rc / mc against %s [%%]:", variable[v]);
            for (int b = 1; b <= eff->GetNbinsX(); b++) fprintf(numbers, " %.3f +- %.3f", eff->GetBinContent(b), eff->GetBinError(b));
            fprintf(numbers, "\n");
        }

        // -----------------------------------------------------------------------------
        // rc / mc in (pT, y) cells
        // -----------------------------------------------------------------------------
        {
            TH2D *eff2d = (TH2D *)chain->Get("eff_pt_y")->Clone(Form("eff2d_%d", s));
            eff2d->Scale(100);
            TCanvas *c = noteCanvas(Form("c_eff2d_%d", s), true);
            noteHist2D(eff2d);
            eff2d->GetXaxis()->SetTitle("Pair p_{T} [GeV/c]");
            eff2d->GetYaxis()->SetTitle("Pair y");
            eff2d->GetZaxis()->SetTitle("rc / mc [%]");
            eff2d->GetZaxis()->SetTitleOffset(1.1);
            eff2d->SetMinimum(0);
            eff2d->SetMarkerSize(s == 0 ? 1.8 : 1.3);
            eff2d->SetMarkerColor(kBlack);
            gStyle->SetPaintTextFormat(s == 0 ? ".2f" : ".1f");
            eff2d->Draw("COLZ TEXT");
            c->Print(Form("efficiency_2d_%s.pdf", sample[s]));
        }

        // -----------------------------------------------------------------------------
        // Efficiency against generated vertex z and against the ZDC rate (pairs generated in the fiducial region)
        // -----------------------------------------------------------------------------
        const char *extra[2] = {"vz", "rate"};
        const char *extraAxis[2] = {"Generated V_{z} [cm]", "ZDC coincidence rate [kHz]"};
        for (int v = 0; v < 2; v++)
        {
            TH1D *ratio = divide((TH1D *)fill->Get(Form("fine_%s_selected", extra[v])), (TH1D *)fill->Get(Form("fine_%s_generated", extra[v])), Form("eff_%s_%d", extra[v], s));
            ratio->Scale(100);
            double top = 0;
            for (int b = 1; b <= ratio->GetNbinsX(); b++) top = std::max(top, ratio->GetBinContent(b));
            double xLow = ratio->GetXaxis()->GetXmin(), xHigh = v == 0 ? ratio->GetXaxis()->GetXmax() : 5.2;
            TCanvas *c = noteCanvas(Form("c_eff_%s_%d", extra[v], s));
            noteFrame(c, xLow, 0, xHigh, 1.6 * top, extraAxis[v], "Efficiency [%]");
            noteHist(ratio, 0, true);
            ratio->Draw("E1 SAME");
            noteLabel(sampleLine[s], "Embedding, weighted");
            c->Print(Form("efficiency_%s_%s.pdf", extra[v], sample[s]));
            // slope of a straight line through the points, relative to the mean
            TF1 line("line", "[0]+[1]*x", xLow, xHigh);
            ratio->Fit(&line, "QN0");
            fprintf(numbers, "efficiency against %s: straight line %.4f + %.5f x [%%], relative change over the range %.1f%%\n", extra[v], line.GetParameter(0), line.GetParameter(1),
                    100 * line.GetParameter(1) * (xHigh - xLow) / line.Eval(0.5 * (xLow + xHigh)));
        }

        // -----------------------------------------------------------------------------
        // PID efficiency alone (incoherent)
        // -----------------------------------------------------------------------------
        if (s == 1)
        {
            for (int v = 0; v < 2; v++)
            {
                TH1D *pid = (TH1D *)chain->Get(Form("eff_pid_%s", variable[v]))->Clone(Form("pid_%s", variable[v]));
                TCanvas *c = noteCanvas(Form("c_pid_%s", variable[v]));
                noteFrame(c, pid->GetXaxis()->GetXmin(), 0.975, pid->GetXaxis()->GetXmax(), 1.02, v == 0 ? "Reconstructed pair p_{T} [GeV/c]" : "Reconstructed pair y", "#varepsilon_{PID}");
                noteHist(pid, 0, true);
                pid->SetMarkerSize(1.4);
                for (int b = 1; b <= pid->GetNbinsX(); b++) pid->SetBinError(b, 0); // with / without on the same pairs: no statistical error shown
                pid->Draw("P SAME");
                TLine *one = new TLine(pid->GetXaxis()->GetXmin(), 1, pid->GetXaxis()->GetXmax(), 1);
                one->SetLineStyle(2);
                one->SetLineColor(noteColor(5));
                one->Draw();
                noteLabel(sampleLine[s], "Embedding with the PID pass probability");
                c->Print(Form("efficiency_pid_%s_incoherent.pdf", variable[v]));
                fprintf(numbers, "PID efficiency alone against %s:", variable[v]);
                for (int b = 1; b <= pid->GetNbinsX(); b++) fprintf(numbers, " %.4f", pid->GetBinContent(b));
                fprintf(numbers, "\n");
            }
        }

        // -----------------------------------------------------------------------------
        // Closure of the shapes: data yields against the weighted reconstructed embedding, analysis bins
        // -----------------------------------------------------------------------------
        for (int v = 0; v < 2; v++)
        {
            TH1D *data = (TH1D *)yields->Get(Form("proj_%s_sub", variable[v]))->Clone(Form("closure_data_%s_%d", variable[v], s));
            TH1D *mc = (TH1D *)chain->Get(Form("rc_%s", variable[v]))->Clone(Form("closure_mc_%s_%d", variable[v], s));
            mc->Scale(data->Integral() / mc->Integral());
            // per unit of the variable, since the bins have different widths
            data->Scale(1, "width");
            mc->Scale(1, "width");
            double chi2 = 0, top = 0;
            for (int b = 1; b <= data->GetNbinsX(); b++)
            {
                chi2 += std::pow((data->GetBinContent(b) - mc->GetBinContent(b)) / data->GetBinError(b), 2);
                top = std::max(top, data->GetBinContent(b) + data->GetBinError(b));
            }
            TCanvas *c = noteCanvas(Form("c_closure_%s_%d", variable[v], s));
            noteFrame(c, data->GetXaxis()->GetXmin(), 0, data->GetXaxis()->GetXmax(), 1.6 * top, v == 0 ? "Reconstructed pair p_{T} [GeV/c]" : "Reconstructed pair y",
                      v == 0 ? "dN/dp_{T} [(GeV/c)^{-1}]" : "dN/dy");
            noteHist(mc, 1, false);
            mc->SetLineStyle(1);
            noteHist(data, 0, true);
            mc->Draw("HIST SAME");
            data->Draw("E1 SAME");
            TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(data, "Data, sideband subtracted", "lep");
            legend->AddEntry(mc, "Embedding, weighted", "l");
            legend->Draw();
            noteLabel(sampleLine[s], Form("#chi^{2}/ndf = %.1f / %d", chi2, data->GetNbinsX() - 1));
            c->Print(Form("closure_%s_%s.pdf", variable[v], sample[s]));
            fprintf(numbers, "closure in %s (data yields against the weighted reconstructed embedding, normalized to the data): chi2/ndf = %.2f/%d\n", variable[v], chi2, data->GetNbinsX() - 1);
        }

        // -----------------------------------------------------------------------------
        // Resolution of the selected pairs
        // -----------------------------------------------------------------------------
        {
            TH1D *resolutionPt = (TH1D *)fill->Get("resolution_pt");
            TH1D *resolutionY = (TH1D *)fill->Get("resolution_y");
            resolutionPt->Scale(1.0 / resolutionPt->Integral());
            resolutionY->Scale(1.0 / resolutionY->Integral());
            TCanvas *c = noteCanvas(Form("c_res_pt_%d", s));
            noteFrame(c, resolutionPt->GetXaxis()->GetXmin(), 0, resolutionPt->GetXaxis()->GetXmax(), 1.45 * resolutionPt->GetMaximum(), "Reconstructed #minus generated pair p_{T} [MeV/c]",
                      "Normalized");
            noteHist(resolutionPt, 0, false);
            resolutionPt->SetLineStyle(1);
            resolutionPt->Draw("HIST SAME");
            noteLabel(sampleLine[s], "Embedding, selected pairs");
            noteText(0.93, 0.915, Form("Mean = %.1f MeV/c", resolutionPt->GetMean()), 33);
            noteText(0.93, 0.865, Form("RMS = %.1f MeV/c", resolutionPt->GetRMS()), 33);
            c->Print(Form("resolution_pt_%s.pdf", sample[s]));

            TCanvas *c2 = noteCanvas(Form("c_res_y_%d", s));
            double range = s == 0 ? 0.1 : 0.03;
            noteFrame(c2, -range, 0, range, 1.45 * resolutionY->GetMaximum(), "Reconstructed #minus generated pair y", "Normalized");
            noteHist(resolutionY, 0, false);
            resolutionY->SetLineStyle(1);
            resolutionY->Draw("HIST SAME");
            noteLabel(sampleLine[s], "Embedding, selected pairs");
            noteText(0.93, 0.915, Form("RMS = %.4f", resolutionY->GetRMS()), 33);
            c2->Print(Form("resolution_y_%s.pdf", sample[s]));
            fprintf(numbers, "resolution: pair pT mean %.2f, RMS %.2f MeV/c; pair y RMS %.4f\n", resolutionPt->GetMean(), resolutionPt->GetRMS(), resolutionY->GetRMS());
        }
        fprintf(numbers, "\n");
    }
    fclose(numbers);
}
