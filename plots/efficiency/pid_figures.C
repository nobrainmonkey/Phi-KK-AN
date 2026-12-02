// Run from plots/efficiency/:   root -l -b -q pid_figures.C
//
// FIGURES OF THE KAON PID EFFICIENCY for the analysis note, in the note style. Only histograms saved by the
// chain are drawn; no number is recomputed.
//
// Coherent (step 15, results/coherent/step15_pid_efficiency.C): the efficiency of chi2_KK <= 15 is counted in
// the phi sample itself. Selected pairs WITHOUT the PID cut are sorted by their corrected chi2_KK. Kaon pairs
// that the cut loses would sit just above it, in the "gap" 15 < chi2_KK <= 60; pairs above 60 are not kaon pairs.
//   pid_coherent_chi2.pdf       corrected chi2_KK of the pairs in the mass window and of those above it (1.04-1.20)
// Two cross-checks of the coherent efficiency (data_analysis/PID/coherent, made before the chain; only drawn here):
//   pid_coherent_chi2_fit.pdf   fit of the chi2_KK distribution of the window pairs with a kaon shape plus a rising
//                               background (Chi2Fit.C); the efficiency is the fraction of the kaon shape below the cut
//   pid_coherent_pool_pt.pdf, pid_coherent_pool_y.pdf   efficiency of chi2_KK <= 15 from the TOF kaon map applied to the
//                               coherent MC pairs (PoolMap.C, PoolEff.C), against pair pT and pair rapidity
//
// Incoherent (steps 12, 13, 16): a kaon pair with momenta (p1, p2) passes chi2_KK <= 10 and chi2_pipi >= 15 with
// the probability P(p1, p2), measured with TOF-identified kaons (one donor track per kaon at its momentum,
// 10 MeV/c boxes). Every reconstructed MC pair is weighted with P of its two kaons (the "afterburner").
//   pid_incoherent_donors.pdf   TOF kaon donors per momentum box, and the tracks removed as non-kaons
//   pid_incoherent_map.pdf      P(p1, p2)
//   pid_incoherent_map_zoom.pdf the same with the colour scale from 0.95 to 1
//   pid_incoherent_eff_pt.pdf   resulting PID efficiency of the selected MC pairs against pair pT
//   pid_incoherent_eff_y.pdf    and against pair rapidity
//
// Reads   ../../results/coherent/output/nominal/pid_efficiency/pid_efficiency.root     chi2_window, chi2_above, eps_pid*
//         ../../data_analysis/PID/coherent/chi2_fit/chi2_fit_pt010.root                chi2_window, fit_window (its parameters)
//         ../../data_analysis/PID/coherent/pool/pool_eff.root                          effPtHist, effYHist, passPtHist, allPtHist
//         ../../results/incoherent/output/nominal/pid_map/pid_map.root                 donorsHist, removedHist, hTrackDrawP
//         ../../results/incoherent/output/nominal/mc_efficiency/mc_efficiency.root     eff_pid_pt, eff_pid_y, rc_pt, rc_pt_no_pid
// Writes  the PDF files above and pid_figures.txt
#include "../NoteStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TBox.h"
#include "TF1.h"
#include "TLine.h"
#include <cmath>
#include <cstdio>

void pid_figures()
{
    setNoteStyle();
    FILE *out = fopen("pid_figures.txt", "w");

    // =================================================================================
    // Coherent: the gap count
    // =================================================================================
    {
        TFile *file = TFile::Open("../../results/coherent/output/nominal/pid_efficiency/pid_efficiency.root");
        TH1D *window = (TH1D *)file->Get("chi2_window");
        TH1D *above = (TH1D *)file->Get("chi2_above");
        window->SetDirectory(0);
        above->SetDirectory(0);
        double epsPid = ((TParameter<double> *)file->Get("eps_pid"))->GetVal();
        double lower68 = ((TParameter<double> *)file->Get("eps_pid_lower68"))->GetVal();
        double lower95 = ((TParameter<double> *)file->Get("eps_pid_lower95"))->GetVal();
        file->Close();
        gROOT->cd();
        // counts in the three ranges (bin width 2.5; the last bin holds everything above 100)
        int binCut = window->GetXaxis()->FindBin(15 - 1e-3), binGap = window->GetXaxis()->FindBin(60 - 1e-3), nBins = window->GetNbinsX();
        fprintf(out, "coherent: pairs in the mass window with chi2_KK <= 15: %.0f, 15-60: %.0f, > 60: %.0f\n", window->Integral(1, binCut), window->Integral(binCut + 1, binGap),
                window->Integral(binGap + 1, nBins + 1));
        fprintf(out, "coherent: pairs above the window with chi2_KK <= 15: %.0f, 15-60: %.0f, > 60: %.0f\n", above->Integral(1, binCut), above->Integral(binCut + 1, binGap),
                above->Integral(binGap + 1, nBins + 1));
        fprintf(out, "coherent: eps_PID = %.4f, one-sided lower limit %.4f (68%% CL), %.4f (95%% CL)\n", epsPid, lower68, lower95);

        TCanvas *c = noteCanvas("c_chi2");
        c->SetLogy();
        double top = 3e4;
        noteFrame(c, 0, 0.5, 105, top, "Corrected #chi^{2}_{KK}", "Pairs / 2.5");
        TBox *gap = new TBox(15, 0.5, 60, 60);
        gap->SetFillColorAlpha(noteColor(5), 0.25);
        gap->SetLineWidth(0);
        gap->Draw();
        noteHist(above, 2, false);
        above->SetLineStyle(1);
        above->SetLineWidth(2);
        above->Draw("HIST SAME");
        noteHist(window, 0, true);
        // only the filled bins of the window are drawn (log scale)
        window->Draw("E1 SAME");
        noteCutLine(15, 0.5, 300);
        noteLabel("Coherent #phi #rightarrow K^{+}K^{-} candidates", "all cuts except PID");
        TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(window, "1.00 < M_{KK} < 1.04 GeV/c^{2}", "lep");
        legend->AddEntry(above, "1.04 < M_{KK} < 1.20 GeV/c^{2}", "l");
        legend->AddEntry(gap, "15 < #chi^{2}_{KK} #leq 60", "f");
        legend->Draw();
        c->RedrawAxis();
        c->Print("pid_coherent_chi2.pdf");
    }

    // =================================================================================
    // Coherent, cross-check 1: fit of the chi2_KK distribution (data_analysis/PID/coherent/Chi2Fit.C, pair pT <= 0.10).
    //   kaon pairs   N / (2 s) exp(-x / (2 s))       two tracks with Gaussian nSigmaKaon of variance s
    //   background   B (n + 1) / 60^(n+1) x^n        n from the pairs outside the mass window
    // The parameters are read from the saved function; the curves are drawn as pairs per bin.
    // =================================================================================
    {
        TFile *file = TFile::Open("../../data_analysis/PID/coherent/chi2_fit/chi2_fit_pt010.root");
        TH1D *window = (TH1D *)file->Get("chi2_window");
        window->SetDirectory(0);
        TF1 *saved = (TF1 *)file->Get("fit_window");
        double nKaon = saved->GetParameter(0), s = saved->GetParameter(1), nBackground = saved->GetParameter(2), power = saved->GetParameter(3);
        double sError = saved->GetParError(1);
        file->Close();
        gROOT->cd();
        double width = window->GetBinWidth(1);
        TF1 *kaon = new TF1("kaon_shape", "[2]*[0]/(2*[1])*exp(-x/(2*[1]))", 0, 60);
        kaon->SetParameters(nKaon, s, width);
        TF1 *background = new TF1("background_shape", "[2]*[0]*([1]+1)/pow(60,[1]+1)*pow(x,[1])", 0, 60);
        background->SetParameters(nBackground, power, width);
        double efficiency = 1 - std::exp(-15 / (2 * s));
        double efficiencyError = std::exp(-15 / (2 * s)) * 15 / (2 * s * s) * sError;
        fprintf(out, "coherent, chi2 fit: kaon pairs %.1f, s = %.3f +- %.3f, background %.1f pairs in 0-60; efficiency of chi2_KK <= 15: %.4f +- %.4f\n", nKaon, s, sError, nBackground, efficiency,
                efficiencyError);
        TCanvas *c = noteCanvas("c_chi2_fit");
        c->SetLogy();
        noteFrame(c, 0, 0.05, 60, 30 * window->GetMaximum(), "Corrected #chi^{2}_{KK}", Form("Pairs / %.1f", width));
        noteHist(window, 0, true);
        noteFunction(kaon, 1, 1);
        kaon->Draw("SAME");
        window->Draw("E1 SAME");
        noteCutLine(15, 0.05, 0.3 * window->GetMaximum());
        noteLabel("Coherent #phi #rightarrow K^{+}K^{-} candidates", "mass window, all cuts except PID");
        TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(window, "data", "lep");
        legend->AddEntry(kaon, Form("N/(2s) e^{#minus#chi^{2}/2s}, s = %.2f #pm %.2f", s, sError), "l");
        legend->AddEntry((TObject *)0, Form("fraction below 15: %.3f", efficiency), "");
        legend->Draw();
        c->Print("pid_coherent_chi2_fit.pdf");
    }

    // =================================================================================
    // Coherent, cross-check 2: the TOF kaon map applied to the coherent MC pairs (data_analysis/PID/coherent/PoolEff.C)
    // =================================================================================
    {
        TFile *file = TFile::Open("../../data_analysis/PID/coherent/pool/pool_eff.root");
        TH1D *eff[2] = {(TH1D *)file->Get("effPtHist"), (TH1D *)file->Get("effYHist")};
        TH1D *passPt = (TH1D *)file->Get("passPtHist"), *allPt = (TH1D *)file->Get("allPtHist");
        double epsAll = passPt->Integral() / allPt->Integral();
        eff[0]->SetDirectory(0);
        eff[1]->SetDirectory(0);
        file->Close();
        gROOT->cd();
        fprintf(out, "coherent, TOF kaon map on the MC pairs: efficiency of chi2_KK <= 15 for all bins %.4f; per pT bin", epsAll);
        for (int b = 1; b <= eff[0]->GetNbinsX(); b++) fprintf(out, " %.4f", eff[0]->GetBinContent(b));
        fprintf(out, "; per y bin");
        for (int b = 1; b <= eff[1]->GetNbinsX(); b++) fprintf(out, " %.4f", eff[1]->GetBinContent(b));
        fprintf(out, "\n");
        const char *axisName[2] = {"pt", "y"};
        const char *axisTitle[2] = {"p_{T}^{KK} [GeV/c]", "y_{KK}"};
        for (int k = 0; k < 2; k++)
        {
            TCanvas *c = noteCanvas(Form("c_pool_%d", k));
            noteFrame(c, eff[k]->GetXaxis()->GetXmin(), 0.96, eff[k]->GetXaxis()->GetXmax(), 1.02, axisTitle[k], "#varepsilon_{PID} from the TOF kaon map");
            TLine *all = new TLine(eff[k]->GetXaxis()->GetXmin(), epsAll, eff[k]->GetXaxis()->GetXmax(), epsAll);
            all->SetLineColor(noteColor(5));
            all->SetLineStyle(2);
            all->SetLineWidth(2);
            all->Draw();
            TLine *one = new TLine(eff[k]->GetXaxis()->GetXmin(), 1, eff[k]->GetXaxis()->GetXmax(), 1);
            one->SetLineColor(noteColor(1));
            one->SetLineWidth(2);
            one->Draw();
            noteHist(eff[k], 0, true);
            eff[k]->Draw("E1 SAME");
            noteLabel("Coherent #phi #rightarrow K^{+}K^{-}, embedding", "#chi^{2}_{KK} #leq 15, map from TOF kaons");
            TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(eff[k], "selected MC pairs", "lep");
            legend->AddEntry(all, Form("all bins, %.3f", epsAll), "l");
            legend->AddEntry(one, "used in the analysis, 1.00", "l");
            legend->Draw();
            c->Print(Form("pid_coherent_pool_%s.pdf", axisName[k]));
        }
    }

    // =================================================================================
    // Incoherent: the map from TOF kaons and the efficiency of the MC pairs
    // =================================================================================
    {
        TFile *file = TFile::Open("../../results/incoherent/output/nominal/pid_map/pid_map.root");
        TH1D *donors = (TH1D *)file->Get("donorsHist");
        TH1D *removed = (TH1D *)file->Get("removedHist");
        TH2D *map = (TH2D *)file->Get("hTrackDrawP");
        donors->SetDirectory(0);
        removed->SetDirectory(0);
        map->SetDirectory(0);
        file->Close();
        gROOT->cd();
        fprintf(out, "incoherent: TOF kaon donors %.0f, removed as non-kaons %.0f\n", donors->Integral(), removed->Integral());

        // pid_incoherent_donors.pdf
        {
            TCanvas *c = noteCanvas("c_donors");
            c->SetLogy();
            noteFrame(c, 0, 1, 1, 3e9, "p [GeV/c]", "Tracks / 10 MeV/c");
            noteHist(donors, 0, false);
            noteHist(removed, 2, false);
            removed->SetLineStyle(2);
            donors->Draw("HIST SAME");
            removed->Draw("HIST SAME");
            noteLabel("ZDCMB, peripheral hadronic", "TOF-identified kaons, N_{hits} #geq 20");
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(donors, "donors (K^{+} and K^{#minus})", "l");
            legend->AddEntry(removed, "removed as non-kaons", "l");
            legend->Draw();
            c->Print("pid_incoherent_donors.pdf");
        }
        // pid_incoherent_map.pdf and the zoom
        for (int zoom = 0; zoom < 2; zoom++)
        {
            TCanvas *c = noteCanvas(Form("c_map_%d", zoom), true);
            c->SetRightMargin(0.17);
            TH2D *drawn = (TH2D *)map->Clone(Form("map_%d", zoom));
            drawn->GetListOfFunctions()->Clear(); // the palette saved with the histogram belongs to another canvas
            noteHist2D(drawn);
            drawn->GetZaxis()->SetTitle("P(p_{1}, p_{2})");
            drawn->GetZaxis()->SetTitleOffset(1.05);
            // empty boxes (fewer than 30 donors) stay white: their content is 0
            drawn->SetMinimum(zoom == 0 ? 1e-6 : 0.95);
            drawn->SetMaximum(1.0);
            // frame with room for one line of text above the map
            TH1F *frame = c->DrawFrame(0.15, 0.15, 1.0, 1.10);
            noteAxis(frame->GetXaxis());
            noteAxis(frame->GetYaxis());
            frame->GetXaxis()->SetTitle("p_{1} [GeV/c]");
            frame->GetYaxis()->SetTitle("p_{2} [GeV/c]");
            frame->GetXaxis()->SetTitleOffset(1.15);
            frame->GetYaxis()->SetTitleOffset(1.40);
            drawn->Draw("COLZ SAME");
            noteText(0.18, 0.925, zoom == 0 ? "TOF kaons: probability to pass #chi^{2}_{KK} #leq 10 and #chi^{2}_{#pi#pi} #geq 15" : "the same probability, colour scale from 0.95", 13,
                     noteLegendSize);
            c->RedrawAxis();
            c->Print(zoom == 0 ? "pid_incoherent_map.pdf" : "pid_incoherent_map_zoom.pdf");
        }

        TFile *mcFile = TFile::Open("../../results/incoherent/output/nominal/mc_efficiency/mc_efficiency.root");
        TH1D *eff[2] = {(TH1D *)mcFile->Get("eff_pid_pt"), (TH1D *)mcFile->Get("eff_pid_y")};
        TH1D *rcPt = (TH1D *)mcFile->Get("rc_pt"), *rcPtNoPid = (TH1D *)mcFile->Get("rc_pt_no_pid");
        double epsAll = rcPt->Integral() / rcPtNoPid->Integral();
        eff[0]->SetDirectory(0);
        eff[1]->SetDirectory(0);
        mcFile->Close();
        gROOT->cd();
        fprintf(out, "incoherent: eps_PID of all selected MC pairs %.4f; per pT bin", epsAll);
        for (int b = 1; b <= eff[0]->GetNbinsX(); b++) fprintf(out, " %.4f", eff[0]->GetBinContent(b));
        fprintf(out, "; per y bin");
        for (int b = 1; b <= eff[1]->GetNbinsX(); b++) fprintf(out, " %.4f", eff[1]->GetBinContent(b));
        fprintf(out, "\n");

        const char *axisName[2] = {"pt", "y"};
        const char *axisTitle[2] = {"p_{T}^{KK} [GeV/c]", "y_{KK}"};
        for (int k = 0; k < 2; k++)
        {
            TCanvas *c = noteCanvas(Form("c_eff_%d", k));
            noteFrame(c, eff[k]->GetXaxis()->GetXmin(), 0.975, eff[k]->GetXaxis()->GetXmax(), 1.010, axisTitle[k], "#varepsilon_{PID}");
            TLine *all = new TLine(eff[k]->GetXaxis()->GetXmin(), epsAll, eff[k]->GetXaxis()->GetXmax(), epsAll);
            all->SetLineColor(noteColor(5));
            all->SetLineStyle(2);
            all->SetLineWidth(2);
            all->Draw();
            noteHist(eff[k], 0, true);
            eff[k]->Draw("E1 SAME");
            noteLabel("Incoherent #phi #rightarrow K^{+}K^{-}, embedding", "PID weight from TOF kaons");
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(eff[k], "selected MC pairs", "lep");
            legend->AddEntry(all, Form("all bins, %.3f", epsAll), "l");
            legend->Draw();
            c->Print(Form("pid_incoherent_eff_%s.pdf", axisName[k]));
        }
    }
    fclose(out);
}
