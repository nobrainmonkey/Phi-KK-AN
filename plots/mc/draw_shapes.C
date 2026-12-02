// Run from plots/mc/, after fill_mc_histograms.C for both samples:   root -l -b -q draw_shapes.C
//
// GENERATED SHAPES OF THE EMBEDDING. The phi are generated flat in pair pT and in rapidity, so every
// generated phi is weighted with the pT shape of the sample:
//     coherent     pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))], with b, c, s measured with coherent
//                  rho0 -> pi+ pi- in the same data (step 12 of the coherent chain). Checked against
//                  the phi data by a scan of b (step 13).
//     incoherent   pT exp(-b pT^2), with b fitted to the phi data (step 15 of the incoherent chain):
//                  the weighted, reconstructed embedding is compared with the sideband-subtracted
//                  data in the 7 pT bins for a grid of b; the bounds are chi2_min + 1.
// The rapidity distribution is left flat. The data dsigma/dy is fitted with N (1 + a y^2) to see
// whether the data ask for another shape (the variation yshape_data of the chains uses that a).
//
// Reads   ../../results/coherent/output/nominal/pt_shape_rho/pt_shape_rho.root       rho pT spectrum, the fit, b, c, s
//         ../../results/coherent/output/nominal/pt_shape_check/pt_shape_check.root   the scan against the phi data
//         ../../results/incoherent/output/nominal/pt_shape_rho/pt_shape_rho.root     rho pT spectrum and slope: shown once
//                                                                                    (pt_shape_rho_incoherent), NOT used for the incoherent phi
//         ../../results/incoherent/output/nominal/pt_shape/pt_shape.root             the scan against the phi data
//         ../../results/<sample>/output/nominal/cross_section/cross_section.root     dsigma_dy_sideband_binbybin
//         mc_histograms_<sample>.root                                                gen_pt_0, gen_pt_1
// Writes
//   pt_shape_rho_coherent.pdf      coherent rho pair pT with the fitted shape
//   pt_shape_check_coherent.pdf    coherent phi data against the reconstructed embedding with several generated shapes
//   pt_shape_chi2_coherent.pdf     chi2 of that comparison against b
//   pt_shape_rho_incoherent.pdf    rho pair pT in the incoherent range with the exponential fit
//   pt_shape_incoherent.pdf        incoherent phi data against the reconstructed embedding with several slopes
//   pt_shape_chi2_incoherent.pdf   chi2 against b
//   generated_pt_<sample>.pdf      generated pair pT without and with the pT weight
//   y_shape_<sample>.pdf           dsigma/dy with the flat and the 1 + a y^2 fit
//   shape_numbers.txt              the numbers
#include "../NoteStyle.h"
#include "TFile.h"
#include "TGraph.h"
#include "TParameter.h"
#include "TBox.h"
#include <cmath>
#include <cstdio>

double readValue(TFile *file, const char *name) { return ((TParameter<double> *)file->Get(name))->GetVal(); }

// highest point of a histogram including its error bar, inside [xLow, xHigh]
double topOf(TH1 *hist, double xLow, double xHigh)
{
    double top = 0;
    for (int b = 1; b <= hist->GetNbinsX(); b++)
    {
        if (hist->GetBinCenter(b) < xLow || hist->GetBinCenter(b) > xHigh) continue;
        top = std::max(top, hist->GetBinContent(b) + hist->GetBinError(b));
    }
    return top;
}

void draw_shapes()
{
    setNoteStyle();
    FILE *numbers = fopen("shape_numbers.txt", "w");
    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleLine[2] = {"Coherent #phi #rightarrow K^{+}K^{-}", "Incoherent #phi #rightarrow K^{+}K^{-}"};

    // ---------------------------------------------------------------------------------
    // Coherent rho: the measured pT shape
    // ---------------------------------------------------------------------------------
    {
        TFile *file = TFile::Open("../../results/coherent/output/nominal/pt_shape_rho/pt_shape_rho.root");
        TH1D *rho = (TH1D *)file->Get("rho_pt_y05_tof");
        // The fit of step 12 is repeated here to get the curves (the chain saves b, c, s, which are compared below):
        // 1. incoherent part C pT exp(-bInc pT^2) on 0.25 < pT < 0.60 GeV/c;  2. the coherent shape plus that part, fixed, on 0 - 0.10 GeV/c.
        TF1 *incoherentFit = new TF1("rho_incoherent_fit", "[0]*x*exp(-[1]*x*x)", 0, 0.6);
        incoherentFit->SetParameters(rho->GetBinContent(rho->FindBin(0.3)) / 0.3, 5);
        rho->Fit(incoherentFit, "Q0", "", 0.25, 0.60);
        TF1 *saved = new TF1("rho_refit", "[0]*x*exp(-[1]*x*x)*(1-[2]*exp(-x*x/(2*[3]*[3]))) + [4]*x*exp(-[5]*x*x)", 0, 0.6); // [0] A, [1] b, [2] c, [3] s, [4], [5] incoherent
        saved->SetParameters(2 * rho->GetMaximum() / 0.04, 400, 0.9, 0.02, incoherentFit->GetParameter(0), incoherentFit->GetParameter(1));
        saved->SetParLimits(2, 0, 1);
        saved->SetParLimits(3, 0.005, 0.08);
        saved->FixParameter(4, incoherentFit->GetParameter(0));
        saved->FixParameter(5, incoherentFit->GetParameter(1));
        rho->Fit(saved, "Q0", "", 0, 0.10);
        fprintf(numbers, "coherent rho shape, refit in this macro: b = %.1f, c = %.3f, s = %.2f MeV/c, chi2/ndf = %.1f/%d (the chain: see the next line)\n", saved->GetParameter(1),
                saved->GetParameter(2), 1000 * saved->GetParameter(3), saved->GetChisquare(), saved->GetNDF());
        double b = readValue(file, "rho_b"), c = readValue(file, "rho_c"), s = readValue(file, "rho_s");
        fprintf(numbers, "coherent rho shape: b = %.1f +- %.1f (GeV/c)^-2, c = %.3f +- %.3f, s = %.2f +- %.2f MeV/c\n", b, readValue(file, "rho_b_err"), c, readValue(file, "rho_c_err"), 1000 * s,
                1000 * readValue(file, "rho_s_err"));
        TF1 *total = new TF1("rho_total", "[0]*x*exp(-[1]*x*x)*(1-[2]*exp(-x*x/(2*[3]*[3])))+[4]*x*exp(-[5]*x*x)", 0, 0.2);
        for (int i = 0; i < 6; i++) total->SetParameter(i, saved->GetParameter(i));
        TF1 *noDip = new TF1("rho_no_dip", "[0]*x*exp(-[1]*x*x)+[4]*x*exp(-[5]*x*x)", 0, 0.2);
        for (int i = 0; i < 6; i++) noDip->SetParameter(i, saved->GetParameter(i));
        TF1 *incoherent = new TF1("rho_incoherent", "[0]*x*exp(-[1]*x*x)", 0, 0.2);
        incoherent->SetParameters(saved->GetParameter(4), saved->GetParameter(5));
        // chi2 of the nominal fit range
        double chi2 = 0;
        int nPoints = 0;
        for (int bin = 1; bin <= rho->GetNbinsX(); bin++)
        {
            if (rho->GetBinCenter(bin) > 0.10 || rho->GetBinError(bin) <= 0) continue;
            chi2 += std::pow((rho->GetBinContent(bin) - total->Eval(rho->GetBinCenter(bin))) / rho->GetBinError(bin), 2);
            nPoints++;
        }
        fprintf(numbers, "coherent rho shape: chi2 at the bin centres, 0 - 0.10 GeV/c: %.1f for %d points\n", chi2, nPoints);

        TCanvas *canvas = noteCanvas("c_rho_coherent");
        noteFrame(canvas, 0, 0, 0.2, 1.75 * topOf(rho, 0, 0.2), "Pair p_{T} [GeV/c]", "Pairs / 2.5 MeV/c");
        noteHist(rho, 0, true);
        rho->SetMarkerSize(0.9);
        rho->SetLineWidth(1);
        noteFunction(total, 1, 1);
        noteFunction(noDip, 2, 2);
        noteFunction(incoherent, 5, 3);
        noDip->Draw("SAME");
        incoherent->Draw("SAME");
        rho->Draw("E1 SAME");
        total->SetRange(0, 0.10); // the fitted range
        total->Draw("SAME");
        TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 4, 0.93, 0.925);
        legend->AddEntry(rho, "#rho^{0} #rightarrow #pi^{+}#pi^{-}, ULS #minus LS", "lep");
        legend->AddEntry(total, "Fit, p_{T} < 0.10 GeV/c", "l");
        legend->AddEntry(noDip, "Without the low-p_{T} suppression", "l");
        legend->AddEntry(incoherent, "Incoherent part (fixed)", "l");
        legend->Draw();
        double y = noteLabel("ZDCMB, TOF-matched di-pions", "|y| < 0.5, 0.60 < M_{#pi#pi} < 0.95 GeV/c^{2}");
        noteText(0.52, 0.925 - 0.051 * 4 - 0.03, Form("b = %.0f #pm %.0f (GeV/c)^{-2}", b, readValue(file, "rho_b_err")));
        noteText(0.52, 0.925 - 0.051 * 4 - 0.08, Form("c = %.3f #pm %.3f", c, readValue(file, "rho_c_err")));
        noteText(0.52, 0.925 - 0.051 * 4 - 0.13, Form("s = %.1f #pm %.1f MeV/c", 1000 * s, 1000 * readValue(file, "rho_s_err")));
        canvas->Print("pt_shape_rho_coherent.pdf");
    }

    // ---------------------------------------------------------------------------------
    // Coherent phi: the data against the reconstructed embedding with several generated shapes
    // ---------------------------------------------------------------------------------
    {
        TFile *file = TFile::Open("../../results/coherent/output/nominal/pt_shape_check/pt_shape_check.root");
        TH1D *data = (TH1D *)file->Get("data_pt");
        TH1D *rcRho = (TH1D *)file->Get("rc_pt_rho_b");
        TH1D *rcBest = (TH1D *)file->Get("rc_pt_best_b");
        TH1D *rcFlat = (TH1D *)file->Get("rc_pt_no_weight");
        TH1D *rcStarlight = (TH1D *)file->Get("rc_pt_starlight");
        double bestB = readValue(file, "best_b"), bLow = readValue(file, "b_low"), bHigh = readValue(file, "b_high"), rhoB = readValue(file, "rho_b");
        fprintf(numbers, "coherent phi scan: best b = %.0f (GeV/c)^-2, chi2_min + 1 from %.0f to %.0f; chi2 at best %.2f, at the rho b = %.0f: %.2f (10 bins)\n", bestB, bLow, bHigh,
                readValue(file, "chi2_best"), rhoB, readValue(file, "chi2_rho_b"));
        TCanvas *canvas = noteCanvas("c_check_coherent");
        noteFrame(canvas, 0, -2, 0.1, 1.75 * topOf(data, 0, 0.1), "Reconstructed pair p_{T} [GeV/c]", "Pairs / 10 MeV/c");
        noteHist(rcFlat, 5, false);
        rcFlat->SetLineStyle(3);
        noteHist(rcStarlight, 2, false);
        rcStarlight->SetLineStyle(7);
        noteHist(rcBest, 3, false);
        rcBest->SetLineStyle(2);
        noteHist(rcRho, 1, false);
        rcRho->SetLineStyle(1);
        noteHist(data, 0, true);
        rcFlat->Draw("HIST SAME");
        rcStarlight->Draw("HIST SAME");
        rcBest->Draw("HIST SAME");
        rcRho->Draw("HIST SAME");
        data->Draw("E1 SAME");
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 5, 0.93, 0.925);
        legend->AddEntry(data, "Data, sideband subtracted", "lep");
        legend->AddEntry(rcRho, Form("Embedding, #rho^{0} shape (b = %.0f)", rhoB), "l");
        legend->AddEntry(rcBest, Form("Embedding, best b = %.0f", bestB), "l");
        legend->AddEntry(rcStarlight, "Embedding, STARlight p_{T}", "l");
        legend->AddEntry(rcFlat, "Embedding, no p_{T} weight", "l");
        legend->Draw();
        noteLabel(sampleLine[0]);
        canvas->Print("pt_shape_check_coherent.pdf");
    }

    // ---------------------------------------------------------------------------------
    // chi2 against b, both samples
    // ---------------------------------------------------------------------------------
    const char *scanFile[2] = {"../../results/coherent/output/nominal/pt_shape_check/pt_shape_check.root", "../../results/incoherent/output/nominal/pt_shape/pt_shape.root"};
    for (int s = 0; s < 2; s++)
    {
        TFile *file = TFile::Open(scanFile[s]);
        TGraph *scan = (TGraph *)file->Get("chi2_vs_b");
        double bestB = readValue(file, "best_b"), bLow = readValue(file, "b_low"), bHigh = readValue(file, "b_high"), rhoB = readValue(file, "rho_b");
        double xLow = s == 0 ? 100 : 2.0, xHigh = s == 0 ? 800 : 5.0;
        double minimum = 1e9;
        for (int i = 0; i < scan->GetN(); i++) minimum = std::min(minimum, scan->GetY()[i]);
        TCanvas *canvas = noteCanvas(Form("c_chi2_%d", s));
        noteFrame(canvas, xLow, 0, xHigh, minimum + 14, "Slope b of the generated p_{T} shape [(GeV/c)^{-2}]", s == 0 ? "#chi^{2} (10 bins)" : "#chi^{2} (7 bins)");
        TBox *interval = new TBox(bLow, 0, bHigh, minimum + 1);
        interval->SetFillColorAlpha(noteColor(5), 0.30);
        interval->SetLineWidth(0);
        interval->Draw();
        noteGraph(scan, 0);
        scan->SetMarkerSize(0.5);
        scan->Draw("L SAME");
        TLine *rhoLine = new TLine(rhoB, 0, rhoB, minimum + 8);
        rhoLine->SetLineColor(noteColor(1));
        rhoLine->SetLineStyle(2);
        rhoLine->SetLineWidth(3);
        if (s == 0) rhoLine->Draw(); // coherent only: the rho slope is not used for incoherent production
        TLine *bestLine = new TLine(bestB, 0, bestB, minimum + 8);
        bestLine->SetLineColor(noteColor(2));
        bestLine->SetLineStyle(1);
        bestLine->SetLineWidth(2);
        bestLine->Draw();
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * (s == 0 ? 4 : 3), 0.93, 0.925);
        legend->AddEntry(scan, "#phi data against the embedding", "l");
        legend->AddEntry(bestLine, s == 0 ? Form("Minimum, b = %.0f", bestB) : Form("Minimum, b = %.2f", bestB), "l");
        legend->AddEntry(interval, s == 0 ? Form("#chi^{2}_{min} + 1: %.0f to %.0f", bLow, bHigh) : Form("#chi^{2}_{min} + 1: %.2f to %.2f", bLow, bHigh), "f");
        if (s == 0) legend->AddEntry(rhoLine, Form("#rho^{0}, b = %.0f", rhoB), "l");
        legend->Draw();
        noteLabel(sampleLine[s]);
        canvas->Print(Form("pt_shape_chi2_%s.pdf", sample[s]));
    }

    // ---------------------------------------------------------------------------------
    // Incoherent: rho in the incoherent range (reference), and the phi data against the embedding
    // ---------------------------------------------------------------------------------
    {
        TFile *file = TFile::Open("../../results/incoherent/output/nominal/pt_shape_rho/pt_shape_rho.root");
        TH1D *rho = (TH1D *)file->Get("rho_pt_y05_tof");
        // the fit of step 14 of the incoherent chain, repeated here for the curve
        TF1 *saved = new TF1("rho_inc_refit", "[0]*x*exp(-[1]*x*x)", 0, 1.0);
        saved->SetParameters(rho->GetBinContent(rho->FindBin(0.3)) / 0.3, 4);
        rho->Fit(saved, "Q0", "", 0.30, 0.90);
        fprintf(numbers, "incoherent rho slope, refit in this macro: b = %.3f +- %.3f, chi2/ndf = %.1f/%d\n", saved->GetParameter(1), saved->GetParError(1), saved->GetChisquare(), saved->GetNDF());
        TF1 *fit = new TF1("rho_inc_fit", "[0]*x*exp(-[1]*x*x)", 0.3, 0.9);
        fit->SetParameters(saved->GetParameter(0), saved->GetParameter(1));
        fprintf(numbers, "incoherent rho slope (reference): b = %.3f +- %.3f (GeV/c)^-2 on 0.30 - 0.90 GeV/c\n", readValue(file, "rho_b"), readValue(file, "rho_b_err"));
        TCanvas *canvas = noteCanvas("c_rho_incoherent");
        canvas->SetLogy();
        noteFrame(canvas, 0, 5, 1.0, 40 * rho->GetMaximum(), "Pair p_{T} [GeV/c]", "Pairs / 5 MeV/c");
        noteHist(rho, 0, true);
        rho->SetMarkerSize(0.8);
        rho->SetLineWidth(1);
        noteFunction(fit, 1, 1);
        rho->Draw("E1 SAME");
        fit->Draw("SAME");
        TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(rho, "#rho^{0} #rightarrow #pi^{+}#pi^{-}, ULS #minus LS", "lep");
        legend->AddEntry(fit, Form("p_{T} exp(#minus b p_{T}^{2}), b = %.2f #pm %.2f", readValue(file, "rho_b"), readValue(file, "rho_b_err")), "l");
        legend->Draw();
        noteLabel("ZDCMB, TOF-matched di-pions", "|y| < 0.5, 0.60 < M_{#pi#pi} < 0.95 GeV/c^{2}");
        canvas->Print("pt_shape_rho_incoherent.pdf");
    }
    {
        TFile *file = TFile::Open("../../results/incoherent/output/nominal/pt_shape/pt_shape.root");
        TH1D *data = (TH1D *)file->Get("data_pt");
        TH1D *rcBest = (TH1D *)file->Get("rc_pt_best_b");
        TH1D *rcFlat = (TH1D *)file->Get("rc_pt_no_weight");
        double bestB = readValue(file, "best_b"), bLow = readValue(file, "b_low"), bHigh = readValue(file, "b_high");
        fprintf(numbers, "incoherent phi scan: best b = %.3f (GeV/c)^-2, chi2_min + 1 from %.3f to %.3f\n", bestB, bLow, bHigh);
        // the bins have different widths: draw pairs per bin, as the chain compares them
        TCanvas *canvas = noteCanvas("c_shape_incoherent");
        noteFrame(canvas, 0.3, 0, 0.9, 1.75 * topOf(data, 0.3, 0.9), "Reconstructed pair p_{T} [GeV/c]", "Pairs per bin");
        noteHist(rcFlat, 5, false);
        rcFlat->SetLineStyle(3);
        // The rho slope is not drawn: it is not used for incoherent production (see pt_shape_rho_incoherent).
        noteHist(rcBest, 1, false);
        rcBest->SetLineStyle(1);
        noteHist(data, 0, true);
        rcFlat->Draw("HIST SAME");
        rcBest->Draw("HIST SAME");
        data->Draw("E1 SAME");
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(data, "Data, sideband subtracted", "lep");
        legend->AddEntry(rcBest, Form("Embedding, b = %.2f (fit to #phi)", bestB), "l");
        legend->AddEntry(rcFlat, "Embedding, no p_{T} weight", "l");
        legend->Draw();
        noteLabel(sampleLine[1]);
        canvas->Print("pt_shape_incoherent.pdf");
    }

    // ---------------------------------------------------------------------------------
    // Generated pair pT without and with the pT weight; dsigma/dy with the flat and the 1 + a y^2 fit
    // ---------------------------------------------------------------------------------
    for (int s = 0; s < 2; s++)
    {
        TFile *file = TFile::Open(Form("mc_histograms_%s.root", sample[s]));
        TH1D *flat = (TH1D *)file->Get("gen_pt_0");
        TH1D *weighted = (TH1D *)file->Get("gen_pt_1");
        flat->Scale(1.0 / flat->Integral());
        weighted->Scale(1.0 / weighted->Integral());
        double xHigh = flat->GetXaxis()->GetXmax();
        TCanvas *canvas = noteCanvas(Form("c_gen_pt_%d", s));
        noteFrame(canvas, 0, 0, xHigh, 1.5 * weighted->GetMaximum(), "Generated pair p_{T} [GeV/c]", "Normalized");
        noteHist(flat, 5, false);
        flat->SetLineStyle(2);
        noteHist(weighted, 0, false);
        weighted->SetLineStyle(1);
        flat->Draw("HIST SAME");
        weighted->Draw("HIST SAME");
        double top = 1.5 * weighted->GetMaximum();
        if (s == 0) noteCutLine(0.1, 0, 0.6 * top);
        else
        {
            noteCutLine(0.3, 0, 0.6 * top);
            noteCutLine(0.9, 0, 0.6 * top);
        }
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(flat, "As generated (flat)", "l");
        legend->AddEntry(weighted, "With the p_{T} weight", "l");
        legend->Draw();
        noteLabel(sampleLine[s], "Embedding, generated |y| < 0.5");
        canvas->Print(Form("generated_pt_%s.pdf", sample[s]));

        // rapidity
        TFile *crossFile = TFile::Open(Form("../../results/%s/output/nominal/cross_section/cross_section.root", sample[s]));
        TH1D *dy = (TH1D *)crossFile->Get("dsigma_dy_sideband_binbybin");
        dy->SetDirectory(0);
        TF1 *even = new TF1(Form("even_%d", s), "[0]*(1+[1]*x*x)", -0.5, 0.5);
        even->SetParameters(dy->GetBinContent(1), 0);
        dy->Fit(even, "QN0I"); // as in the chain: compare with the bin integral
        TF1 *constant = new TF1(Form("constant_%d", s), "[0]", -0.5, 0.5);
        constant->SetParameter(0, dy->GetBinContent(1));
        dy->Fit(constant, "QN0I");
        fprintf(numbers, "%s rapidity shape: a = %.2f +- %.2f in N (1 + a y^2), chi2/ndf = %.2f/%d; flat: chi2/ndf = %.2f/%d\n", sample[s], even->GetParameter(1), even->GetParError(1),
                even->GetChisquare(), even->GetNDF(), constant->GetChisquare(), constant->GetNDF());
        TCanvas *canvasY = noteCanvas(Form("c_y_%d", s));
        noteFrame(canvasY, -0.5, 0, 0.5, 1.9 * topOf(dy, -0.5, 0.5), "Pair y", "d#sigma/dy [mb]");
        noteHist(dy, 0, true);
        noteFunction(constant, 2, 1);
        noteFunction(even, 1, 2);
        constant->Draw("SAME");
        even->Draw("SAME");
        dy->Draw("E1 SAME");
        TLegend *legendY = noteLegend(0.52, 0.925 - 0.051 * 3, 0.93, 0.925);
        legendY->AddEntry(dy, "Data, statistical errors", "lep");
        legendY->AddEntry(constant, Form("Flat, #chi^{2}/ndf = %.1f/%d", constant->GetChisquare(), constant->GetNDF()), "l");
        legendY->AddEntry(even, Form("N (1 + a y^{2}), a = %.2f #pm %.2f", even->GetParameter(1), even->GetParError(1)), "l");
        legendY->Draw();
        noteLabel(sampleLine[s]);
        canvasY->Print(Form("y_shape_%s.pdf", sample[s]));
    }
    fclose(numbers);
}
