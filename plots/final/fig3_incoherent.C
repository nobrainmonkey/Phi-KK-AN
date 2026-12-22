// Figure 3: incoherent cross section with (a) the spectra measured on free protons and (b) Sartre.
// Reads   ../../results/combined/output/final_results.root   our points
//         theory.root                                        everything else (make_theory/make_theory.C)
// Run     ./build.sh fig3_incoherent
#include "Style.h"

void fig3_incoherent()
{
    TCanvas *c = newCanvas(1780, 760);
    TFile *results = TFile::Open("../../results/combined/output/final_results.root");
    TFile *theory = TFile::Open("theory.root");
    TGraphErrors *data = new TGraphErrors((TH1D *)results->Get("incoherent/dsigma_dpt2"));
    TGraph *syst = (TGraph *)results->Get("incoherent/dsigma_dpt2_syst");
    TLatex text;
    text.SetTextFont(43);
    text.SetTextSize(30);
    text.SetTextAlign(12);

    // ---- (a) free protons, scaled by the fit in make_theory.C
    newPad(0.084, 0.151, 0.506, 0.974);
    gPad->SetLogy();
    TH1F *frame = newFrame(0, 6e-3, 1, 4, ";#font[52]{p}_{T}^{2} or |#font[52]{t}|  [(GeV/#font[52]{c})^{2}];d#sigma/d#font[52]{p}_{T}^{2}  [mb/(GeV/#font[52]{c})^{2}]", 2.1);
    frame->SetNdivisions(505, "x");
    frame->GetXaxis()->SetDecimals();
    TGraph *sum = (TGraph *)theory->Get("proton_sum");
    drawBoxes(syst);
    drawLine((TGraph *)theory->Get("proton_intact"), grey, 4, 7);
    drawLine((TGraph *)theory->Get("proton_breakup"), orange, 5);
    drawLine((TGraph *)theory->Get("proton_breakup_extrapolated"), orange, 4, 3); // no ZEUS data here
    drawPoints((TGraph *)theory->Get("E401"), 24, 1.8, grey);
    drawPoints((TGraph *)theory->Get("ZEUS"), 26, 1.9, orange);
    drawLine(sum, kBlack, 4);
    drawPoints(data, 21, 1.6, kBlack);
    gPad->RedrawAxis();

    text.DrawLatex(0.04, 2.5, "#scale[1.1]{(a)}");
    text.SetTextColor(orange);
    text.DrawLatex(0.56, 0.50, "#scale[1.07]{Proton breaks up}");
    text.DrawLatex(0.56, 0.30, "#gammap #rightarrow #phiY, ZEUS");
    text.SetTextColor(grey);
    text.DrawLatex(0.035, 0.0155, "#scale[1.07]{Proton stays intact}");
    text.DrawLatex(0.035, 0.0093, "#gammap #rightarrow #phip, E401");
    TLegend *legend = new TLegend(0.20, 0.845, 0.40, 0.955);
    legend->SetTextSize(30);
    legend->AddEntry(data, "This work", "p");
    legend->AddEntry(sum, "Fitted sum", "l");
    legend->Draw();

    // ---- (b) Sartre. Thin lines: Coulomb XnXn. Thick lines: with 1/2 (0nXn + Xn0n) added
    newPad(0.567, 0.151, 0.989, 0.974);
    gPad->SetLogy();
    frame = newFrame(0, 6e-3, 1, 4, ";#font[52]{p}_{T}^{2}  [(GeV/#font[52]{c})^{2}]", 2.1);
    frame->SetNdivisions(505, "x");
    frame->GetXaxis()->SetDecimals();
    drawBoxes(syst);
    drawLine((TGraph *)theory->Get("sartre_smooth_XnXn"), grey, 2, 7);
    drawLine((TGraph *)theory->Get("sartre_fluctuating_XnXn"), orange, 2);
    drawLine((TGraph *)theory->Get("sartre_smooth_XnXn_half"), grey, 5, 7);
    drawLine((TGraph *)theory->Get("sartre_fluctuating_XnXn_half"), orange, 5);
    data = (TGraphErrors *)data->Clone(); // so that a change of the points here leaves (a) alone
    drawPoints(data, 21, 1.6, kBlack);
    gPad->RedrawAxis();

    // pictures: a nucleon made of three hot spots, and a smooth one
    double xSpots[3] = {0.713, 0.757, 0.733}, ySpots[3] = {1.24, 1.17, 0.93};
    double xSmooth[1] = {0.12}, ySmooth[1] = {0.069};
    drawBlobs(3, xSpots, ySpots, 2.2, 2, orange);
    drawBlobs(1, xSmooth, ySmooth, 3.5, 2, grey);
    text.SetTextColor(orange);
    text.DrawLatex(0.51, 0.48, "Sartre, fluctuating nucleons");
    text.SetTextColor(grey);
    text.DrawLatex(0.035, 0.030, "Sartre, smooth nucleons");
    text.SetTextColor(kBlack);
    text.DrawLatex(0.04, 2.5, "#scale[1.1]{(b)}");
    legend = new TLegend(0.615, 0.90, 0.80, 0.955);
    legend->SetTextSize(30);
    legend->AddEntry(data, "This work", "p");
    legend->Draw();
    TLine *thin = new TLine, *thick = new TLine;
    thin->SetLineWidth(2);
    thick->SetLineWidth(5);
    legend = new TLegend(0.575, 0.165, 0.85, 0.275);
    legend->SetTextSize(30);
    legend->SetMargin(0.18);
    legend->AddEntry(thin, "Coulomb XnXn", "l");
    legend->AddEntry(thick, "+ Coulomb (0nXn + Xn0n)/2", "l");
    legend->Draw();
    c->Print("fig3_incoherent.pdf");
}
