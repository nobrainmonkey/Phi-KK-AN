// Figure 2: d sigma / d pT^2 of all 13 points with the joint fit.
// Reads   ../../results/combined/output/final_results.root   the points
//         ../../results/combined/output/joint_fit.root       the fit: curves, 68% band, parameters
// Run     ./build.sh fig2_spectrum
#include "Style.h"

void fig2_spectrum()
{
    TCanvas *c = newCanvas(860, 860);
    TFile *results = TFile::Open("../../results/combined/output/final_results.root");
    TFile *fit = TFile::Open("../../results/combined/output/joint_fit.root");
    TGraph *coherent = (TGraph *)fit->Get("band_coherent_exponential");
    TGraph *incoherent = (TGraph *)fit->Get("band_incoherent_exponential");
    TGraph *total = (TGraph *)fit->Get("band_total_exponential");

    double xmin = 8e-5, xmax = 1.1, ymin = 2e-2, ymax = 6e3;
    newPad(0.169, 0.134, 0.959, 0.872);
    gPad->SetLogx();
    gPad->SetLogy();
    gPad->SetTicks(0, 1); // the upper axis shows pT, see below
    TH1F *frame = newFrame(xmin, ymin, xmax, ymax, ";#font[52]{p}_{T}^{2}  [(GeV/#font[52]{c})^{2}];d#sigma/d#font[52]{p}_{T}^{2}  [mb/(GeV/#font[52]{c})^{2}]", 2.0);
    frame->SetLabelOffset(-0.002, "x");

    // the fit, then the points
    fillBelow(coherent, lightBlue, ymin);
    fillBelow(incoherent, lightOrange, ymin);
    drawBand(total, grey, 0.45);
    const char *region[3] = {"coherent", "intermediate", "incoherent"};
    int marker[3] = {20, 33, 21};
    double size[3] = {1.6, 2.4, 1.1};
    for (int i = 0; i < 3; i++) drawBoxes((TGraph *)results->Get(Form("%s/dsigma_dpt2_syst", region[i])));
    drawLine(coherent, blue, 3);
    drawLine(incoherent, orange, 3);
    drawLine(total, kBlack, 4);
    for (int i = 0; i < 3; i++) drawPoints(new TGraphErrors((TH1D *)results->Get(Form("%s/dsigma_dpt2", region[i]))), marker[i], size[i], kBlack);
    gPad->RedrawAxis();

    // upper axis
    TLatex text;
    text.SetTextFont(43);
    text.SetTextAlign(22);
    text.SetTextSize(31);
    double pT[7] = {0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1};
    for (int i = 0; i < 7; i++)
    {
        if (pT[i] * pT[i] < xmin || pT[i] * pT[i] > xmax) continue;
        TLine *tick = new TLine(pT[i] * pT[i], 0.73 * ymax, pT[i] * pT[i], ymax);
        tick->SetLineWidth(2);
        tick->Draw();
        text.DrawLatex(pT[i] * pT[i], 1.55 * ymax, Form("%g", pT[i]));
    }
    text.SetTextSize(35);
    text.DrawLatex(sqrt(xmin * xmax), 4.6 * ymax, "#font[52]{p}_{T}  (GeV/#font[52]{c})");

    // what emits in each region
    double xNuclei[3] = {2.2e-4, 8.0e-4, 4.2e-3}, yNuclei[3] = {550, 550, 550};
    double xNucleon[1] = {2.7e-1}, yNucleon[1] = {550};
    drawBlobs(3, xNuclei, yNuclei, 2.4, 4, blue);
    drawBlobs(1, xNucleon, yNucleon, 1.7, 2, orange);
    text.SetTextSize(30);
    text.SetTextColor(blue);
    text.DrawLatex(4.2e-4, 1850, "Two nuclei");
    text.DrawLatex(4.2e-3, 1850, "Nucleus");
    text.SetTextColor(orange);
    text.DrawLatex(2.7e-1, 1850, "Nucleon");

    // fit results: value, statistical and systematic uncertainty
    text.SetTextAlign(12);
    text.SetTextColor(blue);
    text.DrawLatex(1.1e-4, 22, "#scale[1.07]{Coherent}");
    text.DrawLatex(1.1e-4, 8, Form("#font[52]{R}_{WS} = %.1f#pm%.1f#pm%.1f fm", number(fit, "R_exponential"), number(fit, "R_exponential_err"), hypot(number(fit, "R_sys"), number(fit, "R_from_cs"))));
    text.SetTextColor(orange);
    text.DrawLatex(1.1e-4, 0.36, "#scale[1.07]{Incoherent}");
    text.DrawLatex(1.1e-4, 0.13, Form("#font[52]{b} = %.1f#pm%.1f#pm%.1f (GeV/#font[52]{c})^{#minus2}", number(fit, "slope_exponential"), number(fit, "slope_exponential_err"), hypot(number(fit, "slope_sys"), number(fit, "slope_from_cs"))));

    text.SetTextColor(kBlack);
    text.SetTextAlign(32);
    text.DrawLatex(0.73, 150, "Au+Au UPC, XnXn");
    text.DrawLatex(0.73, 52, "#sqrt{#font[52]{s}_{NN}} = 200 GeV");
    text.DrawLatex(0.73, 18, "#phi #rightarrow K^{+}K^{#minus}, |#font[52]{y}| < 0.5");
    c->Print("fig2_spectrum.pdf");
}
