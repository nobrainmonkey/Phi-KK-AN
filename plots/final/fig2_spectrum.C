// Figure 2: d sigma / d pT^2 of all 13 points with the joint fit.
// Reads   ../../results/combined/output/final_results.root   the points
//         ../../results/combined/output/joint_fit.root       the fit: curves, 68% band, parameters
//         theory.root                                        coherent + incoherent predictions
// Run     ./build.sh fig2_spectrum
#include "Style.h"

void fig2_spectrum()
{
    TCanvas *c = newCanvas(860, 860);
    TFile *results = TFile::Open("../../results/combined/output/final_results.root");
    TFile *fit = TFile::Open("../../results/combined/output/joint_fit.root");
    TFile *theory = TFile::Open("theory.root");
    TGraph *sartre = theory->Get<TGraph>("sartre_pt2_total");
    TGraph *starlight = theory->Get<TGraph>("starlight_pt2_total");
    if (!sartre || !starlight) throw std::runtime_error("Run ./build.sh fig2_spectrum");
    TGraph *total = (TGraph *)fit->Get("band_total_exponential");

    double xmin = 8e-5, xmax = 1.1, ymin = 2e-2, ymax = 6e3;
    newPad(0.169, 0.134, 0.959, 0.872);
    gPad->SetLogx();
    gPad->SetLogy();
    gPad->SetTicks(0, 1); // the upper axis shows pT, see below
    TH1F *frame = newFrame(xmin, ymin, xmax, ymax, ";#font[52]{p}_{T}^{2}  [(GeV/#font[52]{c})^{2}];d#sigma/d#font[52]{p}_{T}^{2}  [mb/(GeV/#font[52]{c})^{2}]", 2.0);
    frame->SetLabelOffset(-0.002, "x");

    // Both event generators include both processes. Guzey is coherent only here.
    drawBand(total, grey, 0.45);
    const char *region[3] = {"coherent", "intermediate", "incoherent"};
    int marker[3] = {20, 33, 21};
    double size[3] = {1.6, 2.4, 1.1};
    for (int i = 0; i < 3; i++) drawBoxes((TGraph *)results->Get(Form("%s/dsigma_dpt2_syst", region[i])));
    drawLine(total, kBlack, 3);
    drawSTARlight(starlight);
    drawSartreFluctuating(sartre);
    TGraph *guzey = theory->Get<TGraph>("guzey_pt2_coherent_1");
    drawMVMDGGM(guzey);
    drawMVMDGGM(theory->Get<TGraph>("guzey_pt2_coherent_2"));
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

    text.SetTextSize(30);
    TLegend *estimate = new TLegend(.19, .795, .72, .85);
    estimate->SetFillStyle(0);
    estimate->SetMargin(.20);
    estimate->SetTextSize(29);
    estimate->AddEntry(guzey, "mVMD-GGM, coherent", "l");
    estimate->Draw();
    text.SetTextColor(guzey->GetLineColor());
    text.SetTextAlign(12);
    text.SetTextSize(26);
    text.DrawLatex(3.7e-4, 1040, "XnXn estimate, no interference");
    text.SetTextSize(30);

    TLegend *legend = new TLegend(.19, .39, .55, .54);
    legend->SetFillStyle(0);
    legend->SetTextSize(30);
    legend->AddEntry(total, "Joint fit", "l");
    legend->AddEntry(sartre, "Sartre bSat", "l");
    legend->AddEntry(starlight, "STARlight", "l");
    legend->Draw();

    // fit results: value, statistical and systematic uncertainty
    text.SetTextAlign(12);
    text.SetTextColor(kBlack);
    text.DrawLatex(1.1e-4, .36, Form("#font[52]{R}_{WS} = %.1f#pm%.1f#pm%.1f fm", number(fit, "R_exponential"), number(fit, "R_exponential_err"), hypot(number(fit, "R_sys"), number(fit, "R_from_cs"))));
    text.DrawLatex(1.1e-4, 0.13, Form("#font[52]{b} = %.1f#pm%.1f#pm%.1f (GeV/#font[52]{c})^{#minus2}", number(fit, "slope_exponential"), number(fit, "slope_exponential_err"), hypot(number(fit, "slope_sys"), number(fit, "slope_from_cs"))));

    text.SetTextColor(kBlack);
    text.SetTextAlign(32);
    text.DrawLatex(0.73, 310, "Au+Au UPC, XnXn");
    text.DrawLatex(0.73, 112, "#sqrt{#font[52]{s}_{NN}} = 200 GeV");
    text.DrawLatex(0.73, 40, "#phi #rightarrow K^{+}K^{#minus}, |#font[52]{y}| < 0.5");
    c->Print("fig2_spectrum.pdf");
}
