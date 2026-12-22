// Figure 4: suppression of coherent phi and J/psi, (a) against W and (b) divided by quantum Glauber against x = (M / W)^2.
// Reads   ../../results/combined/output/final_results.root, joint_fit.root   our coherent cross section
//         theory.root                                                        everything else (make_theory/make_theory.C)
// Run     ./build.sh fig4_suppression
#include "Style.h"

void fig4_suppression()
{
    TCanvas *c = newCanvas(1780, 760);
    TFile *results = TFile::Open("../../results/combined/output/final_results.root");
    TFile *fit = TFile::Open("../../results/combined/output/joint_fit.root");
    TFile *theory = TFile::Open("theory.root");

    // ---- our point: S = (coherent cross section - incoherent part below pT = 0.10 GeV/c) / impulse approximation
    double impulse = number(theory, "phi_impulse"), glauber = number(theory, "phi_glauber"); // mb, and S_Glauber
    double A = number(fit, "A_inc_exponential"), b = number(fit, "slope_exponential");
    double sigma = number(results, "coherent/sigma");
    double S = (sigma - A * (1 - exp(-b * 0.01)) / b) / impulse;
    double stat = number(results, "coherent/sigma_stat") / impulse;
    double up = sigma * number(results, "coherent/syst_up") / impulse, down = sigma * number(results, "coherent/syst_down") / impulse;
    double W = sqrt(200 * 1.019461), x = pow(1.019461 / W, 2);
    printf("S = %.3f +- %.3f (stat) +%.3f -%.3f (syst) +%.3f -%.3f (impulse),  S / S_Glauber = %.3f +- %.3f\n", S, stat, up, down, S * number(theory, "phi_impulse_up"), S * number(theory, "phi_impulse_down"), S / glauber, stat / glauber);
    TGraphErrors *ourS = new TGraphErrors(1), *ourRatio = new TGraphErrors(1);
    TGraphAsymmErrors *ourSBox = new TGraphAsymmErrors(1), *ourRatioBox = new TGraphAsymmErrors(1); // box: systematic and impulse approximation
    ourS->SetPoint(0, W, S);
    ourS->SetPointError(0, 0, stat);
    ourSBox->SetPoint(0, W, S);
    ourSBox->SetPointError(0, 0.037 * W, 0.038 * W, hypot(down, S * number(theory, "phi_impulse_down")), hypot(up, S * number(theory, "phi_impulse_up")));
    ourRatio->SetPoint(0, x, S / glauber);
    ourRatio->SetPointError(0, 0, stat / glauber);
    ourRatioBox->SetPoint(0, x, S / glauber);
    ourRatioBox->SetPointError(0, 0.083 * x, 0.090 * x, hypot(down, S * number(theory, "phi_ratio_down")) / glauber, hypot(up, S * number(theory, "phi_ratio_up")) / glauber);

    const char *experiment[3] = {"alice", "star", "cms"};
    int marker[3] = {24, 20, 25}, color[3] = {red, red, blue};
    TLatex text;
    text.SetTextFont(43);
    text.SetTextSize(30);
    text.SetTextAlign(22);

    // ---- (a)
    newPad(0.073, 0.151, 0.489, 0.974);
    gPad->SetLogx();
    TH1F *frame = newFrame(9, 0, 1200, 1.27, ";#font[52]{W}_{#gammaN}  (GeV);#font[52]{S}_{coh} = #sigma_{#gamma#font[52]{A}} / #sigma_{#gamma#font[52]{A}}(impulse)", 1.75);
    frame->GetXaxis()->SetNoExponent();
    frame->GetYaxis()->SetDecimals();
    drawBand((TGraph *)theory->Get("glauber_jpsi_band"), lightRed);
    drawLine((TGraph *)theory->Get("glauber_jpsi_quantum"), red, 4);
    drawLine((TGraph *)theory->Get("glauber_jpsi_classical"), red, 4, 7);
    drawBand((TGraph *)theory->Get("glauber_phi_band"), lightBlue);
    drawLine((TGraph *)theory->Get("glauber_phi_quantum"), blue, 4);
    drawLine((TGraph *)theory->Get("glauber_phi_classical"), blue, 4, 7);
    TLine line;
    line.SetLineWidth(3);
    line.SetLineStyle(3);
    line.DrawLine(9, 1, 1200, 1);
    for (int i = 0; i < 3; i++)
    {
        drawBoxes((TGraph *)theory->Get(Form("S_%s_syst", experiment[i])));
        drawPoints((TGraph *)theory->Get(Form("S_%s", experiment[i])), marker[i], 1.7, color[i]);
    }
    drawBoxes(ourSBox);
    drawPoints(ourS, 29, 3.0, blue);
    gPad->RedrawAxis();

    text.DrawLatex(12.4, 1.18, "#scale[1.1]{(a)}");
    text.SetTextColor(red);
    text.DrawLatex(330, 0.635, "#scale[1.33]{J/#psi}");
    text.DrawLatex(34.5, 0.66, "STAR");
    text.DrawLatex(640, 0.345, "ALICE");
    text.DrawLatex(25, 1.11, "ALICE");
    text.SetTextColor(blue);
    text.DrawLatex(56, 0.295, "#scale[1.33]{#phi}");
    text.DrawLatex(74, 0.125, "CMS");
    text.DrawLatex(24, 0.345, "This work");
    TLine *solid = new TLine, *dashed = new TLine;
    solid->SetLineWidth(4);
    dashed->SetLineWidth(4);
    dashed->SetLineStyle(7);
    TLegend *legend = new TLegend(0.30, 0.86, 0.48, 0.95);
    legend->SetTextSize(30);
    legend->AddEntry(solid, "Quantum Glauber", "l");
    legend->AddEntry(dashed, "Classical Glauber", "l");
    legend->Draw();

    // ---- (b)
    newPad(0.573, 0.151, 0.989, 0.974);
    gPad->SetLogx();
    frame = newFrame(7e-6, 0, 6e-2, 1.45, ";#font[52]{x} = (#font[52]{M}_{V} / #font[52]{W}_{#gammaN})^{2};#font[52]{S}_{coh} / #font[52]{S}_{Glauber}", 1.75);
    frame->GetYaxis()->SetDecimals();
    frame->SetLabelOffset(-0.003, "x");
    TGraph *trend = (TGraph *)theory->Get("jpsi_trend");
    drawBand(trend, lightRed);
    drawLine(trend, red, 4);
    line.DrawLine(7e-6, 1, 6e-2, 1);
    for (int i = 0; i < 3; i++)
    {
        drawBoxes((TGraph *)theory->Get(Form("ratio_%s_syst", experiment[i])));
        drawPoints((TGraph *)theory->Get(Form("ratio_%s", experiment[i])), marker[i], 1.7, color[i]);
    }
    drawBoxes(ourRatioBox);
    drawPoints(ourRatio, 29, 3.0, blue);
    gPad->RedrawAxis();

    text.SetTextColor(blue);
    text.DrawLatex(5.1e-3, 0.46, "This work, #phi");
    text.DrawLatex(1.9e-4, 0.665, "CMS, #phi");
    text.SetTextColor(red);
    text.DrawLatex(1.75e-2, 0.665, "STAR, J/#psi");
    text.DrawLatex(2.4e-5, 0.56, "ALICE, J/#psi");
    text.SetTextColor(kBlack);
    text.DrawLatex(1.25e-5, 1.345, "#scale[1.1]{(b)}");
    text.DrawLatex(5.6e-5, 1.055, "Multiple scattering only");
    legend = new TLegend(0.71, 0.21, 0.92, 0.27);
    legend->SetTextSize(30);
    legend->AddEntry(trend, "Trend of J/#psi alone", "lf");
    legend->Draw();
    c->Print("fig4_suppression.pdf");
}
