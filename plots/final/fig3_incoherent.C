// Figure 3: incoherent cross section with (a) free-proton spectra and (b) Sartre, STARlight and mVMD-GGM.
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
    // Keep the data and curve keys in the same position in both panels.
    auto panelLegend = [](double right, int rows) {
        auto *key = new TLegend(right - .260, .946 - .050 * rows, right - .014, .946);
        key->SetFillStyle(0);
        key->SetMargin(.22);
        key->SetTextSize(29);
        return key;
    };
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
    auto *e401 = theory->Get<TGraph>("E401");
    auto *zeus = theory->Get<TGraph>("ZEUS");
    drawPoints(e401, 24, 1.8, grey);
    drawPoints(zeus, 26, 1.9, orange);
    drawLine(sum, kBlack, 4);
    drawPoints(data, 21, 1.6, kBlack);
    gPad->RedrawAxis();

    text.DrawLatex(0.028, 2.5, "#scale[1.1]{(a)}");
    TLegend *legend = panelLegend(.506, 4);
    legend->AddEntry(data, "This work", "p");
    legend->AddEntry(sum, "Fitted sum", "l");
    auto *elasticKey = static_cast<TGraph *>(e401->Clone());
    elasticKey->SetLineStyle(7);
    legend->AddEntry(zeus, "ZEUS, #gammap #rightarrow #phiY", "pl");
    legend->AddEntry(elasticKey, "E401, #gammap #rightarrow #phip", "pl");
    legend->Draw();

    // ---- (b) Sartre. Thin lines: Coulomb XnXn. Thick lines: with 1/2 (0nXn + Xn0n) added
    newPad(0.567, 0.151, 0.989, 0.974);
    gPad->SetLogy();
    frame = newFrame(0, 6e-3, .85, 4, ";#font[52]{p}_{T}^{2}  [(GeV/#font[52]{c})^{2}]", 2.1);
    frame->SetNdivisions(505, "x");
    frame->GetXaxis()->SetDecimals();
    drawBoxes(syst);
    drawLine((TGraph *)theory->Get("sartre_smooth_XnXn"), grey, 2, 3);
    drawSartreFluctuating(theory->Get<TGraph>("sartre_fluctuating_XnXn"), 2);
    auto *smooth = theory->Get<TGraph>("sartre_smooth_XnXn_half");
    auto *fluctuating = theory->Get<TGraph>("sartre_fluctuating_XnXn_half");
    drawLine(smooth, grey, 5, 3);
    drawSartreFluctuating(fluctuating, 5);
    // Use only the incoherent component of Fig. 2's STARlight prediction.
    // Both tagged curves use the displayed Sartre range, without a fitted scale.
    auto inPanel = [theory](const char *name) {
        auto *prediction = theory->Get<TGraph>(name);
        if (!prediction) throw std::runtime_error(Form("Missing %s in theory.root", name));
        auto *curve = new TGraph();
        for (int i = 0; i < prediction->GetN(); ++i)
        {
            const double pt2 = prediction->GetPointX(i);
            if (pt2 >= .29 * .29 && pt2 <= .90 * .90)
                curve->AddPoint(pt2, prediction->GetPointY(i));
        }
        return curve;
    };
    auto *starlight = inPanel("starlight_pt2_incoherent");
    auto *mvmd = inPanel("guzey_pt2_incoherent");
    drawSTARlight(starlight);
    drawMVMDGGM(mvmd);
    data = (TGraphErrors *)data->Clone(); // so that a change of the points here leaves (a) alone
    drawPoints(data, 21, 1.6, kBlack);
    gPad->RedrawAxis();

    text.DrawLatex(0.028, 2.5, "#scale[1.1]{(b)}");
    legend = panelLegend(.989, 5);
    legend->AddEntry(data, "This work", "p");
    legend->AddEntry(fluctuating, "Sartre, fluctuating nucleons", "l");
    legend->AddEntry(smooth, "Sartre, smooth nucleons", "l");
    legend->AddEntry(starlight, "STARlight", "l");
    legend->AddEntry(mvmd, "mVMD-GGM, XnXn estimate", "l");
    legend->Draw();

    // Line weight distinguishes the two neutron selections for Sartre only.
    TLine *thin = new TLine, *thick = new TLine;
    thin->SetLineWidth(2);
    thick->SetLineWidth(5);
    TLegend *selection = new TLegend(.581, .179, .838, .293);
    selection->SetFillStyle(0);
    selection->SetTextSize(28);
    selection->SetMargin(.21);
    selection->AddEntry(thick, "XnXn with target breakup", "l");
    selection->AddEntry(thin, "Coulomb XnXn only", "l");
    selection->Draw();
    c->Print("fig3_incoherent.pdf");
}
