// Figure 1: mass of the K+K- pairs in (a) the coherent and (b) the incoherent pT range.
// Reads   ../../results/<coherent, incoherent>/output/nominal/yield_2d/yield_2d.root
// Run     ./build.sh fig1_mass
#include "Style.h"

// The nominal fit of step05_yield_2d.C: Voigtian with the PDG width + A q^a exp(-b q), q = M - 2 m_K
double background(double *x, double *p)
{
    double q = x[0] - 2 * 0.493677;
    return q > 0 ? p[0] * pow(q, p[1]) * exp(-p[2] * q) : 0;
}
double peakAndBackground(double *x, double *p) { return p[0] * TMath::Voigt(x[0] - p[1], p[2], p[3]) + background(x, &p[4]); }

void fig1_mass()
{
    TCanvas *c = newCanvas(860, 880);
    TLatex text;
    text.SetTextFont(43);
    text.SetTextAlign(12);

    const char *sample[2] = {"coherent", "incoherent"};
    const char *title[2] = {"(a)  Coherent", "(b)  Incoherent"};
    const char *range[2] = {"#font[52]{p}_{T} #leq 0.10 GeV/#font[52]{c}", "0.30 <  #font[52]{p}_{T} < 0.90 GeV/#font[52]{c}"};
    int color[2] = {blue, orange}, lightColor[2] = {lightBlue, lightOrange};
    double top[2] = {24, 138}; // upper end of the y axis

    for (int i = 0; i < 2; i++)
    {
        TFile *file = TFile::Open(Form("../../results/%s/output/nominal/yield_2d/yield_2d.root", sample[i]));
        TH1D *mass = (TH1D *)file->Get("mass_all");

        // fit, with the start values of the analysis
        TF1 *fit = new TF1("fit", peakAndBackground, 2 * 0.493677, 1.2, 7);
        fit->SetParameters((i ? 200 : 50) * mass->GetBinWidth(1), 1.019, 0.004, 0.004249, 50, 1, 5);
        fit->SetParLimits(1, 1.010, 1.030);
        fit->SetParLimits(2, 0.0005, 0.02);
        fit->FixParameter(3, 0.004249);
        mass->Fit(fit, "WLIRQN");

        // yield: pairs in 1.00 < M < 1.04 minus R times the pairs outside
        double error, yield = ((TH1D *)file->Get("proj_pt_sub"))->IntegralAndError(1, -1, error);
        error = hypot(error, number(file, "R_sigma") * ((TH1D *)file->Get("proj_pt_wout"))->Integral());
        printf("%s: chi2/ndf = %.1f/%d, N = %.1f +- %.1f\n", sample[i], fit->GetChisquare(), fit->GetNDF(), yield, error);

        // in (b) two bins are drawn as one
        if (i == 1)
        {
            mass->Rebin(2);
            fit->SetParameter(0, 2 * fit->GetParameter(0));
            fit->SetParameter(4, 2 * fit->GetParameter(4));
        }
        TF1 *bkg = new TF1("bkg", background, 2 * 0.493677, 1.2, 3);
        bkg->SetParameters(fit->GetParameter(4), fit->GetParameter(5), fit->GetParameter(6));
        fit->SetNpx(1000);
        bkg->SetNpx(1000);
        TGraph *fitLine = new TGraph(fit), *bkgLine = new TGraph(bkg);
        TGraphErrors *points = new TGraphErrors();
        for (int b = 1; b <= mass->GetNbinsX(); b++)
        {
            if (mass->GetBinContent(b) == 0) continue; // no point for an empty bin
            points->SetPoint(points->GetN(), mass->GetBinCenter(b), mass->GetBinContent(b));
            points->SetPointError(points->GetN() - 1, 0, mass->GetBinError(b));
        }

        // draw
        newPad(0.145, i ? 0.131 : 0.551, 0.953, i ? 0.551 : 0.972);
        TH1F *frame = newFrame(0.985, 0, 1.2, top[i], Form(";#font[52]{M}_{K^{+}K^{#minus}}  (GeV/#font[52]{c}^{ 2});Weighted pairs / (%.1f MeV/#font[52]{c}^{ 2})", 1000 * mass->GetBinWidth(1)), 2.1);
        frame->SetTitleSize(28, "y");
        frame->SetNdivisions(505, "x");
        frame->SetNdivisions(505, "y");
        frame->GetXaxis()->SetDecimals();
        if (i == 0) // the mass axis is below (b)
        {
            frame->SetLabelSize(0, "x");
            frame->SetTitleSize(0, "x");
        }
        fillBelow(fitLine, lightColor[i], 0);
        fillBelow(bkgLine, TColor::GetColor("#E4E4E4"), 0);
        drawLine(bkgLine, grey, 3, 7);
        drawLine(fitLine, color[i], 5);
        drawPoints(points, i ? 21 : 20, i ? 0.8 : 1.5, kBlack);
        gPad->RedrawAxis();

        // text
        text.SetTextColor(color[i]);
        text.SetTextSize(34);
        text.DrawLatex(1.0685, 0.865 * top[i], title[i]);
        text.SetTextColor(kBlack);
        text.SetTextSize(30);
        text.DrawLatex(1.0685, 0.725 * top[i], range[i]);
        text.DrawLatex(1.0685, 0.585 * top[i], Form(i ? "#font[52]{N}_{#phi} = %.0f #pm %.0f" : "#font[52]{N}_{#phi} = %.1f #pm %.1f", yield, error));
        if (i == 0)
        {
            TLegend *legend = new TLegend(0.455, 0.71, 0.93, 0.76);
            legend->SetTextSize(30);
            legend->SetNColumns(2);
            legend->SetMargin(0.35);
            legend->AddEntry(fitLine, "Fit", "l");
            legend->AddEntry(bkgLine, "Background", "l");
            legend->Draw();
        }
        else
        {
            text.DrawLatex(1.0685, 0.435 * top[i], "Au+Au UPC, XnXn");
            text.DrawLatex(1.0685, 0.290 * top[i], "#sqrt{#font[52]{s}_{NN}} = 200 GeV, |#font[52]{y}| < 0.5");
        }
    }
    c->Print("fig1_mass.pdf");
}
