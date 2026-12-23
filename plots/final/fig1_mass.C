// Figure 1: (a,b) K+K- mass in two pT intervals and (c) reconstructed pT in the phi window.
// Reads the nominal Step 04 skims and Step 05 yields in results/.
// Run ./build.sh fig1_mass
#include "Style.h"
#include "TTree.h"
#include <cmath>
#include <stdexcept>
#include <string>

// The nominal fit of step05_yield_2d.C: Voigtian with the PDG width + A q^a exp(-b q), q = M - 2 m_K
double background(double *x, double *p)
{
    double q = x[0] - 2 * 0.493677;
    return q > 0 ? p[0] * pow(q, p[1]) * exp(-p[2] * q) : 0;
}
double peakAndBackground(double *x, double *p) { return p[0] * TMath::Voigt(x[0] - p[1], p[2], p[3]) + background(x, &p[4]); }

// Panel (c) uses the same weighted pairs as the yields, before efficiency corrections.
// The skims select pT <= 0.10, 0.10 < pT <= 0.30, and 0.30 < pT < 0.90 GeV/c.
void drawPairPt()
{
    TH1D *window = new TH1D("window", "", 36, 0, 0.90);
    TH1D *side = new TH1D("side", "", 36, 0, 0.90);
    window->SetDirectory(nullptr);
    side->SetDirectory(nullptr);
    window->Sumw2();
    side->Sumw2();
    for (const char *region : {"coherent", "intermediate", "incoherent"})
    {
        TString base = Form("../../results/%s/output/nominal/", region);
        TFile skim(base + "data_skim/skim.root");
        TFile yields(base + "yield_2d/yield_2d.root");
        TTree *pairs = skim.Get<TTree>("uls");
        auto *ratio = yields.Get<TParameter<double>>("R_nominal");
        if (!pairs || !ratio) throw std::runtime_error("Missing nominal skim or sideband ratio for " + std::string(region));

        // Step 04 sets in_window for 1.00 < M_KK < 1.04 GeV/c^2. R is specific to each region.
        double pt, w;
        int inWindow;
        pairs->SetBranchAddress("pair_pt", &pt);
        pairs->SetBranchAddress("w", &w);
        pairs->SetBranchAddress("in_window", &inWindow);
        for (Long64_t j = 0; j < pairs->GetEntries(); j++)
        {
            pairs->GetEntry(j);
            // ROOT assigns an exact bin edge to the right. Keep the two inclusive upper cuts on the left.
            if (pt == 0.10 || pt == 0.30) pt = std::nextafter(pt, 0.);
            if (inWindow) window->Fill(pt, w);
            else side->Fill(pt, w * ratio->GetVal());
        }
    }

    newPad(0.145, 0.094, 0.953, 0.349);
    TH1F *frame = newFrame(0, 0, 0.90, 47, ";Pair #font[52]{p}_{T} (GeV/#font[52]{c});Weighted pairs / (25 MeV/#font[52]{c})", 2.1);
    frame->SetTitleSize(24, "y");
    frame->SetTitleOffset(1.30, "x");
    frame->SetNdivisions(509, "x");
    frame->SetNdivisions(505, "y");
    frame->GetXaxis()->SetDecimals();
    side->SetLineColor(grey);
    side->SetFillColor(TColor::GetColor("#DEDEDE"));
    side->SetLineWidth(2);
    side->Draw("hist same");

    TLine edge;
    edge.SetLineStyle(7);
    edge.SetLineWidth(2);
    edge.SetLineColor(blue);
    edge.DrawLine(0.10, 0, 0.10, 30);
    edge.SetLineColor(orange);
    edge.DrawLine(0.30, 0, 0.30, 30);
    TGraphErrors *points = new TGraphErrors(window);
    for (int b = 1; b <= window->GetNbinsX(); b++)
        points->SetPointError(b - 1, window->GetBinWidth(b) / 2, window->GetBinError(b));
    drawPoints(points, 20, 1.15, kBlack);

    TLatex text;
    text.SetTextFont(43);
    text.SetTextAlign(12);
    text.SetTextSize(30);
    text.DrawLatex(0.022, 42, "(c)  1.00 < #font[52]{M}_{K^{+}K^{#minus}} < 1.04 GeV/#font[52]{c}^{2}");
    TLegend *key = new TLegend(0.153, 0.275, 0.59, 0.306);
    key->SetFillStyle(0);
    key->SetTextSize(26);
    key->SetMargin(0.18);
    key->AddEntry(side, "Scaled sidebands", "fl");
    key->Draw();
    gPad->RedrawAxis();
}

void fig1_mass()
{
    TCanvas *c = newCanvas(860, 1230);
    TLatex text;
    text.SetTextFont(43);
    text.SetTextAlign(12);

    const char *sample[2] = {"coherent", "incoherent"};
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

        // Step 05 already includes (W_out,i sigma_R)^2 in each bin variance.
        // For the total, replace those terms by the single shared-R contribution.
        TH1D *sub = (TH1D *)file->Get("proj_pt_sub");
        TH1D *wOut = (TH1D *)file->Get("proj_pt_wout");
        double sigmaR = number(file, "R_sigma"), variance = 0;
        for (int b = 1; b <= sub->GetNbinsX(); b++)
            variance += pow(sub->GetBinError(b), 2) - pow(wOut->GetBinContent(b) * sigmaR, 2);
        double yield = sub->Integral();
        double error = sqrt(variance + pow(wOut->Integral() * sigmaR, 2));
        printf("%s: chi2/ndf = %.1f/%d, N = %.6f +- %.6f\n", sample[i], fit->GetChisquare(), fit->GetNDF(), yield, error);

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
        newPad(0.145, i ? 0.464 : 0.722, 0.953, i ? 0.722 : 0.980);
        TH1F *frame = newFrame(0.985, 0, 1.2, top[i], Form(";#font[52]{M}_{K^{+}K^{#minus}}  (GeV/#font[52]{c}^{ 2});Weighted pairs / (%.1f MeV/#font[52]{c}^{ 2})", 1000 * mass->GetBinWidth(1)), 2.1);
        frame->SetTitleSize(24, "y");
        frame->SetTitleOffset(1.30, "x");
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
        text.SetTextSize(32);
        text.DrawLatex(1.062, 0.855 * top[i], Form("(%c)  %s", 'a' + i, range[i]));
        text.SetTextColor(kBlack);
        text.SetTextSize(30);
        text.DrawLatex(1.075, 0.690 * top[i], Form(i ? "#font[52]{N}_{#phi} = %.0f #pm %.0f" : "#font[52]{N}_{#phi} = %.1f #pm %.1f", yield, error));
        if (i == 0)
        {
            TLegend *legend = new TLegend(0.442, 0.837, 0.925, 0.874);
            legend->SetTextSize(30);
            legend->SetNColumns(2);
            legend->SetMargin(0.35);
            legend->AddEntry(fitLine, "Fit", "l");
            legend->AddEntry(bkgLine, "Background", "l");
            legend->Draw();
        }
        else
        {
            text.DrawLatex(1.0685, 0.501 * top[i], "Au+Au UPC, XnXn");
            text.DrawLatex(1.0685, 0.333 * top[i], "#sqrt{#font[52]{s}_{NN}} = 200 GeV, |#font[52]{y}| < 0.5");
        }
    }
    drawPairPt();
    c->Print("fig1_mass.pdf");
}
