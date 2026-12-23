// End Matter. Run ./build.sh fig6_pileup from plots/final/.
// The crossing/opposite-half result tests the estimator. Its pairs get unit weight.
#include "Style.h"
#include "TBox.h"
#include <stdexcept>

// Separate the markers in the first bin, where the fractions nearly coincide.
// The horizontal bars keep the measured bin edges.
TGraphAsymmErrors *fractionPoints(const TH1D *hist, double offset)
{
    auto *points = new TGraphAsymmErrors(hist);
    points->SetPointX(0, hist->GetBinCenter(1) + offset);
    points->SetPointEXlow(0, hist->GetBinWidth(1) / 2 + offset);
    points->SetPointEXhigh(0, hist->GetBinWidth(1) / 2 - offset);
    return points;
}

void fig6_pileup()
{
    TFile weights("../../results/coherent/output/nominal/pileup_weight/pileup_weight.root");
    TFile errors("../../results/coherent/output/nominal/pileup_uncertainty/pileup_uncertainty.root");
    auto *same = weights.Get<TH1D>("w_same_half");
    auto *control = weights.Get<TH1D>("in_time_other");
    auto *mean = errors.Get<TParameter<double>>("closure");
    auto *unc = errors.Get<TParameter<double>>("closure_err");
    if (!same || !control || !mean || !unc || same->GetNbinsX() != control->GetNbinsX())
        throw std::runtime_error("Missing or incompatible nominal pileup results");

    auto *c = newCanvas(860, 430);
    newPad(.150, .225, .968, .958);
    const double xmax = same->GetXaxis()->GetXmax();
    auto *frame = newFrame(0, .20, xmax, 1.20,
                           ";|#font[52]{V}_{z} + 5 cm|  [cm];In-time fraction", 1.48);
    frame->SetNdivisions(-509, "x");
    frame->SetNdivisions(-505, "y");
    frame->GetYaxis()->SetDecimals();
    frame->SetTitleOffset(1.21, "x");

    const double avg = mean->GetVal(), err = unc->GetVal();
    TBox band(0, avg - err, xmax, avg + err);
    band.SetFillColor(lightBlue);
    band.Draw();
    TLine unity(0, 1., xmax, 1.);
    unity.SetLineStyle(7);
    unity.SetLineColor(grey);
    unity.SetLineWidth(2);
    unity.Draw();

    auto *pairs = fractionPoints(same, -.65);
    auto *check = fractionPoints(control, .65);
    drawPoints(pairs, 20, 1.65, kBlack);
    drawPoints(check, 25, 1.65, blue);
    gPad->RedrawAxis();

    TLegend key(.181, .261, .703, .483);
    key.SetFillStyle(0);
    key.SetMargin(.16);
    key.SetTextSize(30);
    key.AddEntry(pairs, "Same TPC half", "p");
    key.AddEntry(check, "Opposite halves or crossing", "p");
    key.Draw();
    printf("Same-half fraction %.4f to %.4f, control mean %.4f +- %.4f\n",
           same->GetBinContent(1), same->GetBinContent(same->GetNbinsX()), avg, err);
    c->Print("fig6_pileup.pdf");
}
