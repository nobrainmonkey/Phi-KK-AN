// End Matter. Run ./build.sh fig5_rapidity from plots/final/.
// Both spectra are already corrected and divided by the rapidity bin width.
#include "Style.h"
#include <stdexcept>

void fig5_rapidity()
{
    TCanvas *c = newCanvas(860, 835);
    TFile *file = TFile::Open("../../results/combined/output/final_results.root");
    if (!file || file->IsZombie()) throw std::runtime_error("Cannot open final_results.root");

    const char *region[] = {"coherent", "incoherent"};
    const char *label[] = {
        "(a)   #font[52]{p}_{T} #leq 0.10 GeV/#font[52]{c}",
        "(b)   0.30 < #font[52]{p}_{T} < 0.90 GeV/#font[52]{c}"
    };
    TLatex text;
    text.SetTextFont(43);
    text.SetTextSize(30);
    text.SetTextAlign(12);

    for (int i = 0; i < 2; ++i)
    {
        auto *hist = file->Get<TH1D>(Form("%s/dsigma_dy", region[i]));
        auto *syst = file->Get<TGraphAsymmErrors>(Form("%s/dsigma_dy_syst", region[i]));
        if (!hist || !syst || hist->GetNbinsX() != syst->GetN())
            throw std::runtime_error(Form("Missing or mismatched rapidity results for %s", region[i]));

        const double top = i == 0 ? .905 : .495;
        newPad(.165, top - .355, .966, top);
        TH1F *frame = newFrame(-.54, 0, .54, i == 0 ? 2.0 : .4,
                               i == 0 ? ";;" : ";#font[52]{y};", 1.6);
        frame->SetNdivisions(210, "x");
        frame->SetNdivisions(-504, "y");
        frame->GetYaxis()->SetDecimals();
        if (i == 0) frame->SetLabelSize(0, "x");
        drawBoxes(syst);
        drawPoints(new TGraphErrors(hist), i == 0 ? 20 : 21, i == 0 ? 1.8 : 1.45, kBlack);
        gPad->RedrawAxis();
        text.DrawLatexNDC(.195, top - .052, label[i]);
    }
    text.SetTextAlign(22);
    text.SetTextSize(30);
    text.DrawLatexNDC(.565, .958, "Au+Au UPC,  #sqrt{#font[52]{s}_{NN}} = 200 GeV,  XnXn,  #phi #rightarrow K^{+}K^{#minus}");
    text.SetTextAngle(90);
    text.SetTextSize(35);
    text.DrawLatexNDC(.044, .525, "d#sigma/d#font[52]{y}  [mb]");
    c->Print("fig5_rapidity.pdf");
}
