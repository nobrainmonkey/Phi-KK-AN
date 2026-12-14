// From results/intermediate/: root -l -b -q 'step14_pt_shape_combined.C("nominal")'
// Generated pair pT before detector effects. Flat input over 0-1 GeV/c, so the
// unit-area density has the same numerical values as the MC shape weight.
// Use one common normalization, including for the zoom and the two components.
#include "CombinedPt.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TBox.h"
#include "TLine.h"

void step14_pt_shape_combined(TString variation = "nominal")
{
    setCuts(variation);
    TString path = outputDir(variation, "pt_shape_combined") + "pt_shape_combined";
    // Freeze the original two-channel joint fit, before adding intermediate.
    // Reference: ../combined/reference_11pt/prior_parameters.txt (joint_fit.root keys).
    // A_coh, Au radius [fm], interference c and s [GeV/c] from rho, A_inc, b_inc.
    CombinedPt exponential{{436.8016750794867, 7.2043478630460323, 0.9137221556543087,
                            0.02052514203342292, 1.3248722402667679, 3.3951858646298723}};
    // The last dipole parameter is Q0^2 in (GeV/c)^2, not the exponential slope.
    CombinedPt dipole{{435.42271339438707, 7.204838734659452, 0.9137221556543087,
                       0.02052514203342292, 1.6615637014477862, 0.79118093651355481}, true};
    CombinedPt &shape = useDipole ? dipole : exponential;
    shape.build();
    TGraph total, coh, inc;
    total.SetName("combined_pt");
    coh.SetName("coherent_pt");
    inc.SetName("incoherent_pt");
    double area = 0;
    for (int i = 0; i <= shape.n; ++i) {
        double pt = double(i) / shape.n, pt2 = pt * pt;
        double combined = shape.weight(pt);
        double coherent = 2 * pt * PhiPt::coherentShape(&pt2, shape.par) / shape.mean;
        double incoherent = 2 * pt * shape.incoherent(pt2) / shape.mean;
        if (std::abs(combined - coherent - incoherent) > 1e-12)
            throw std::runtime_error("Components do not sum to the input spectrum");
        total.SetPoint(i, pt, combined);
        coh.SetPoint(i, pt, coherent);
        inc.SetPoint(i, pt, incoherent);
        area += (i == 0 || i == shape.n ? 0.5 : 1.) * combined / shape.n;
    }
    if (std::abs(area - 1.) > 1e-12) throw std::runtime_error("Input spectrum normalization");
    printf("Area %.10f, generated pT peak %.5f GeV/c\n", area, total.GetPointX(TMath::LocMax(total.GetN(), total.GetY())));

    const char *axes = ";Generated pair p_{T} [GeV/c];(1/N) dN/dp_{T} [(GeV/c)^{-1}]";
    total.SetLineColor(kRed+1);
    coh.SetLineColor(kBlue+1);
    inc.SetLineColor(kGreen+2);
    for (auto g : {&total, &coh, &inc}) {
        g->SetTitle(axes);
        g->SetLineWidth(g == &total ? 3 : 2);
        g->SetLineStyle(g == &total ? 1 : 2);
    }

    gStyle->SetOptStat(0);
    TCanvas canvas("input_pt", "Generated phi spectrum", 1500, 650);
    canvas.Divide(2, 1);
    for (int zoom = 0; zoom <= 1; ++zoom) {
        canvas.cd(zoom+1);
        gPad->SetLeftMargin(.14); gPad->SetRightMargin(.04);
        gPad->SetTopMargin(.05); gPad->SetBottomMargin(.13);
        gPad->SetTicks(1,1);
        if (!zoom) gPad->SetLogy();
        auto frame = zoom ? gPad->DrawFrame(.10, 0., .30, 1.45, axes)
                          : gPad->DrawFrame(0., .004, 1., 40., axes);
        frame->GetYaxis()->SetTitleOffset(1.35);
        frame->GetXaxis()->SetTitleOffset(1.2);
        TLatex text;
        text.SetTextFont(42); text.SetTextSize(.035);
        if (!zoom) {
            auto band = new TBox(.10, .004, .30, 40.);
            band->SetFillColor(kGray); band->SetFillColorAlpha(kGray+1,.17);
            band->Draw();
            text.DrawLatexNDC(.49,.885,"#phi #rightarrow K^{+}K^{-}, Au+Au 200 GeV, |y| < 0.5");
            text.DrawLatexNDC(.49,.835,"Generated spectrum before selection");
            auto leg = new TLegend(.48,.605,.93,.785);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(.034);
            leg->AddEntry(&total,PhiPt::label(0),"l");
            leg->AddEntry(&coh,"Coherent","l");
            leg->AddEntry(&inc,"Incoherent","l");
            leg->Draw();
        } else {
            text.DrawLatexNDC(.35,.88,"Intermediate region, 0.10 < p_{T} #leq 0.30 GeV/c");
            text.SetTextColor(kGray+3); text.SetTextAlign(22); text.SetTextSize(.031);
            double split = ptEdges[1];
            text.DrawLatex(split,1.12,Form("Bin edge %.4f GeV/c",split));
            auto line = new TLine(split,0.,split,1.03);
            line->SetLineStyle(3); line->SetLineColor(kGray+2); line->SetLineWidth(2);
            line->Draw();
        }
        coh.Draw("L SAME");
        inc.Draw("L SAME");
        total.Draw("L SAME");
        gPad->RedrawAxis();
    }
    canvas.Print(path + ".pdf");
    canvas.Print(path + ".png");
    TFile out(path + ".root","RECREATE");
    FILE *summary = fopen(path + ".txt", "w");
    fprintf(summary, "# Original coherent + incoherent phi fit, 2 pT dSigma/d(pT^2), unit area on [0,1] GeV/c\n");
    for (int i = 0; i < 6; ++i) {
        // Step 15 always scans the exponential slope. Keep its reference separate.
        TParameter<double>(shape.keys[i], exponential.par[i]).Write();
        if (useDipole && i != 2 && i != 3)
            TParameter<double>(shape.dipoleKeys[i], dipole.par[i]).Write();
        fprintf(summary, "%s %.17g\n", useDipole ? shape.dipoleKeys[i] : shape.keys[i], shape.par[i]);
    }
    fprintf(summary, "integral %.12f\n", area);
    fclose(summary);
    total.Write(); coh.Write(); inc.Write();
    canvas.Write();
}
