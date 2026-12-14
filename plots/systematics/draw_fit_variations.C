// Run from plots/systematics/, after results/combined/joint_fit.C:   root -l -b -q draw_fit_variations.C
//
// COMBINED FIT OF dsigma/dpT^2 REPEATED FOR EVERY VARIATION of the three chains: the fitted Woods-Saxon
// radius R and the incoherent slope b of each refit, with its fit error, against the nominal fit
// (vertical line) and its statistical error (band). Variation tags follow increasing pair pT. Identical tags
// are printed once and a dash marks a region held at nominal. How a shift is
// turned into a systematic uncertainty of R and b (Barlow test, full difference or nothing, source by
// source as for the cross sections) is in the header of results/combined/joint_fit.C and in
// results/SYSTEMATICS.md; the table is in results/combined/output/joint_fit.txt.
//
// Reads   ../../results/combined/output/joint_fit.root   variation_R, variation_slope (bin 1 = nominal, then one
//                                                         labelled bin per variation), R_sys, slope_sys
// Writes  fit_variations_R.pdf, fit_variations_b.pdf, fit_variations_numbers.txt
#include "../NoteStyle.h"
#include "TBox.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

void draw_fit_variations()
{
    setNoteStyle();
    TFile *file = TFile::Open("../../results/combined/output/joint_fit.root");
    FILE *numbers = fopen("fit_variations_numbers.txt", "w");
    const char *histName[2] = {"variation_R", "variation_slope"};
    const char *fileName[2] = {"fit_variations_R", "fit_variations_b"};
    const char *axis[2] = {"Woods-Saxon radius R [fm]", "Incoherent slope b [(GeV/c)^{-2}]"};
    const char *sysName[2] = {"R_sys", "slope_sys"};

    for (int q = 0; q < 2; q++)
    {
        TH1D *hist = (TH1D *)file->Get(histName[q]);
        double systematic = ((TParameter<double> *)file->Get(sysName[q]))->GetVal();
        int nRows = hist->GetNbinsX() - 1; // without the nominal
        double nominal = hist->GetBinContent(1), nominalError = hist->GetBinError(1);
        fprintf(numbers, "%s: nominal %.3f +- %.3f (stat), systematic %.3f\n", histName[q], nominal, nominalError, systematic);

        double low = nominal - nominalError, high = nominal + nominalError;
        for (int b = 2; b <= hist->GetNbinsX(); b++)
        {
            low = std::min(low, hist->GetBinContent(b) - hist->GetBinError(b));
            high = std::max(high, hist->GetBinContent(b) + hist->GetBinError(b));
        }
        double margin = 0.08 * (high - low);
        TCanvas *c = noteCanvas(Form("c_fit_%d", q));
        c->SetLeftMargin(0.44);
        c->SetTopMargin(0.075); // a title line above the frame
        TH2F *frame = new TH2F(Form("frame_fit_%d", q), "", 10, low - margin, high + margin, nRows, 0, nRows);
        noteAxis(frame->GetXaxis());
        noteAxis(frame->GetYaxis());
        frame->GetXaxis()->SetTitle(axis[q]);
        frame->GetXaxis()->SetTitleOffset(1.15);
        frame->GetXaxis()->SetNdivisions(510);
        frame->GetYaxis()->SetLabelSize(0.031);
        frame->GetYaxis()->SetTickLength(0);
        TGraphErrors *points = new TGraphErrors();
        for (int k = 0; k < nRows; k++)
        {
            TString label = hist->GetXaxis()->GetBinLabel(k + 2);
            label.ReplaceAll("@", "");
            int a=label.Index(" / "),b=label.Index(" / ",a+3);
            if(a<0 || b<0) throw std::runtime_error("Expected coherent / intermediate / incoherent variation tags");
            TString left=label(0,a),mid=label(a+3,b-a-3),right=label(b+3,label.Length()-b-3);
            if(left==mid && mid==right) label=left;
            else label.ReplaceAll("nominal","-");
            label.ReplaceAll("_", " ");
            frame->GetYaxis()->SetBinLabel(nRows - k, label);
            points->SetPoint(k, hist->GetBinContent(k + 2), nRows - k - 0.5);
            points->SetPointError(k, hist->GetBinError(k + 2), 0);
            fprintf(numbers, "  %-36s %.3f +- %.3f   shift %+.3f\n", label.Data(), hist->GetBinContent(k + 2), hist->GetBinError(k + 2), hist->GetBinContent(k + 2) - nominal);
        }
        frame->Draw("AXIS");
        TBox *band = new TBox(nominal - nominalError, 0, nominal + nominalError, nRows);
        band->SetFillColorAlpha(noteColor(5), 0.30);
        band->SetLineWidth(0);
        band->Draw();
        TLine *line = new TLine(nominal, 0, nominal, nRows);
        line->SetLineColor(noteColor(1));
        line->SetLineWidth(2);
        line->Draw();
        noteGraph(points, 0);
        points->SetLineWidth(2);
        points->SetMarkerSize(0.9);
        points->Draw("P SAME");
        noteText(0.44, 0.985, "13-point fit", 13);
        noteText(0.955, 0.985, "Band: nominal fit #pm stat.", 33);
        c->RedrawAxis();
        c->Print(Form("%s.pdf", fileName[q]));
    }
    fclose(numbers);
}
