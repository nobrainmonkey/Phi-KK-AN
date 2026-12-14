#include "Intermediate.h"
// Run from mc_analysis/step3_intermediate/ after read_minitree.C and folding/folding.C
// for both binnings and spectra: root -l -b -q compare_pt.C
// Ratios use the same generated denominator. Both numerators count all selected
// pairs, binned by generated (mcrc) or reconstructed (rc) pair pT, as in step2.
// The folding matrices restrict truth y and Vz. The extra truth pT bins are
// included in migration, separately from feed-in across the y or Vz cuts.
#include "TFile.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLatex.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace {
void checkPt(double value, double expected, const char *what)
{
    if (!std::isfinite(value) || !std::isfinite(expected) ||
        std::abs(value - expected) > 1.e-9 * std::max(1., std::abs(expected)))
        throw std::runtime_error(what);
}
}

void compare_pt(bool bestB = false)
{
    gStyle->SetOptStat(0);
    TString name = bestB ? "compare_pt_best_b" : "compare_pt";
    TCanvas canvas("cPt", "Intermediate pair pT", 1360, bestB ? 460 : 900);
    canvas.Divide(2, bestB ? 1 : 2);
    TFile out(name+".root", "RECREATE");
    FILE *table = fopen(name+".txt", "w");
    if (!table || out.IsZombie()) throw std::runtime_error("Cannot open comparison outputs");
    fprintf(table, "# Pair pT [GeV/c], bins (low,high]. Ratios and errors in fractions. MC statistics only.\n");
    fprintf(table, "# mcrc/MC and rc/MC use all selected pairs. Migration conditions on selected pairs in truth y and Vz.\n");

    for (int v = 0; v < 2; ++v) {
        TString folder = v ? "equal_pt2/" : "";
        TDirectory *dir = out.mkdir(v ? "equal_pt2" : "nominal");
        TFile fold("folding/" + folder + (bestB ? "folding_best_b.root" : "folding.root"));
        for (int m = bestB ? 1 : 0; m < 2; ++m) {
            TFile file(folder + (bestB ? "read_minitree_best_b.root" : m ? "read_minitree_combined.root" : "read_minitree.root"));
            TDirectory *source = m ? (TDirectory *)&fold : fold.GetDirectory("flat_response");
            if (file.IsZombie() || !source) throw std::runtime_error("Missing MC output");
            auto gen = file.Get<TH1D>("mcPtHist");
            auto rc = file.Get<TH1D>("rcPtHist");
            auto mcrc = file.Get<TH1D>("mcrcPtHist");
            auto raw = file.Get<TH2D>("respPtHist");
            auto mig = source->Get<TH2D>("hMigration");
            auto cov = source->Get<TH2D>("hResponseGenCov");
            if (!gen || !rc || !mcrc || !raw || !mig || !cov) throw std::runtime_error("Missing MC histograms");
            TDirectory *dest = dir->mkdir(bestB ? "best_b" : m ? "combined" : "flat");
            dest->cd();
            auto a = (TH1D *)rc->Clone("mcrc_over_mc_pt");
            auto b = (TH1D *)rc->Clone("rc_over_mc_pt");
            a->Reset(); b->Reset();
            const double split = rc->GetBinLowEdge(2);
            checkPt(split, Intermediate::splitPt(v ? "equal_pt2" : "nominal"), "Wrong split");
            const TString model = bestB ? Form("Scan minimum, b = %.4f",fold.Get<TParameter<double>>("slopeB")->GetVal()) :
                                  m ? "Coherent + incoherent" : "Flat pair p_{T}";
            fprintf(table, "\nsplit %.9f   %s\n", split, bestB ? model.Data() : m ? "combined" : "flat pT");
            fprintf(table, "pair pT                  mcrc/mc +- error       rc/mc +- error         rc/mcrc   selected from <=0.10   selected from >0.30\n");
            for (int i = 1; i <= 2; ++i) {
                const int j = i + 1; // one lower outer truth bin
                const double d = gen->GetBinContent(j), r = rc->GetBinContent(i);
                if (!(d > 0 && r > 0)) throw std::runtime_error("Empty pT bin");
                checkPt(source->Get<TH1D>("hRecoAll")->GetBinContent(i), r, "Reconstruction mismatch");
                checkPt(raw->Integral(i,i,1,4), r, "Missing reco pairs");
                checkPt(source->Get<TH1D>("hFolded")->GetBinContent(i) + source->Get<TH1D>("hFeedIn")->GetBinContent(i), r, "Folding mismatch");
                // Shared weighted denominator. Only overlapping events contribute
                // to the covariance, with weight w_gen * w_selected for each.
                for (int k = 0; k < 2; ++k) {
                    TH1D *ratio = k ? b : a;
                    TH1D *num = k ? rc : mcrc;
                    int bin = k ? i : j;
                    double e = num->GetBinContent(bin) / d;
                    double cross = k ? cov->GetBinContent(i,j) : cov->Integral(1,2,j,j);
                    double var = std::pow(num->GetBinError(bin),2) + std::pow(e*gen->GetBinError(j),2) - 2*e*cross;
                    ratio->SetBinContent(i,e);
                    ratio->SetBinError(i,std::sqrt(std::max(0.,var))/d);
                    checkPt(e, file.Get<TH1D>(k ? "effBinByBinPtHist" : "effUnfoldPtHist")->GetBinContent(bin), "Efficiency mismatch");
                }
                fprintf(table, "(%.9f, %.9f]  %.7f +- %.7f    %.7f +- %.7f    %.5f     %.7f              %.7f\n",
                        rc->GetBinLowEdge(i), rc->GetBinLowEdge(i+1), a->GetBinContent(i), a->GetBinError(i),
                        b->GetBinContent(i), b->GetBinError(i), r/mcrc->GetBinContent(j), raw->GetBinContent(i,1)/r, raw->GetBinContent(i,4)/r);
            }
            fprintf(table, "generated pT              P(reco low | selected, gen)   P(reco high | selected, gen)\n");
            for (int j = 1; j <= 4; ++j) {
                double total = gen->GetBinContent(j);
                checkPt(source->Get<TH1D>("hPtGen")->GetBinContent(j), total, "Generated mismatch");
                checkPt(raw->Integral(1,2,j,j), mcrc->GetBinContent(j), "Missing selected pairs");
                checkPt(source->Get<TH1D>("hMiss")->GetBinContent(j) + source->Get<TH1D>("hSelectedTruth")->GetBinContent(j), total, "Truth closure");
                checkPt(mig->Integral(1,2,j,j), 1., "Migration normalization");
                fprintf(table, "%11.9f - %11.9f       %.7f                       %.7f\n", gen->GetBinLowEdge(j), gen->GetBinLowEdge(j+1),
                        mig->GetBinContent(1,j), mig->GetBinContent(2,j));
            }
            mig->Write();
            source->Get<TH2D>("hResponseNorm")->Write();
            canvas.cd(1 + v + (bestB ? 0 : 2*m));
            gPad->SetLeftMargin(.13); gPad->SetBottomMargin(.14); gPad->SetRightMargin(.055);
            const TString title = model +
                Form(", split at %.4f GeV/c", split);
            for (auto h : {a,b}) {
                h->SetTitle(title + ";pair p_{T} [GeV/c];Efficiency");
                h->SetMinimum(0); h->SetMaximum(.05);
                h->GetXaxis()->SetTitleSize(.045); h->GetYaxis()->SetTitleSize(.045);
                h->GetYaxis()->SetTitleOffset(1.28);
                h->SetMarkerStyle(h == a ? 21 : 20);
                h->SetLineColor(h == a ? kRed+1 : kBlue+1);
                h->SetMarkerColor(h->GetLineColor());
                h->SetMarkerSize(1.1);
                h->SetLineWidth(2);
                h->Draw(h == a ? "E1" : "E1 SAME");
                h->Write();
                TLatex label;
                label.SetTextSize(.038); label.SetTextAlign(22); label.SetTextColor(h->GetLineColor());
                for (int i = 1; i <= 2; ++i)
                    label.DrawLatex(h->GetBinCenter(i),h->GetBinContent(i)+(h==a ? -.0026 : .0026),Form("%.3f%%",100*h->GetBinContent(i)));
            }
            auto leg = new TLegend(.165,.67,.53,.86);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(.04);
            leg->AddEntry(a,"mcrc / mc  (truth p_{T})","lp");
            leg->AddEntry(b,"rc / mc  (reco p_{T})","lp");
            leg->Draw();
        }
    }
    fclose(table);
    canvas.Print(name+".pdf");
    canvas.Print(name+".png");
    out.cd();
    canvas.Write();
}
