#include "TParameter.h"
// Run from step3_intermediate/unfolding/ after both unfolding.C runs.
// As in step2_incoherent, horizontally offset the markers for visibility.
// Ratios show central values only. Both methods use the same data.
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TStyle.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include <stdexcept>

void compare_results()
{
    gStyle->SetOptStat(0);
    const int nb=2;
    const double xMin=.095, xMax=.305, dx=.005;
    TFile out("compare_results.root","RECREATE");
    for(auto split : {"nominal","equal_pt2"}) {
        auto dir=out.mkdir(split);
        dir->mkdir("combined"); dir->mkdir("flat");
    }
    for(int fixed=0; fixed<2; ++fixed) {
        TString name = fixed ? "unfolding_prior_compare_pt" : "unfolding_slope_compare_pt";
        TCanvas *cCmp = new TCanvas(name, "Intermediate pair pT",1360,960);
        for (int q = 0; q < 4; q++) {
            TString folder = q%2 ? "equal_pt2/" : "";
            TString model = q<2 ? "combined" : "flat";
            TString suffix = q<2 ? "" : "_flat_pt";
            TFile file(folder+"unfolding"+suffix+".root");
            auto bbb=file.Get<TH1D>(fixed ? "dN_dpt" : "bbb_dN_dpt");
            auto unf=file.Get<TH1D>(fixed ? "swapped_prior_dN_dpt" : "dN_dpt");
            if (!bbb || !unf) throw std::runtime_error("Missing unfolded spectra");
            auto dest=out.GetDirectory((q%2?"equal_pt2/":"nominal/")+model);
            dest->cd();
            if (!fixed) {
                for(auto key : {"raw_pt","bbb_corrected_pt","bbb_dN_dpt","corrected_pt","dN_dpt","ratio_to_bbb_pt",
                                "cov_pt","corr_pt","folded_pt","data_pt","keep_pt","swapped_prior_corrected_pt",
                                "swapped_prior_dN_dpt","cross_closure_unfolded_pt","cross_closure_bbb_pt",
                                "yield_pt_bin1","yield_pt_bin2","relErr_pt_bin1","relErr_pt_bin2","nIter","input_cov12"})
                    file.Get(key)->Write(key);
                TFile bin("../"+folder+"bin_by_bin"+suffix+".root");
                dest->cd();
                bin.Get("rc_over_mc_pt")->Write("rc_over_mc_pt");
            }
            dest->cd();
            TString title = Form("%s %s, split at %.4f GeV/c",q<2?"Combined":"Flat p_{T}",fixed?"response":"MC",bbb->GetBinLowEdge(2));
            for(int i=1; i<=nb; ++i) {
                if (bbb == unf || (!fixed && std::abs(unf->GetBinContent(i) / bbb->GetBinContent(i) - file.Get<TH1D>("ratio_to_bbb_pt")->GetBinContent(i)) > 1e-10))
                    throw std::runtime_error("Inconsistent comparison spectra");
            }
            double x0 = (q % 2 == 0) ? 0.0 : 0.5;
            double x1 = x0 + 0.5;
            double y0 = (q < 2) ? 0.5 : 0.0;
            double y1 = y0 + 0.5;
            double ySplit = y0 + 0.32 * (y1 - y0);

            TPad *ptop = new TPad(Form("ptop_%d_%d",fixed,q), "", x0, ySplit, x1, y1);
            ptop->SetLeftMargin(0.16); ptop->SetRightMargin(0.04); ptop->SetTopMargin(0.10); ptop->SetBottomMargin(0.02);
            cCmp->cd(); ptop->Draw();

            TPad *pbot = new TPad(Form("pbot_%d_%d",fixed,q), "", x0, y0, x1, ySplit);
            pbot->SetLeftMargin(0.16); pbot->SetRightMargin(0.04); pbot->SetTopMargin(0.03); pbot->SetBottomMargin(0.32);
            cCmp->cd(); pbot->Draw();

            TGraphErrors *gB = new TGraphErrors(nb);
            TGraphErrors *gU = new TGraphErrors(nb);
            TGraphErrors *gR = new TGraphErrors(nb);
            for (int b = 1; b <= nb; b++) {
                double xc = unf->GetBinCenter(b);
                double bw = unf->GetBinWidth(b);
                double vb = bbb->GetBinContent(b);
                double eb = bbb->GetBinError(b);
                double vu = unf->GetBinContent(b);
                double eu = unf->GetBinError(b);

                gB->SetPoint(b - 1, xc - dx, vb);
                gB->SetPointError(b - 1, 0, eb);
                gU->SetPoint(b - 1, xc + dx, vu);
                gU->SetPointError(b - 1, 0, eu);
                gR->SetPoint(b - 1, xc, (vb != 0) ? vu / vb : 0.0);
                gR->SetPointError(b - 1, 0.5 * bw, 0);
            }

            ptop->cd();
            TH1D *fT = new TH1D(Form("fCmpT_%d_%d",fixed,q), Form("%s;%s;%s", title.Data(), "pair p_{T} [GeV/c]", "dN/dp_{T} [(GeV/c)^{-1}]"), 10, xMin, xMax);
            fT->SetMinimum(0);
            fT->SetMaximum(9000.);
            fT->GetXaxis()->SetLabelSize(0);
            fT->GetYaxis()->SetTitleSize(0.058);
            fT->GetYaxis()->SetTitleOffset(1.30);
            fT->GetYaxis()->SetLabelSize(0.050);
            fT->Draw();

            auto split = new TLine(bbb->GetBinLowEdge(2),0,bbb->GetBinLowEdge(2),9000);
            split->SetLineStyle(3); split->SetLineColor(kGray+1); split->Draw();
            int bCol = kBlack;
            int bMrk = 20;
            gB->SetMarkerStyle(bMrk); gB->SetMarkerSize(1.15); gB->SetMarkerColor(bCol);     gB->SetLineColor(bCol);     gB->SetLineWidth(2); gB->Draw("P SAME");
            gU->SetMarkerStyle(21);   gU->SetMarkerSize(1.10); gU->SetMarkerColor(kRed + 1); gU->SetLineColor(kRed + 1); gU->SetLineWidth(2); gU->Draw("P SAME");

            TLegend *lg = new TLegend(0.655, 0.65, 0.95, 0.86);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.044);
            lg->AddEntry(gB, fixed ? (q<2 ? "Combined prior" : "Flat p_{T} prior") : "Bin-by-bin", "pe");
            lg->AddEntry(gU, fixed ? (q<2 ? "Flat p_{T} prior" : "Combined prior") : Form("Unfolded, iteration %d",file.Get<TParameter<int>>("nIter")->GetVal()), "pe");
            lg->Draw();

            pbot->cd();
            TH1D *fB = new TH1D(Form("fCmpB_%d_%d",fixed,q), fixed ? ";pair p_{T} [GeV/c];Swapped / matched" : ";pair p_{T} [GeV/c];Unf / BBB", 10, xMin, xMax);
            fB->SetMinimum(fixed ? 0.75 : 0.95);
            fB->SetMaximum(1.20);
            fB->GetXaxis()->SetTitleSize(0.115);
            fB->GetXaxis()->SetLabelSize(0.105);
            fB->GetYaxis()->SetTitleSize(fixed ? 0.086 : 0.105);
            fB->GetYaxis()->SetTitleOffset(0.65);
            fB->GetYaxis()->SetLabelSize(0.095);
            fB->GetYaxis()->SetNdivisions(505);
            fB->Draw();

            TLine *uLine = new TLine(xMin, 1.0, xMax, 1.0);
            uLine->SetLineStyle(2); uLine->SetLineColor(kGray + 2); uLine->Draw();

            gR->SetMarkerStyle(21); gR->SetMarkerSize(1.05); gR->SetMarkerColor(kRed + 1); gR->SetLineColor(kRed + 1); gR->SetLineWidth(2); gR->Draw("P SAME");
            TLatex value; value.SetTextAlign(22); value.SetTextSize(.093); value.SetTextColor(kRed+1);
            for (int b=0;b<nb;b++) value.DrawLatex(gR->GetPointX(b),gR->GetPointY(b)+(fixed?.049:.026),Form("%.3f",gR->GetPointY(b)));
        }


        out.cd();
        cCmp->Print(name+".png");
        cCmp->Print(name+".pdf");
        cCmp->Write();
        delete cCmp;
    }
}
