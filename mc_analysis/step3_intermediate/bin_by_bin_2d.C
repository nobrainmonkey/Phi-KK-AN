#include "TParameter.h"
// From step3_intermediate/: root -l -b -q bin_by_bin_2d.C
// Same cell division and pT projection as step2_incoherent. There is one
// integrated y bin, so this must reproduce the 1-D result bin by bin.
#include <stdexcept>
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include <cmath>
#include <cstdio>


void projectPt(TString variation, bool flat, bool bestB=false)
{
    TString folder=variation=="nominal"?"":"equal_pt2/";
    TString suffix=bestB?"_best_b":flat?"_flat_pt":"";
    TString outName=folder+"bin_by_bin_2d"+suffix;
    TString mcFileName=folder+(bestB?"read_minitree_best_b.root":flat?"read_minitree.root":"read_minitree_combined.root");
    TFile dataFile("../../results/intermediate/output/"+variation+"/yield_2d/yield_2d.root");
    TFile mcFile(mcFileName);
    TFile bbb(folder+"bin_by_bin"+suffix+".root");
    TFile unf("unfolding/"+folder+"unfolding"+suffix+".root");
    auto data2d=dataFile.Get<TH2D>("yield_2d_sub");
    auto eff2d=mcFile.Get<TH2D>("effBinByBinPtYHist");
    auto bbb1d_dNdPt=bbb.Get<TH1D>("dN_dpt");
    auto unf_dNdPt=unf.Get<TH1D>("dN_dpt");
    auto eff=bbb.Get<TH1D>("rc_over_mc_pt");
    if(!data2d || !eff2d || !bbb1d_dNdPt || !unf_dNdPt || !eff || eff2d->GetNbinsY()!=1)
        throw std::runtime_error("Missing or inconsistent inputs");
    // Same cells: use the MC errors with the weighted covariance from compare_pt.
    for(int i=1;i<=2;i++) {
        if(std::abs(eff2d->GetBinContent(i,1)-eff->GetBinContent(i))>1.e-12)
            throw std::runtime_error("Projected efficiency mismatch");
        eff2d->SetBinError(i,1,eff->GetBinError(i));
    }
    const int nPt = eff2d->GetNbinsX();
    const int nY  = eff2d->GetNbinsY();
    if (data2d->GetNbinsY() != nPt || data2d->GetNbinsX() != nY) {
        printf("2D bin mismatch between data (%d x %d) and MC (%d x %d)\n",
               data2d->GetNbinsX(), data2d->GetNbinsY(), nPt, nY);
        return;
    }

    // ---------------------------------------------------------------------------------
    // Book 2-D corrected map and 1-D projections
    // ---------------------------------------------------------------------------------
    TDirectory::TContext detached(nullptr);
    TH2D *corr2d = (TH2D *)eff2d->Clone("corrected_2d");
    corr2d->SetTitle("Intermediate 2-D bin-by-bin yield;pair p_{T} [GeV/c];pair y");
    corr2d->Reset();

    TH1D *corrPt = (TH1D *)eff2d->ProjectionX("corrected_pt");
    corrPt->SetTitle("2-D bin-by-bin yield;pair p_{T} [GeV/c];#phi per bin");
    corrPt->Reset();
    TH1D *dNdPt = (TH1D *)corrPt->Clone("dN_dpt");
    dNdPt->SetTitle("Intermediate dN/dp_{T} (|y| < 0.5);pair p_{T} [GeV/c];dN/dp_{T} [(GeV/c)^{-1}]");

    // Cell-by-cell 2-D division: N(ipt, iy) = S(iy, ipt) / eff(ipt, iy)
    // ---------------------------------------------------------------------------------
    printf("\nIntermediate 2-D bin-by-bin correction, MC: %s\n", mcFileName.Data());
    for (int ipt = 1; ipt <= nPt; ipt++) {
        for (int iy = 1; iy <= nY; iy++) {
            double s    = data2d->GetBinContent(iy, ipt);
            double sErr = data2d->GetBinError(iy, ipt);
            double eff  = eff2d->GetBinContent(ipt, iy);
            double eErr = eff2d->GetBinError(ipt, iy);

            double val  = (eff > 0) ? s / eff : 0.0;
            double errD = (eff > 0) ? sErr / eff : 0.0;
            double errM = (eff > 0) ? val * eErr / eff : 0.0;
            double err  = std::sqrt(errD * errD + errM * errM);

            corr2d->SetBinContent(ipt, iy, val);
            corr2d->SetBinError(ipt, iy, err);
        }
    }

    // ---------------------------------------------------------------------------------
    // Project 2-D corrected yield onto pT
    // ---------------------------------------------------------------------------------

    printf("\nProjected pair pT (2-D bin-by-bin vs 1-D bin-by-bin vs 1-D unfolding):\n");
    printf("pT [GeV/c]        2D BBB yield       2D dN/dpT          1D BBB dN/dpT      1D Unf dN/dpT\n");
    for (int ipt = 1; ipt <= nPt; ipt++) {
        double sum = 0, var = 0;
        for (int iy = 1; iy <= nY; iy++) {
            sum += corr2d->GetBinContent(ipt, iy);
            var += std::pow(corr2d->GetBinError(ipt, iy), 2);
        }
        double err = std::sqrt(var);
        double w   = corrPt->GetBinWidth(ipt);
        corrPt->SetBinContent(ipt, sum);
        corrPt->SetBinError(ipt, err);
        dNdPt->SetBinContent(ipt, sum / w);
        dNdPt->SetBinError(ipt, err / w);
        if(std::abs(sum/w-bbb1d_dNdPt->GetBinContent(ipt))>1.e-7 ||
           std::abs(err/w-bbb1d_dNdPt->GetBinError(ipt))>1.e-7) throw std::runtime_error("2D and 1D differ");


        printf("%.3f - %.3f   %6.1f +- %5.1f   %7.1f +- %5.1f",
               corrPt->GetBinLowEdge(ipt), corrPt->GetBinLowEdge(ipt + 1), sum, err, sum / w, err / w);
        if (bbb1d_dNdPt) printf("   %7.1f +- %5.1f", bbb1d_dNdPt->GetBinContent(ipt), bbb1d_dNdPt->GetBinError(ipt));
        if (unf_dNdPt)   printf("   %7.1f +- %5.1f", unf_dNdPt->GetBinContent(ipt),   unf_dNdPt->GetBinError(ipt));
        printf("\n");
    }

    gStyle->SetOptStat(0);
    TCanvas *c=new TCanvas("c2d","Intermediate pair pT",750,550);
    c->cd(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04);
    TH1D *fPt = new TH1D("fPt2d", "Intermediate dN/dp_{T} (|y| < 0.5);pair p_{T} [GeV/c];dN / dp_{T} [(GeV/c)^{-1}]", 10, 0.095, 0.305);
    fPt->SetMinimum(0); fPt->SetMaximum(9000);
    fPt->Draw();

    TGraphErrors *gPt2D = new TGraphErrors(nPt);
    TGraphErrors *gPt1D = new TGraphErrors(nPt);
    TGraphErrors *gPtUn = new TGraphErrors(nPt);
    for (int b = 1; b <= nPt; b++) {
        double x = dNdPt->GetBinCenter(b), dx = 0.005;
        gPt2D->SetPoint(b - 1, x,      dNdPt->GetBinContent(b));
        gPt2D->SetPointError(b - 1, 0, dNdPt->GetBinError(b));
        if (bbb1d_dNdPt) {
            gPt1D->SetPoint(b - 1, x - dx, bbb1d_dNdPt->GetBinContent(b));
            gPt1D->SetPointError(b - 1, 0, bbb1d_dNdPt->GetBinError(b));
        }
        if (unf_dNdPt) {
            gPtUn->SetPoint(b - 1, x + dx, unf_dNdPt->GetBinContent(b));
            gPtUn->SetPointError(b - 1, 0, unf_dNdPt->GetBinError(b));
        }
    }
    gPt1D->SetMarkerStyle(20); gPt1D->SetMarkerColor(kBlack);     gPt1D->SetLineColor(kBlack);     gPt1D->SetLineWidth(2);
    gPt2D->SetMarkerStyle(22); gPt2D->SetMarkerColor(kGreen + 2); gPt2D->SetLineColor(kGreen + 2); gPt2D->SetLineWidth(2); gPt2D->SetMarkerSize(1.2);
    gPtUn->SetMarkerStyle(21); gPtUn->SetMarkerColor(kRed + 1);   gPtUn->SetLineColor(kRed + 1);   gPtUn->SetLineWidth(2);
    if (bbb1d_dNdPt) gPt1D->Draw("P SAME");
    gPt2D->Draw("P SAME");
    if (unf_dNdPt)   gPtUn->Draw("P SAME");

    TLegend *legPt = new TLegend(0.57, 0.70, 0.94, 0.88);
    legPt->SetBorderSize(0); legPt->SetFillStyle(0); legPt->SetTextSize(0.038);
    if (bbb1d_dNdPt) legPt->AddEntry(gPt1D, "1-D bin-by-bin (rc/mc)", "pe");
    legPt->AddEntry(gPt2D, "2-D bin-by-bin (rc/mc)", "pe");
    if (unf_dNdPt)   legPt->AddEntry(gPtUn, Form("1-D unfolding (Iter %d)",unf.Get<TParameter<int>>("nIter")->GetVal()), "pe");
    legPt->Draw();
    c->Print(outName+".pdf"); c->Print(outName+".png");
    TFile out(outName+".root","RECREATE");
    corrPt->Write(); dNdPt->Write(); delete c;
}
void bin_by_bin_2d(bool bestB=false)
{
    for(TString v: {"nominal","equal_pt2"}) {
        if(bestB) projectPt(v,false,true);
        else for(bool flat: {false,true}) projectPt(v,flat);
    }
}
