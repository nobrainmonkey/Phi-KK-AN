// Run from unfolding/ after all three spectra. Ratios use the joint fit
// as the common denominator. Errors are conditional on each fixed shape.
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TLine.h"
#include "TLegend.h"
#include "TStyle.h"
#include <stdexcept>

void compare_best_b()
{
    gStyle->SetOptStat(0);
    TFile out("compare_best_b.root","RECREATE");
    TCanvas canvas("compare_best_b","Intermediate pair pT",1360,960);
    const char *models[]={"combined","flat","best_b"};
    const int color[]={kBlack,kBlue+1,kRed+1}, marker[]={20,25,21};
    const double ymax=10000.; // Include the upper statistical bar of the scan minimum.
    for(int v=0;v<2;v++){
        TString folder=v?"equal_pt2/":"";
        TFile combined(folder+"unfolding.root"), flat(folder+"unfolding_flat_pt.root"), best(folder+"unfolding_best_b.root");
        TFile *files[]={&combined,&flat,&best};
        TFile scan("../"+folder+"b_pt_weight_scan_analysis_bins.root");
        auto value=best.Get<TParameter<double>>("best_b");
        if(!value || value->GetVal()!=scan.Get<TParameter<double>>("best_b")->GetVal())
            throw std::runtime_error("Outdated best_b response");
        auto dir=out.mkdir(v?"equal_pt2":"nominal");
        for(int m=0;m<3;m++){
            dir->mkdir(models[m])->cd();
            for(auto key:{"raw_pt","bbb_corrected_pt","bbb_dN_dpt","corrected_pt","dN_dpt","cov_pt","corr_pt","ratio_to_bbb_pt","nIter"})
                files[m]->Get(key)->Write(key);
            if(m==2) value->Write();
        }
        for(int row=0;row<2;row++){
            dir->cd();
            TString key=row?"dN_dpt":"bbb_dN_dpt";
            auto ref=combined.Get<TH1D>(key);
            int panel=2*row+v;
            double split=ref->GetBinLowEdge(2);
            double x=v*.5, y=(1-row)*.5;
            canvas.cd();
            auto top=new TPad(Form("top%d",panel),"",x,y+.16,x+.5,y+.5);
            auto bot=new TPad(Form("bottom%d",panel),"",x,y,x+.5,y+.16);
            for(auto pad:{top,bot}) {pad->SetLeftMargin(.16);pad->SetRightMargin(.04);pad->Draw();}
            top->SetBottomMargin(.02);bot->SetBottomMargin(.32);bot->SetTopMargin(.03);
            top->cd();
            auto frame=top->DrawFrame(.095,0,.305,ymax,Form("%s, split at %.4f GeV/c;;dN/dp_{T} [(GeV/c)^{-1}]",
                                      row?Form("Unfolded, iteration %d",combined.Get<TParameter<int>>("nIter")->GetVal()):"Bin-by-bin",split));
            frame->GetXaxis()->SetLabelSize(0);
            frame->GetYaxis()->SetTitleSize(.058); frame->GetYaxis()->SetLabelSize(.05);
            frame->GetYaxis()->SetTitleOffset(1.3);
            auto line=new TLine(split,0,split,ymax);line->SetLineStyle(3);line->SetLineColor(kGray+1);line->Draw();
            auto legend=new TLegend(.64,.58,.95,.88);
            legend->SetFillStyle(0);legend->SetBorderSize(0);legend->SetTextSize(.044);
            bot->cd();
            auto f=bot->DrawFrame(.095,.91,.305,1.20,";pair p_{T} [GeV/c];Ratio to combined");
            f->GetXaxis()->SetTitleSize(.115);f->GetXaxis()->SetLabelSize(.105);
            f->GetYaxis()->SetTitleSize(.09);f->GetYaxis()->SetTitleOffset(.73);
            f->GetYaxis()->SetLabelSize(.095);f->GetYaxis()->SetNdivisions(505);
            auto one=new TLine(.1,1.,.3,1.);one->SetLineStyle(2);one->SetLineColor(kGray+2);one->Draw();
            for(int m=0;m<3;m++){
                auto h=files[m]->Get<TH1D>(key);
                auto g=new TGraphErrors(2), ratio=new TGraphErrors(2);
                for(auto a:{g,ratio}) {
                    a->SetMarkerColor(color[m]);a->SetLineColor(color[m]);a->SetLineWidth(2);
                    a->SetMarkerStyle(marker[m]);a->SetMarkerSize(1.12);
                }
                for(int i=1;i<=2;i++){
                    if(h->GetBinCenter(i)!=ref->GetBinCenter(i)) throw std::runtime_error("Mismatched pair pT axes");
                    double xc=h->GetBinCenter(i), r=h->GetBinContent(i)/ref->GetBinContent(i);
                    g->SetPoint(i-1,xc+(m-1)*.005,h->GetBinContent(i));
                    g->SetPointError(i-1,0,h->GetBinError(i));
                    ratio->SetPoint(i-1,xc,r);ratio->SetPointError(i-1,h->GetBinWidth(i)*.5,0.);
                    if(m==2) printf("split %.6f %s bin %d best_b / combined %.6f\n",split,key.Data(),i,r);
                }
                top->cd();g->Draw("P SAME");
                legend->AddEntry(g,m==0?"Combined":m==1?"Flat p_{T}":Form("Scan b = %.2f",value->GetVal()),"pe");
                if(m) {
                    bot->cd();ratio->Draw("P SAME");
                    dir->GetDirectory(models[m])->cd();
                    ratio->Write(key+"_ratio_to_combined");
                } else delete ratio;
            }
            top->cd();legend->Draw();
        }
    }
    out.cd();canvas.Print("compare_best_b.pdf");canvas.Print("compare_best_b.png");canvas.Write();
}
