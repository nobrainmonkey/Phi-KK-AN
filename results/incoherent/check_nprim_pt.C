// From results/incoherent: root -l -b -q check_nprim_pt.C
// Step 09 check only. Same cuts and step 11 event weights, split by reconstructed pT.
// Keep the coherent rho data efficiency common. High-pT rho includes extra in-time
// activity and is shown as a control only. Do not apply its loss to the phi.
#include "TFile.h"
#include "TParameter.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TSystem.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TLine.h"
#include "TLegend.h"
#include "TPad.h"
#include "TLatex.h"
#include "TStyle.h"
#include <fstream>
#include <stdexcept>
#include "cuts.h"
#include "inputs.h"

namespace NprimPt {
struct Counts {
    double pass=0,fail=0;
    void add(bool ok){ if(ok) ++pass; else ++fail; }
    double total() const { return pass+fail; }
    double eff() const { return pass/total(); }
};
double par(TFile &f,TString key){return f.Get<TParameter<double>>(key)->GetVal();}
}
void check_nprim_pt(){
    using namespace NprimPt;
    setCuts("nominal");
    const TString dir="output/nprim_pt_check/";
    const TString base="output/nominal/";
    TFile nominal(base+"nprim_factor/nprim_factor.root");
    TFile xs(base+"cross_section/cross_section.root");
    auto spectrum=xs.Get<TH1D>("dsigma_dpt2");
    const double f0=par(nominal,"f_nprim"),data=1-par(nominal,"loss_data"),mc0=1-par(nominal,"loss_embedding");
    if(!spectrum || spectrum->GetNbinsX()!=nPtBins || std::abs(data/mc0-f0)>1e-12)
        throw std::runtime_error("Check nominal input");
    TH1D denominator("mc_total",";Reconstructed pair p_{T} [GeV/c];Weighted pairs",nPtBins,ptEdges);
    TH1D passed("mc_pass",";Reconstructed pair p_{T} [GeV/c];Weighted pairs",nPtBins,ptEdges);
    denominator.Sumw2();
    passed.Sumw2();
    TFile weights(base+"mc_event_weights/mc_event_weights.root");
    auto runMap=weights.Get<TH2D>("w_run_zdc");
    auto zMap=weights.Get<TH1D>("w_vz");
    if (!runMap || !zMap) throw std::runtime_error("Missing step 11 weights");
    TFile mcFile(minitreeFile);
    TTreeReader r("mc",&mcFile);
    using I=TTreeReaderValue<Int_t>;
    using F=TTreeReaderValue<Float_t>;
    I run(r,"run");
    F rate(r,"zdc_rate"),genZ(r,"mc_vz");
    I sample(r,"sample"),east(r,"bbc_east"),west(r,"bbc_west"),both(r,"rc_both"),same(r,"rc_same_vertex");
    I qp(r,"rc_kp_charge"),qm(r,"rc_km_charge"),hp(r,"rc_kp_nhits_fit"),hm(r,"rc_km_nhits_fit");
    I vtx(r,"rc_kp_vtx_nprim"),sum(r,"n_prim_sum"),nv(r,"n_prim_vertices"),stored(r,"n_stored_vertices");
    F x(r,"rc_kp_vx"),y(r,"rc_kp_vy"),z(r,"rc_kp_vz"),pt(r,"rc_pt"),rap(r,"rc_y");
    while(r.Next()){
        if(*sample!=mcSample || !passBbcVeto(*east,*west) || *both!=1 || *same!=1 || *qp * *qm>=0) continue;
        if(*hp<cutNHitsMin+1 || *hm<cutNHitsMin+1 || *vtx!=2) continue;
        if(std::abs(*z-cutVzCentre)>cutVzHalfWidth || std::hypot(*x,*y)>cutVrMax) continue;
        if(std::abs(*rap)>=cutPairYMax || *pt<=cutPairPtMin || *pt>=cutPairPtMax) continue;
        if (*run==-999) continue;
        double w=runMap->GetBinContent(runMap->FindBin(*run,*rate))*zMap->Interpolate(*genZ);
        if (w==0) continue;
        denominator.Fill(*pt,w);
        if(*sum==2 && *nv==*stored) passed.Fill(*pt,w);
    }
    if(denominator.Integral()<=0 || std::abs(passed.Integral()/denominator.Integral()-mc0)>1e-9)
        throw std::runtime_error("Embedding counts do not reproduce Step 09");
    Counts rho[2][nPtBins+1]; // column zero = nominal coherent rho
    TFile control(inputRhoAllVertices);
    for(int sign=0;sign<2;sign++){
        TString p=sign?"ls_":"uls_";
        TTreeReader t(p+"data",&control);
        using D=TTreeReaderValue<Double_t>;
        using U=TTreeReaderValue<UShort_t>;
        D pt(t,p+"phi_pt"),mass(t,p+"phi_mass"),rap(t,p+"phi_rapidity");
        D x(t,p+"phi_vx"),y(t,p+"phi_vy"),z(t,p+"phi_vz");
        D a(t,p+"kaon1_nsigma_pion"),b(t,p+"kaon2_nsigma_pion");
        U east(t,p+"pair_BBC_Veto_East"),west(t,p+"pair_BBC_Veto_West"),h1(t,p+"kaon1_nhits"),h2(t,p+"kaon2_nhits");
        I tof(t,p+"pair_n_tof_matched");
        TTreeReaderValue<UInt_t> n(t,p+"pair_event_n_primary_tracks");
        while(t.Next()){
            if(!passBbcVeto(*east,*west) || std::hypot(*x,*y)>cutVrMax || std::abs(*z-cutVzCentre)>cutVzHalfWidth) continue;
            if(*h1<cutNHitsMin || *h2<cutNHitsMin || std::abs(*a)>=3 || std::abs(*b)>=3 || *tof<1) continue;
            if(*mass<=.6 || *mass>=.95 || std::abs(*rap)>=1.) continue;
            if(*pt<=.1) rho[sign][0].add(*n==2);
            else if(*pt>cutPairPtMin && *pt<cutPairPtMax) rho[sign][denominator.FindFixBin(*pt)].add(*n==2);
        }
    }
    auto sub=[&](int i){return Counts{rho[0][i].pass-rho[1][i].pass,rho[0][i].fail-rho[1][i].fail};};
    if(sub(0).total()<=0 || std::abs(sub(0).eff()-data)>1e-12) throw std::runtime_error("Check rho counts");
    printf("MC %.0f/%.0f, data %.0f/%.0f, nominal f=%.8f\n",passed.Integral(),denominator.Integral(),sub(0).pass,sub(0).total(),f0);
    gSystem->mkdir(dir,true);
    TFile output(dir+"nprim_pt.root","RECREATE");
    std::ofstream log((dir+"nprim_pt.txt").Data());
    log<<"# Common coherent rho efficiency "<<data<<"   integrated f "<<f0<<"\n"
       <<"# Low High sumWpass sumWtotal MCeff MCstat f f_MCstat dsigma_dpt2 shift_pct shift_MCstat_pct rhoULSpass rhoULSfail rhoLSpass rhoLSfail rhoHighEff rhoHighStat\n";
    log.precision(10);
    TH1D eff("eff_mc",";Reconstructed pair p_{T} [GeV/c];MC efficiency",nPtBins,ptEdges);
    eff.Divide(&passed,&denominator,1,1,"B");
    TH1D factor("f_nprim",";Reconstructed pair p_{T} [GeV/c];f_{Nprim} (MC stat.)",nPtBins,ptEdges);
    TH1D shift("shift_pct",";Reconstructed pair p_{T} [GeV/c];Cross section change [%]",nPtBins,ptEdges);
    TH1D high("rho_high_pt",";Reconstructed pair p_{T} [GeV/c];High-p_{T} #rho efficiency",nPtBins,ptEdges);
    auto varied=(TH1D*)spectrum->Clone("dsigma_dpt2_nprim_pt");
    TGraphErrors points;
    points.SetName("shift_vs_pt2");
    for(int i=1;i<=nPtBins;i++){
        const double e=eff.GetBinContent(i),se=eff.GetBinError(i),f=data/e,scale=f0/f;
        if(!(e>0 && sub(i).total()>0) || std::abs(spectrum->GetBinLowEdge(i)-ptEdges[i-1]*ptEdges[i-1])>1e-9)
            throw std::runtime_error("Check binning or selection");
        factor.SetBinContent(i,f);factor.SetBinError(i,f*se/e);
        // Ratio of new to nominal cross sections = e_i / e_all. Same rho numerator cancels.
        // The integrated MC efficiency contains the events of bin i.
        double variance=0;
        for(int j=1;j<=nPtBins;j++){
            double w=denominator.GetBinContent(j)/denominator.Integral();
            variance+=std::pow(((j==i?1.:0.)-scale*w)*eff.GetBinError(j)/mc0,2);
        }
        shift.SetBinContent(i,100*(scale-1));shift.SetBinError(i,100*std::sqrt(variance));
        points.SetPoint(i-1,spectrum->GetBinCenter(i),100*(scale-1));
        points.SetPointError(i-1,0,shift.GetBinError(i));
        varied->SetBinContent(i,scale*spectrum->GetBinContent(i));
        varied->SetBinError(i,scale*spectrum->GetBinError(i));
        auto u=rho[0][i],l=rho[1][i];
        double h=sub(i).eff();
        high.SetBinContent(i,h);
        high.SetBinError(i,std::sqrt((1-h)*(1-h)*(u.pass+l.pass)+h*h*(u.fail+l.fail))/sub(i).total());
        log<<ptEdges[i-1]<<" "<<ptEdges[i]<<" "<<passed.GetBinContent(i)<<" "<<denominator.GetBinContent(i)<<" "
           <<e<<" "<<se<<" "<<f<<" "<<f*se/e<<" "<<varied->GetBinContent(i)<<" "<<shift.GetBinContent(i)<<" "
           <<shift.GetBinError(i)<<" "<<u.pass<<" "<<u.fail<<" "<<l.pass<<" "<<l.fail<<" "<<h<<" "<<high.GetBinError(i)<<"\n";
    }
    printf("Integrated %.9f -> %.9f mb\n",spectrum->Integral("width"),varied->Integral("width"));
    passed.Write();denominator.Write();eff.Write();high.Write();factor.Write();shift.Write();
    spectrum->Write("dsigma_dpt2_nominal");varied->Write();points.Write();
    TParameter<double>("f_integrated",f0).Write();
    TParameter<double>("rho_eff_common",data).Write();
    gStyle->SetOptStat(0);
    TCanvas c("nprim_pt","",950,825);
    c.SetCanvasSize(950,825);
    TPad upper("upper","",0,.37,1,1),lower("lower","",0,0,1,.37);
    upper.SetMargin(.14,.04,.015,.05);lower.SetMargin(.14,.04,.28,.015);
    upper.SetTicks(1,1);lower.SetTicks(1,1);upper.SetLogy();
    upper.Draw();lower.Draw();upper.cd();
    double xmin=ptEdges[0]*ptEdges[0],xmax=ptEdges[nPtBins]*ptEdges[nPtBins];
    auto top=upper.DrawFrame(xmin,.075,xmax,1.3,";;d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]");
    top->GetXaxis()->SetLabelSize(0);
    top->GetYaxis()->SetMoreLogLabels();top->GetYaxis()->SetNoExponent();
    top->GetYaxis()->SetTitleSize(.052);top->GetYaxis()->SetTitleOffset(1.13);
    top->GetYaxis()->SetLabelSize(.044);
    spectrum->SetMarkerStyle(25);spectrum->SetMarkerSize(2.2);
    spectrum->SetMarkerColor(kBlack);spectrum->SetLineColor(kBlack);
    varied->SetMarkerStyle(20);varied->SetMarkerSize(1.3);
    varied->SetLineColor(kRed+1);varied->SetMarkerColor(kRed+1);
    spectrum->Draw("E1 X0 SAME");varied->Draw("E1 X0 SAME");
    TLatex label;label.SetNDC();label.SetTextFont(42);label.SetTextSize(.05);
    label.DrawLatex(.49,.84,"Incoherent #phi #rightarrow K^{+}K^{-}, |y| < 0.5");
    TLegend legend(.48,.61,.92,.80);
    legend.SetFillStyle(0);legend.SetBorderSize(0);legend.SetTextFont(42);legend.SetTextSize(.043);
    legend.AddEntry(spectrum,Form("Integrated f_{Nprim} = %.5f",f0),"p");
    legend.AddEntry(varied,"Bin-dependent f_{Nprim}","p");
    legend.Draw();
    label.SetTextSize(.037);label.DrawLatex(.565,.54,"Common coherent #rho^{0} data efficiency");
    lower.cd();
    auto bot=lower.DrawFrame(xmin,-.20,xmax,.50,";|t| #approx p_{T}^{2} [(GeV/c)^{2}];#Delta#sigma / #sigma [%]");
    bot->GetYaxis()->SetNdivisions(506);
    for(auto ax:{bot->GetXaxis(),bot->GetYaxis()}){
        ax->SetTitleSize(.084);ax->SetLabelSize(.073);
    }
    bot->GetYaxis()->SetTitleOffset(.69);bot->GetXaxis()->SetTitleOffset(1.18);
    TLine zero(xmin,0,xmax,0);zero.SetLineStyle(2);zero.SetLineColor(kGray+2);zero.Draw();
    points.SetMarkerStyle(20);points.SetMarkerSize(1.35);points.SetLineWidth(2);
    points.SetLineColor(kRed+1);points.SetMarkerColor(kRed+1);points.Draw("P SAME");
    label.SetTextSize(.061);label.DrawLatex(.49,.80,"Embedding statistical errors only");
    c.cd();c.Print(dir+"nprim_pt.png");c.Print(dir+"nprim_pt.pdf");c.Write();
}
