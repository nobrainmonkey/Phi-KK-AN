// From results/combined: root -l -b -q joint_fit_13.C
// Compare nominal exponential fits with identical statistical treatment.
// crossSectionPt2, combinedSpectrum, fitSpectrum and totalExponential are
// production code. The intermediate response and starting prior remain fixed.
#include "joint_fit.C"
#include "TGraphErrors.h"
#include "TLine.h"
#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

void joint_fit_13()
{
    const TString dir="output/joint_fit_13/";
    gSystem->mkdir(dir,true);
    int first[3],count[3];
    std::unique_ptr<TH1D> production(combinedSpectrum("nominal","nominal","nominal","data_13",first,count));
    auto &full=*production;
    const int gap=first[1]+1;
    // Zero statistical errors exclude the two intermediate bins from the reference.
    auto outer=std::unique_ptr<TH1D>(static_cast<TH1D*>(full.Clone("data_11")));
    for(int i=gap;i<=gap+1;i++){outer->SetBinContent(i,0);outer->SetBinError(i,0);}
    TGraphErrors points[3];
    for(int i=1;i<=13;i++){
        bool mid=i==gap || i==gap+1;
        auto &g=points[i<gap?0:mid?1:2];
        g.SetPoint(g.GetN(),full.GetBinCenter(i),full.GetBinContent(i));
        g.SetPointError(g.GetN()-1,0,full.GetBinError(i));
    }
    TFile rho("../coherent/output/nominal/pt_shape_rho/pt_shape_rho.root");
    std::ifstream frozen("reference_11pt/prior_parameters.txt");
    std::string keyName,entry;
    std::map<TString,double> coefficients;
    while(std::getline(frozen,entry)){
        std::istringstream row(entry);double val;
        if(row>>keyName>>val)coefficients[keyName.c_str()]=val;
    }
    auto value=[](TFile &f,TString key){
        auto p=f.Get<TParameter<double>>(key);
        if(!p) throw std::runtime_error("Missing "+key);
        return p->GetVal();
    };
    double c=value(rho,"rho_c"),s=value(rho,"rho_s");
    double start[]={250,6.38,0,0,1.2,3.4};
    double par[2][6],err[2][6],chi2[2],cov[2][4][4];
    int ndf[2];
    TGraph curves[2];
    TGraphErrors ratios[3];
    double averages[2][13];
    std::ofstream log((dir+"comparison.txt").Data());
    log<<std::setprecision(9)<<"# Woods-Saxon + exponential. Fixed a="<<skinDepth<<" fm, c="<<c<<", s="<<s<<" GeV/c. Bin averages, diagonal statistical errors only.\n";
    TFile out(dir+"comparison.root","RECREATE");
    const char *names[]={"A_coh","R","A_inc","slope"};
    int index[]={0,1,4,5};
    for(int k=0;k<2;k++){
        int n=11+2*k;
        int status=fitSpectrum(k?&full:outer.get(),0,c,s,start,par[k],err[k],chi2[k],ndf[k],cov[k]);
        if(status || ndf[k]!=n-4)throw std::runtime_error("Fit status or degrees of freedom");
        auto sub=out.mkdir(Form("fit_%d",n));sub->cd();
        log<<n<<" points, status "<<status<<", chi2/ndf = "<<chi2[k]<<"/"<<ndf[k]<<"\n";
        TMatrixDSym mat(4);
        for(int a=0;a<4;a++){
            int j=index[a];
            TString key=names[a];
            if(!k && std::abs(par[k][j]-coefficients.at(key+"_exponential"))>1e-5)
                throw std::runtime_error("11-point fit mismatch in "+key);
            log<<key<<" "<<par[k][j]<<" +- "<<err[k][j]<<"\n";
            TParameter<double>(key,par[k][j]).Write();TParameter<double>(key+"_err",err[k][j]).Write();
            for(int b=0;b<4;b++)mat(a,b)=cov[k][a][b];
        }
        mat.Write("covariance");
        TParameter<double>("chi2",chi2[k]).Write();TParameter<int>("ndf",ndf[k]).Write();
        TParameter<double>("rho_c",c).Write();TParameter<double>("rho_s",s).Write();
        TF1 model(Form("model_%d",n),totalExponential,tMin,.81,6);
        model.SetParameters(par[k]);
        for(int i=0;i<=1400;i++){
            double x=.00024*std::pow(.81/.00024,i/1400.);
            curves[k].SetPoint(i,x,model.Eval(x));
        }
        auto avg=full;
        avg.Reset();
        double chi=0;
        for(int j=1;j<=13;j++){
            double lo=full.GetBinLowEdge(j),hi=full.GetBinLowEdge(j+1);
            double m=model.Integral(lo,hi,1e-9)/(hi-lo);
            averages[k][j-1]=m;avg.SetBinContent(j,m);
            double pull=(full.GetBinContent(j)-m)/full.GetBinError(j);
            if(k || j<gap || j>gap+1)chi+=pull*pull;
        }
        if(std::abs(chi-chi2[k])>.001)throw std::runtime_error(Form("Integral check %.8f vs %.8f",chi,chi2[k]));
        avg.Write("bin_averages");
    }
    log<<"# 13 minus 11\n";
    for(int j:index)log<<(j==1?"R":j==5?"b":j==0?"A_coh":"A_inc")<<" "<<par[1][j]-par[0][j]<<" ("<<100*(par[1][j]/par[0][j]-1)<<"%)\n";
    log<<"# lo hi data stat avg11 avg13 residual11/stat residual13/stat\n";
    for(int i=1;i<=13;i++){
        double y=full.GetBinContent(i),e=full.GetBinError(i),a=averages[0][i-1],b=averages[1][i-1];
        log<<full.GetBinLowEdge(i)<<" "<<full.GetBinLowEdge(i+1)<<" "<<y<<" "<<e<<" "<<a<<" "<<b<<" "<<(y-a)/e<<" "<<(y-b)/e<<"\n";
    }
    out.cd();outer->Write();full.Write();
    TGraph step;
    for(int i=1;i<=13;i++){
        double norm=averages[1][i-1];
        auto &r=ratios[i<gap?0:i<=gap+1?1:2];
        r.SetPoint(r.GetN(),full.GetBinCenter(i),full.GetBinContent(i)/norm);
        r.SetPointError(r.GetN()-1,0,full.GetBinError(i)/norm);
        for(int j:{i,i+1})step.SetPoint(step.GetN(),std::max(.00024,full.GetBinLowEdge(j)),averages[0][i-1]/norm);
    }
    gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetEndErrorSize(4);
    TCanvas canvas("joint_comparison","",1120,975);
    canvas.SetCanvasSize(1120,975);
    TPad top("top","",0,.305,1,1),bottom("bottom","",0,0,1,.305);
    top.SetMargin(.132,.04,.012,.055);bottom.SetMargin(.132,.04,.32,.02);
    for(auto pad:{&top,&bottom}){pad->SetTicks(1,1);pad->SetLogx();pad->Draw();}
    top.cd();top.SetLogy();
    auto frame=top.DrawFrame(.00024,.042,1.,700.,";;d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]");
    frame->GetXaxis()->SetLabelSize(0);frame->GetYaxis()->SetLabelSize(.043);
    frame->GetYaxis()->SetTitleSize(.051);frame->GetYaxis()->SetTitleOffset(1.12);
    for(int k:{1,0}){
        curves[k].SetLineColor(k?kBlack:kOrange+7);curves[k].SetLineStyle(k?1:7);
        curves[k].SetLineWidth(3);curves[k].Draw("L SAME");
        curves[k].Write(k?"curve_13":"curve_11");
    }
    const char *sample[]={"Coherent","Intermediate","Incoherent"};
    const int colors[]={kBlue+1,kTeal+3,kRed+1},markers[]={20,33,21};
    TLegend leg(.165,.34,.47,.66);
    leg.SetTextFont(42);leg.SetTextSize(.037);leg.SetFillStyle(0);leg.SetBorderSize(0);
    for(int j=0;j<3;j++){
        for(auto g:{&points[j],&ratios[j]}){
            g->SetMarkerStyle(markers[j]);g->SetMarkerSize(j==1?2.65:1.55);
            g->SetLineColor(colors[j]);g->SetLineWidth(2);g->SetMarkerColor(colors[j]);
        }
        points[j].Draw("P SAME");leg.AddEntry(&points[j],sample[j],"pe");
        points[j].Write(Form("points_%s",sample[j]));ratios[j].Write(Form("ratio_%s",sample[j]));
    }
    leg.AddEntry(&curves[0],"11-point fit","l");leg.AddEntry(&curves[1],"13-point fit","l");leg.Draw();
    TLatex text;text.SetNDC();text.SetTextFont(42);text.SetTextSize(.038);
    text.DrawLatex(.535,.865,"#phi #rightarrow K^{+}K^{-}, Au+Au #sqrt{s_{NN}} = 200 GeV");
    text.SetTextSize(.031);text.DrawLatex(.535,.808,"Mutual neutron emission, |y| < 0.5");
    text.DrawLatex(.535,.755,"Woods-Saxon + exponential, statistical errors");
    text.SetTextSize(.033);
    for(int k=0;k<2;k++){
        text.SetTextColor(k?kBlack:kOrange+7);
        text.DrawLatex(.186,.232-.069*k,Form("%d points    R_{WS} = %.3f #pm %.3f fm     b = %.3f #pm %.3f (GeV/c)^{-2}",
            11+2*k,par[k][1],err[k][1],par[k][5],err[k][5]));
    }
    top.RedrawAxis();
    bottom.cd();
    auto rf=bottom.DrawFrame(.00024,.3,1.,2.12,";|t| #approx p_{T}^{2} [(GeV/c)^{2}];Data / fit (13)");
    rf->GetYaxis()->SetNdivisions(504);
    for(auto ax:{rf->GetXaxis(),rf->GetYaxis()}){
        ax->SetLabelSize(.088);ax->SetTitleSize(.099);
    }
    rf->GetYaxis()->SetTitleOffset(.51);rf->GetXaxis()->SetTitleOffset(1.23);
    TLine one(.00024,1,1.,1);one.SetLineWidth(2);one.Draw();
    step.SetLineColor(kOrange+7);step.SetLineStyle(7);step.SetLineWidth(3);
    step.Draw("L SAME");step.Write("bin_average_ratio_11_over_13");
    for(auto &g:ratios)g.Draw("P SAME");
    TLegend key(.158,.785,.551,.949);
    key.SetFillStyle(0);key.SetBorderSize(0);key.SetTextFont(42);key.SetTextSize(.073);
    key.AddEntry(&step,"11 / 13 fit bin averages","l");key.Draw();bottom.RedrawAxis();
    canvas.cd();canvas.Write();
    canvas.Print(dir+"comparison.pdf");canvas.Print(dir+"comparison.png");
}
