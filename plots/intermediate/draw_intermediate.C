// Run from plots/intermediate: root -l -b -q draw_intermediate.C
// ROOT panels for the two intermediate pT bins. The mass model and the note
// style come from the same helpers used for the other two samples. Check the
// mass refits against the saved yields before publishing the panels.
#include "../yields/yield_figures.C"
#include "../../results/intermediate/DiPion.h"
#include <iomanip>
#include <stdexcept>

namespace IntermediatePanels {
const TString nominal = "../../results/intermediate/output/nominal/";
const char *ptRange = "0.10 < p_{T} #leq 0.30 GeV/c";

template<class T> T *read(TFile &file, TString key)
{
    auto object = file.Get<T>(key);
    if (!object) throw std::runtime_error(TString(file.GetName()) + " missing " + key);
    return object;
}

void match(double value, double target, double tolerance, TString label)
{
    if (!(std::abs(value - target) <= tolerance))
        throw std::runtime_error(TString::Format("%s: %g vs %g", label.Data(), value, target));
}

void save(TCanvas *c, TFile &panels)
{
    c->RedrawAxis();
    c->Print(TString(c->GetName()) + ".pdf");
    panels.cd();
    c->Write();
    delete c;
}

void masses(TFile &panels, std::ofstream &numbers)
{
    TFile data(nominal+"yield_2d/yield_2d.root");
    TFile bins(nominal+"yield_1d/yield_1d.root");
    TH1D *all = read<TH1D>(data, "mass_all");
    TH1D *yields = read<TH1D>(bins, "yield_pt_fit");
    if (yields->GetNbinsX()!=2) throw std::runtime_error("Expected two pT bins");
    for (int i=1;i<=3;++i) match(yields->GetBinLowEdge(i),.1*i,1.e-9,"pT edge");
    const double savedR = read<TParameter<double>>(data, "R_nominal")->GetVal();
    binWidth = all->GetBinWidth(1);
    match(all->GetXaxis()->GetXmin(), fitMassMin, 1e-10, "M min");
    match(all->GetXaxis()->GetXmax(), fitMassMax, 1e-10, "M max");
    signalTemplate = nullptr;
    TF1 *inclusive = fitAllPairs(all, 0, "fit_all_intermediate");
    const double ratio = backgroundRatio(inclusive, 0);
    match(ratio, savedR, 1.e-5, "R");
    numbers<<"# R from fit, saved R\n"<<ratio<<" "<<savedR<<"\n";
    const char *name[] = {"mass_all", "mass_low", "mass_high"};
    numbers<<"# mass fit: panel, M, sigma [GeV/c^2], yield in window, chi2, ndf\n";
    for (int b=0; b<=2; ++b) {
        TH1D *hist = b ? read<TH1D>(bins, Form("mass_pt%d",b-1)) : all;
        match(hist->GetBinWidth(1), binWidth, 1.e-10, "mass bin width");
        TF1 total(TString("total_")+name[b], TotalExpPower, fitMassMin, fitMassMax, 7);
        total.SetParameters(inclusive->GetParameters());
        TString range = ptRange;
        if (b) {
            // Step 6 fits two normalizations at the inclusive shape.
            for (int p : {1, 2, 3, 5, 6}) total.FixParameter(p, inclusive->GetParameter(p));
            for (int p : {0, 4}) total.SetParameter(p, inclusive->GetParameter(p)*hist->Integral()/all->Integral());
            if (int(hist->Fit(&total,"WLSRQIN")) != 0) throw std::runtime_error("Mass bin fit failed");
            range = Form("%.2f < p_{T} #leq %.2f GeV/c", yields->GetBinLowEdge(b), yields->GetBinLowEdge(b+1));
        }
        TF1 *fit = b ? &total : inclusive;
        TF1 signal(TString("signal_")+name[b], Signal, fitMassMin, fitMassMax, 4);
        TF1 bg(TString("bg_")+name[b], BkgExpPower, fitMassMin, fitMassMax, 3);
        signal.SetParameters(fit->GetParameters());
        bg.SetParameters(fit->GetParameters()+4);
        double yield = signal.Integral(windowLow,windowHigh,1.e-6)/binWidth;
        if (b) match(yield,yields->GetBinContent(b),1.e-4,"step 6 yield");
        numbers<<name[b]<<" "<<fit->GetParameter(1)<<" "<<fit->GetParameter(2)<<" "<<yield
               <<" "<<fit->GetChisquare()<<" "<<fit->GetNDF()<<"\n";

        auto c = noteCanvas(name[b]);
        double top=0;
        for (int i=1;i<=hist->GetNbinsX();++i) top=std::max(top,hist->GetBinContent(i)+hist->GetBinError(i));
        top *= 1.54;
        noteFrame(c,fitMassMin,0,fitMassMax,top,"M_{KK} [GeV/c^{2}]",
                  Form("Weighted pairs / (%.2f MeV/c^{2})",1000*binWidth));
        noteFunction(fit,1); noteFunction(&signal,2,2); noteFunction(&bg,3,7);
        noteHist(hist,0,true);
        bg.Draw("SAME");signal.Draw("SAME");fit->Draw("SAME");
        hist->Draw("E1 X0 SAME");
        noteCutLine(windowLow,0,.62*top);noteCutLine(windowHigh,0,.62*top);
        noteLabel("Intermediate #phi #rightarrow K^{+}K^{-}",range,"|y| < 0.5");
        auto legend = noteLegend(.605,.72,.936,.925);
        legend->AddEntry(hist,"Weighted ULS pairs","pe");
        legend->AddEntry(fit,"Voigtian + q^{a} e^{#minus bq}","l");
        legend->AddEntry(&signal,"Signal","l");
        legend->AddEntry(&bg,"Background","l");
        legend->Draw();
        save(c, panels);
    }
}

void bbc(TFile &panels, std::ofstream &numbers)
{
    TFile file(nominal+"bbc_efficiency/bbc_efficiency.root");
    double yield[2];
    numbers<<"# BBC: panel, integral excluding remnant, chi2, ndf\n";
    for (int i=0;i<2;i++) {
        TString tag = i ? "BBC_veto_rejected" : "BBC_veto_post";
        auto data = read<TH1D>(file,tag+"_h");
        auto result = read<TFitResult>(file,tag+"_result");
        if (!result->IsValid()) throw std::runtime_error("Invalid BBC fit "+tag);
        TF1 total("full",SodingFull,.6,1.2,10), signal("signal",SodingSignal,.6,1.2,10);
        TF1 bg("remnant","[0]+[1]*x",.6,1.2);
        total.SetParameters(result->GetParams());
        signal.SetParameters(result->GetParams());
        bg.SetParameters(result->Parameter(8),result->Parameter(9));
        yield[i] = signal.Integral(.6,1.2);
        auto c = noteCanvas(i ? "bbc_fail" : "bbc_pass");
        numbers<<c->GetName()<<" "<<yield[i]<<" "<<result->Chi2()<<" "<<result->Ndf()<<"\n";
        // Scale the density by 10^-3. The three amplitudes appear squared.
        data->Scale(.001);
        for (int j : {2,3,4}) total.SetParameter(j,result->Parameter(j)/std::sqrt(1000.));
        for (int j : {8,9}) {
            total.SetParameter(j,result->Parameter(j)*.001);
            bg.SetParameter(j-8,total.GetParameter(j));
        }
        match(1000*(total.Integral(.6,1.2)-bg.Integral(.6,1.2)),yield[i],.005,"BBC display units");
        double top = i ? 8.3 : 128.;
        double low = i ? -2.3 : -4.;
        auto frame = noteFrame(c,.6,low,1.2,top,"M_{#pi#pi} [GeV/c^{2}]","dN/dM_{#pi#pi} [10^{3} (GeV/c^{2})^{-1}]");
        frame->GetYaxis()->SetTitleOffset(1.31);
        TLine baseline(.6,0,1.2,0);baseline.SetLineColor(noteColor(5));baseline.SetLineStyle(3);baseline.Draw();
        noteFunction(&total,1);noteFunction(&bg,2,2);
        noteHist(data,0,true);data->SetMarkerSize(.85);data->SetLineWidth(1);
        data->Draw("E1 X0 SAME");bg.Draw("SAME");total.Draw("SAME");
        noteLabel(i?"BBC veto, rejected":"BBC veto, accepted",ptRange,"|y| < 0.5");
        auto leg = noteLegend(.595,.766,.935,.925);
        leg->AddEntry(data,"ULS #minus LS","pe");
        leg->AddEntry(&total,"Modified S#ddot{o}ding fit","l");
        leg->AddEntry(&bg,"Remnant background","l");
        leg->Draw();
        save(c,panels);
    }
    match(yield[0]/(yield[0]+yield[1]),read<TParameter<double>>(file,"eps_bbc")->GetVal(),1.e-5,"BBC veto efficiency");
}

void prior(TFile &panels)
{
    TFile file(nominal+"pt_shape_combined/pt_shape_combined.root");
    auto c=noteCanvas("prior_pt");
    noteFrame(c,.1,0,.3,1.48,"Generated pair p_{T} [GeV/c]","(1/N) dN/dp_{T} [(GeV/c)^{-1}]");
    TGraph components[3];
    const char *name[]={"combined_pt","coherent_pt","incoherent_pt"};
    auto leg=noteLegend(.633,.75,.938,.925);
    const char *label[]={"Combined prior","Coherent part","Incoherent part"};
    for(int i=0;i<3;i++) {
        auto input=read<TGraph>(file,name[i]);
        // Display the measured interval on the common normalization of step 14.
        for(int j=0;j<=1000;j++){
            double x=.1+.2*j/1000.;
            components[i].SetPoint(j,x,input->Eval(x));
        }
        components[i].SetLineColor(noteColor(i+1));
        components[i].SetLineStyle(noteLineStyle(i));
        components[i].SetLineWidth(noteCurveWidth);
        components[i].Draw("L SAME");
        leg->AddEntry(&components[i],label[i],"l");
    }
    for(int i=0;i<=1000;i++)
        match(components[0].GetPointY(i),components[1].GetPointY(i)+components[2].GetPointY(i),1.e-9,"prior sum");
    noteLabel("Intermediate #phi, embedding","11-point reference fit","", "", .265,.915);
    leg->Draw();
    save(c,panels);
}

void response(TFile &panels,std::ofstream &numbers)
{
    TFile file(nominal+"response/response.root");
    auto matrix=read<TH2D>(file,"hResponseNorm");
    auto eff=read<TH1D>(file,"hEfficiency");
    if(matrix->GetNbinsX()!=2 || matrix->GetNbinsY()!=4) throw std::runtime_error("Check response axes");
    auto c=noteCanvas("response_pt",true);
    c->SetLogz(); c->SetLeftMargin(.205);c->SetRightMargin(.175);c->SetTopMargin(.084);
    TH2D display("response_display","",2,0,2,4,0,4);
    noteHist2D(&display);
    display.SetXTitle("Reconstructed pair p_{T} [GeV/c]");
    display.SetYTitle("Generated pair p_{T} [GeV/c]");
    display.SetZTitle("Response [%]");
    display.GetYaxis()->SetTitleOffset(2.10);
    display.GetZaxis()->SetTitleOffset(1.14);
    display.GetXaxis()->SetLabelSize(.046);display.GetYaxis()->SetLabelSize(.046);
    for(int i=1;i<=2;i++)display.GetXaxis()->SetBinLabel(i,Form("%.2f #minus %.2f",matrix->GetXaxis()->GetBinLowEdge(i),matrix->GetXaxis()->GetBinUpEdge(i)));
    numbers<<"# MC response: truth edges, reco low, reco high, selection efficiency (fractions)\n";
    for(int j=1;j<=4;j++) {
        double low=eff->GetBinLowEdge(j),high=eff->GetBinLowEdge(j+1);
        display.GetYaxis()->SetBinLabel(j,Form("%.2f #minus %.2f",low,high));
        double sum=0;
        numbers<<low<<" "<<high;
        for(int i=1;i<=2;i++){
            double x=matrix->GetBinContent(i,j);
            display.SetBinContent(i,j,100*x);
            sum+=x;numbers<<" "<<x;
        }
        match(sum,eff->GetBinContent(j),1e-10,"selection efficiency");
        numbers<<" "<<sum<<"\n";
    }
    display.SetMinimum(1.e-5);display.SetMaximum(10.);display.Draw("COLZ");
    TLatex val;val.SetTextAlign(22);val.SetTextFont(42);val.SetTextSize(.047);
    for(int i=1;i<=2;i++)for(int j=1;j<=4;j++){
        double x=display.GetBinContent(i,j);
        val.SetTextColor(x<.001?kWhite:kBlack);
        val.DrawLatex(i-.5,j-.5,x<.0001?Form("%.2f #times 10^{#minus5}",x*1.e5):Form("%.3g",x));
    }
    noteText(.205,.98,"Intermediate #phi #rightarrow K^{+}K^{-}",13);
    noteText(.825,.98,"Combined prior",33);
    save(c,panels);
}

void comparison(bool unfolding,TFile &panels,std::ofstream &numbers)
{
    TFile file(nominal+"unfolding/unfolding.root");
    TFile reco(nominal+"mc_efficiency/mc_efficiency.root"),truth(nominal+"response/response.root");
    if (read<TParameter<int>>(file,"nIter")->GetVal()!=1 || TString(read<TNamed>(file,"ptShape")->GetTitle())!="Combined")
        throw std::runtime_error("Check nominal correction");
    TH1D *first=unfolding?read<TH1D>(file,"dN_dpt_sideband"):read<TH1D>(truth,"hEfficiency");
    TH1D *second=unfolding?read<TH1D>(file,"bbb_dN_dpt_sideband"):read<TH1D>(reco,"eff_pt");
    auto c=noteCanvas(unfolding?"unfolding_pt":"efficiency_pt");
    noteFrame(c,.1,0,.3,unfolding?14.:6.6,"Pair p_{T} [GeV/c]",
              unfolding?"dN/dp_{T} [10^{3} (GeV/c)^{-1}]":"Efficiency [%]");
    auto leg=noteLegend(.564,.81,.934,.925);
    TGraphErrors series[2];
    numbers<<"# "<<c->GetName()<<": pT, value, statistical error\n";
    for(int k=0;k<2;k++){
        auto h=k?second:first;
        double scale=unfolding?1.:100.;
        for(int i=0;i<2;i++){
            int bin=i+1+(!unfolding && k==0);
            double x=h->GetBinCenter(bin),y=scale*h->GetBinContent(bin),e=scale*h->GetBinError(bin);
            match(x,.15+.10*i,1.e-8,"pT bin centre");
            numbers<<x<<" "<<y<<" "<<e<<"\n";
            double units = unfolding ? 1000. : 1.;
            series[k].SetPoint(i,x+(k?.003:-.003),y/units);
            series[k].SetPointError(i,0,e/units);
        }
        noteGraph(&series[k],k);
        if(k) {series[k].SetMarkerStyle(25);series[k].SetMarkerColor(noteColor(2));series[k].SetLineColor(noteColor(2));}
        series[k].Draw("P SAME");
        leg->AddEntry(&series[k],unfolding?(k?"Bin by bin":"Unfolded, 1 iteration"):(k?"Reco / generated":"Selected / generated"),"pe");
    }
    noteLabel("Intermediate #phi, |y| < 0.5",unfolding?"Sideband yield":"Embedding");
    leg->Draw();
    save(c,panels);
}
}

void draw_intermediate()
{
    using namespace IntermediatePanels;
    setNoteStyle();
    ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(10000000);
    ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(10000000);
    TFile panels("intermediate.root","RECREATE");
    std::ofstream numbers("intermediate_numbers.txt");
    numbers<<std::setprecision(10);
    masses(panels,numbers);
    bbc(panels,numbers);
    prior(panels);
    response(panels,numbers);
    comparison(false,panels,numbers);
    comparison(true,panels,numbers);
}
