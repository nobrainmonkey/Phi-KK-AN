// Run from results/intermediate after the variations: root -l -b -q systematics.C
// Inclusive phi in the two pT bins. Use the same differential treatment as the
// other samples (../PtSystematics.h) without a rapidity projection or overlap.
// The Barlow diagnostic uses the quadrature of bin errors. Step 19 gives the
// integrated statistical error including the covariance from the shared R.
// systematics.txt, pt_summary.tsv and the ROOT sources follow the common format.
// variation_shifts.txt retains the signed changes and step 05 bootstrap counts.
#include "CombinedPt.h"
#include "../PtSystematics.h"
#include "../CrossSectionScale.h"
#include "TGraphAsymmErrors.h"
#include "TLegend.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TText.h"
#include "TStyle.h"
#include "TLatex.h"
#include <fstream>
#include <sstream>
#include <map>
#include <set>
#include <vector>

namespace IntermediateSyst {
// The order in the output tables and source plot follows the main samples.
// Treatment 0 = Barlow, 1 = full difference, 2 = fixed or measured, 3 = map
// statistics and closure, 4 = no separate uncertainty. Methods and priors
// marked "check" in variations.txt never enter an assigned envelope.
const char *sourceTag[]={
    "nprim_cut","vertex_r","vertex_z","nhits","chi2_kk","chi2_pipi","bbc_veto",
    "mass_window","signal_shape","fit_range","yield_method","correction_method",
    "background_shape","pileup_weight","generated_pt_shape","eps_bbc","eps_vz",
    "branching_ratio","pileup_window","mass_binning","iterations"};
constexpr int nSources=sizeof(sourceTag)/sizeof(sourceTag[0]);
const char *sourceName[nSources]={
    "N_prim cut","vertex r","vertex z","nhits","chi2_KK","chi2_pipi","BBC veto",
    "mass window","signal shape","fit range","yield method","correction method",
    "background shape","pileup weight","generated pT shape","eps_BBC","eps_Vz",
    "branching ratio","pileup window","mass binning","iterations"};
const char *reason[nSources]={
    "Common normalization from the incoherent phi cut test for the loss to random tracks on other vertices.",
    "Integrated vr3 passes the cut test.",
    "Integrated vz35 and vz100 pass the cut test.",
    "Test nhits15 and nhits25 for the integral and separately in each pT bin.",
    "Test chi2kk8 and chi2kk15 with the corresponding PID map and pair weights.",
    "Test chi2pipi10 and chi2pipi20 with the corresponding PID map and pair weights.",
    "Veto checks use matching efficiencies. The uncertainty of eps_BBC enters separately.",
    "Larger shift of mass_narrow and mass_wide. Pairs move between window and sideband.",
    "Embedding mass template in the signal fit.",
    "Use the 1.15 GeV endpoint. The 1.10 GeV fit is a stability check with a short sideband.",
    "Bin fits in place of the common sideband subtraction with the same correction.",
    "Compare one iteration of unfolding with the 1-D bin-by-bin correction.",
    "The step 05 bootstrap uncertainty of the common sideband ratio enters the statistical error.",
    "Step 20 map statistics and method closure in quadrature.",
    "Matched dipole response and prior from the frozen 11-point fit. Flat and scan minimum are checks.",
    "Relative uncertainty of the step 08 rho measurement for the nominal both-sides veto.",
    "Relative uncertainty of the step 07 luminous-region fit.",
    "Branching fraction 0.491 +- 0.005.",
    "Matching window checks only. Step 20 supplies the pileup uncertainty.",
    "Mass histogram binning checks only.",
    "Two to four iterations are stability checks."};

struct Result {
    TString name, source, test, method;
    TString fitNote;
    int bootstrapTrials=0, bootstrapFailed=0;
    TH1D *pt = nullptr, *pt2 = nullptr;
    double sigma = 0, stat = 0, diagonal = 0;
};

void check(bool ok, TString what) {
    if (!ok) throw std::runtime_error(what.Data());
}
double parameter(TDirectory &d, TString name) {
    auto p = d.Get<TParameter<double>>(name);
    check(p && std::isfinite(p->GetVal()), TString(d.GetPath()) + " missing or invalid " + name);
    return p->GetVal();
}
Result readResult(TString name, TString source, TString test) {
    // @yield and @correction change one method on exactly the same data.
    TString run = name.BeginsWith("@") ? "nominal" : name;
    TString base = "output/" + run + "/";
    check(gSystem->AccessPathName(base+".incomplete"), "Unfinished variation " + run);
    setCuts(run);
    TFile f(base+"cross_section/cross_section.root", "READ");
    check(!f.IsZombie(), "Missing cross section for " + run);
    auto ym = f.Get<TParameter<int>>("yield_method");
    auto cm = f.Get<TParameter<int>>("correction_method");
    check(ym && cm && ym->GetVal()==yieldMethod && cm->GetVal()==correctionMethod, "Stale methods for " + run);
    if (name == "@yield") yieldMethod = 1-yieldMethod;
    if (name == "@correction") correctionMethod = 1-correctionMethod;
    TString method = TString(yieldMethod ? "binfit_" : "sideband_") + (correctionMethod ? "unfolding" : "binbybin");
    auto shape = f.Get<TNamed>("ptShape");
    auto it = f.Get<TParameter<int>>("nIter");
    // Check the matched response and prior recorded by step 18.
    TFile u(base+"unfolding/unfolding.root","READ");
    TDirectory *dir = priorIndex ? u.GetDirectory(PhiPt::folder[priorIndex]) : &u;
    check(dir && !u.IsZombie(), "Missing unfolded results for " + run);
    if (!shape) shape = dir->Get<TNamed>("ptShape");
    if (!it) it = dir->Get<TParameter<int>>("nIter");
    check(shape && TString(shape->GetTitle())==PhiPt::label(priorIndex) && it && it->GetVal()==unfoldIterations,
          "Mismatched MC shape or iteration for " + run);
    Result r{name,source,test,method};
    // Check the model selected for the sideband ratio. Prior and iteration checks use nominal data.
    TString massRun = priorIndex || useDipole || unfoldIterations!=1 ? TString("nominal") : run;
    std::ifstream fitLog(("output/"+massRun+"/yield_2d/yield_2d.txt").Data());
    const char *models[] = {"exppower","sqrtlinear","power","linear"};
    std::string fitLine;
    bool found=false;
    while (std::getline(fitLog,fitLine)) {
        if (std::sscanf(fitLine.c_str(),"bootstrap of R: %d resamples, %d fits failed",
                        &r.bootstrapTrials,&r.bootstrapFailed)==2) break;
        std::istringstream fields(fitLine);
        std::string model, word;
        int status;
        if (!(fields>>model>>word>>status) || model!=models[backgroundShape] || word!="status") continue;
        found=true;
        if (status) r.fitNote=Form("step 05 fit status %d ",status);
        if (!useSignalTemplate && (fitLine.find("sigma = 0.50 MeV")!=std::string::npos ||
                                   fitLine.find("sigma = 20.00 MeV")!=std::string::npos))
            r.fitNote+="resolution at or near bound";
    }
    check(found && r.bootstrapTrials>r.bootstrapFailed && r.bootstrapFailed>=0,
          "Missing or invalid step 05 fit summary for "+name);
    r.pt = f.Get<TH1D>("dsigma_dpt_"+method);
    r.pt2 = f.Get<TH1D>("dsigma_dpt2_"+method);
    r.sigma = parameter(f,"sigma_from_pt_"+method);
    r.stat = parameter(f,"sigma_from_pt_"+method+"_err");
    check(r.pt && r.pt2 && r.sigma>0 && r.stat>0, "Invalid spectra for "+name);
    for (int axis=0; axis<2; axis++) {
        auto h = axis ? r.pt2 : r.pt;
        h->SetDirectory(nullptr);
        auto cov = f.Get<TH2D>(TString(axis?"cov_dsigma_dpt2_":"cov_dsigma_dpt_")+method);
        check(cov && h->GetNbinsX()==nPtBins && cov->GetNbinsX()==nPtBins && cov->GetNbinsY()==nPtBins,
              "Invalid binning for "+name);
        double var=0;
        for (int i=1; i<=nPtBins; i++) {
            double w=h->GetBinWidth(i);
            double low=axis?ptEdges[i-1]*ptEdges[i-1]:ptEdges[i-1];
            double high=axis?ptEdges[i]*ptEdges[i]:ptEdges[i];
            check(std::abs(h->GetBinLowEdge(i)-low)<1e-12 && std::abs(h->GetBinLowEdge(i+1)-high)<1e-12,
                  "Stale bin edges in "+name);
            if (!axis) r.diagonal += std::pow(h->GetBinError(i)*w,2);
            check(std::abs(cov->GetBinContent(i,i)-std::pow(h->GetBinError(i),2))<1e-9 &&
                  std::abs(r.pt->GetBinWidth(i)*r.pt->GetBinContent(i)-r.pt2->GetBinWidth(i)*r.pt2->GetBinContent(i))<1e-10,
                  "Mismatch between projections or errors for "+name);
            for(int j=1;j<=nPtBins;j++) var+=w*h->GetBinWidth(j)*cov->GetBinContent(i,j);
        }
        check(std::abs(h->Integral("width")-r.sigma)<1e-10 && std::abs(var-r.stat*r.stat)<1e-10,
              "Inconsistent cross section or covariance for "+name);
    }
    return r;
}
}

void systematics(TString folder="systematics") {
    using namespace IntermediateSyst;
    static_assert(nPtBins==2,"The review table expects two pT bins");
    std::ifstream input("variations.txt");
    check(input.good(),"Cannot open variations.txt");
    Result nom=readResult("nominal","nominal","reference");
    std::vector<Result> variations;
    std::set<std::string> seen;
    std::string line;
    while(std::getline(input,line)){
        std::istringstream row(line);
        std::string v,src,test,extra;
        if(!(row>>v) || v[0]=='#') continue;
        check((row>>src>>test) && !(row>>extra) && seen.insert(v).second &&
              (test=="cut" || test=="full" || test=="model" || test=="check"), "Bad variation: "+TString(line));
        Result r=readResult(v.c_str(),src.c_str(),test.c_str());
        for (int i=1;i<=nPtBins+1;i++)
            check(r.pt->GetBinLowEdge(i)==nom.pt->GetBinLowEdge(i),"Different pT binning for "+r.name);
        variations.push_back(r);
    }
    check(!variations.empty(),"No variations");
    std::map<TString,std::vector<int>> groups;
    for(int k=0;k<nSources;k++) groups[sourceTag[k]]={};
    for(int k=0;k<(int)variations.size();k++){
        const auto &r=variations[k];
        check(groups.count(r.source),"Unknown source in variations.txt: "+r.source);
        groups.at(r.source).push_back(k);
    }
    TString outDir=outputDir(folder,"sources");
    TString base="output/"+folder+"/";
    TFile out(base+"systematics.root","RECREATE");
    check(!out.IsZombie(),"Cannot create systematics.root");
    FILE *text=fopen(base+"variation_shifts.txt","w");
    check(text!=nullptr,"Cannot write variation_shifts.txt");
    fprintf(text,"# Intermediate phi. Signed shifts and fit checks. See systematics.txt for assigned uncertainties.\n");
    fprintf(text,"# Nominal %.6f +- %.6f mb (statistical, full covariance). Barlow uses diagonal errors as in the main samples.\n",nom.sigma,nom.stat);
    fprintf(text,"# Signed changes relative to nominal. Low and high refer to (0.10,0.20] and (0.20,0.30] GeV/c.\n");
    fprintf(text,"# R_bootstrap gives accepted/attempted step 05 fits. MC checks reuse nominal R. The bin-fit yield does not use R.\n");
    fprintf(text,"%-20s %-20s %12s %10s %10s %10s %10s %10s %10s %8s %s\n","source","variation","R_bootstrap","sigma_mb","stat_mb","Delta","low","high","sigma_D","ratio","test");
    nom.pt->Write("dsigma_dpt");nom.pt2->Write("dsigma_dpt2");
    TParameter<double>("sigma",nom.sigma).Write();
    TParameter<double>("sigma_stat",nom.stat).Write();
    int n=variations.size();
    TH2D shifts("relative_shifts","; ;Variation",3,0,3,n,0,n);
    shifts.GetXaxis()->SetBinLabel(1,"Integrated");
    shifts.GetXaxis()->SetBinLabel(2,"Low p_{T}");
    shifts.GetXaxis()->SetBinLabel(3,"High p_{T}");
    for (int k=0;k<n;k++) {
        const auto &r=variations[k];
        double d[3]={r.sigma/nom.sigma-1,0,0};
        for (int b=1;b<=2;b++) d[b]=r.pt->GetBinContent(b)/nom.pt->GetBinContent(b)-1;
        shifts.GetYaxis()->SetBinLabel(n-k,r.name);
        for(int j=0;j<3;j++) shifts.SetBinContent(j+1,n-k,d[j]);
        TString bootstrap=Form("%d/%d",r.bootstrapTrials-r.bootstrapFailed,r.bootstrapTrials);
        if (r.name=="@yield") bootstrap="--";
        fprintf(text,"%-20s %-20s %12s %10.6f %10.6f %+9.2f%% %+9.2f%% %+9.2f%%",r.source.Data(),r.name.Data(),bootstrap.Data(),r.sigma,r.stat,100*d[0],100*d[1],100*d[2]);
        if(r.test=="cut"){
            double sd=std::sqrt(std::abs(r.diagonal-nom.diagonal))/nom.sigma;
            if(sd<1e-10) fprintf(text," %10s %8s %s\n","0","--",std::abs(d[0])<1e-10?"unchanged":"REVIEW");
            else {
                double ratio=std::abs(d[0])/sd;
                fprintf(text," %9.2f%% %8.2f %s\n",100*sd,ratio,ratio<=1?"pass":ratio>2?"FAIL":"GREY");
            }
        } else fprintf(text," %10s %8s %s\n","--","--",r.test.Data());
    }
    shifts.Write();
    for (const auto &r:variations)
        if (r.fitNote.Length()) fprintf(text,"# Review %s: %s\n",r.name.Data(),r.fitNote.Data());
    fclose(text);
    TFile pile("output/nominal/pileup_uncertainty/pileup_uncertainty.root");
    TFile bbc("output/nominal/bbc_efficiency/bbc_efficiency.root");
    TFile vz("output/nominal/vz_efficiency/vz_efficiency.root");
    std::map<TString,double> common={
        {"nprim_cut",PtSystematics::nPrimScale},
        {"pileup_weight",std::hypot(parameter(pile,"rel_map_stat_total"),parameter(pile,"rel_method_total"))},
        {"eps_bbc",parameter(bbc,"eps_bbc_err")/parameter(bbc,"eps_bbc")},
        {"eps_vz",parameter(vz,"eps_vz_err")/parameter(vz,"eps_vz")},
        {"branching_ratio",.005/branchingRatio}
    };
    text=fopen(base+"systematics.txt","w");
    check(text!=nullptr,"Cannot write systematics.txt");
    fprintf(text,"# Systematic uncertainties, Intermediate phi -> K+K-. Rules: header of systematics.C and ../SYSTEMATICS.md.\n");
    fprintf(text,"# nominal method: yield sideband, correction unfolding\n");
    fprintf(text,"# Integrated cut tests: %.4f +- %.4f mb (bins in quadrature). The quoted statistical uncertainty in part 3 includes the common R term.\n\n",nom.sigma,std::sqrt(nom.diagonal));
    fprintf(text,"PART 1: integrated variation tests\n%-20s %-20s %9s %12s %7s %s\n","source","variation","Delta","sigma_Delta","ratio","test");
    for(int j=0;j<nSources;j++) {
        const TString tag=sourceTag[j];
        check(common.count(tag) || !groups.at(tag).empty(),"Missing variation for "+tag);
        for(int k:groups.at(tag)){
            const auto &r=variations[k];
            double delta=r.sigma-nom.sigma;
            TString shown=r.name.BeginsWith("@")?"@"+r.method:r.name;
            fprintf(text,"%-20s %-20s %+8.1f%%",sourceName[j],shown.Data(),100*delta/nom.sigma);
            if(r.test=="cut"){
                double sd=std::sqrt(std::abs(r.diagonal-nom.diagonal));
                double ratio=sd>0?std::abs(delta)/sd:0.;
                fprintf(text," %11.1f%% %7.2f %s",100*sd/nom.sigma,ratio,sd==0?"no-test":ratio<=1?"pass":ratio>2?"FAIL":"GREY");
            }
            fprintf(text,"\n");
        }
    }
    TH1D bars("rel_sources",";;relative uncertainty [%]",nSources+2,0,nSources+2);
    bars.SetDirectory(nullptr);
    int row=nSources+2;
    double total=0, sum[nPtBins]={};
    FILE *ptLog=PtSystematics::openLog(base);
    fprintf(text,"\nPART 2: integrated assignments (see pt_assignments.txt for differential tests)\n%-20s %-13s %-9s %s\n","source","assigned","treatment","decision");
    const char *treatmentName[]={"Barlow","full","fixed","pileup","none"};
    int treatment[nSources]={};
    double assigned[nSources][nPtBins]={};
    // The integrated number is evaluated on the summed spectrum, never on the pointwise envelope.
    auto writeSource=[&](int j, double integrated, const double *bins){
        const TString tag=j==nSources?"total":sourceTag[j];
        TH1D rel(*nom.pt);rel.SetDirectory(nullptr);rel.Reset();
        rel.SetYTitle("relative systematic uncertainty");
        for(int b=1;b<=nPtBins;b++) rel.SetBinContent(b,bins[b-1]);
        bars.SetBinContent(row,100*integrated);
        bars.GetXaxis()->SetBinLabel(row--,j==nSources?"TOTAL systematic":sourceName[j]);
        out.cd();
        rel.Write("rel_up_"+tag+"_pt");rel.Write("rel_down_"+tag+"_pt");
        TFile source(outDir+tag+".root","RECREATE");
        check(!source.IsZombie(),"Cannot write "+tag);
        rel.Write("rel_up_pt");rel.Write("rel_down_pt");
        TParameter<double>("up",integrated).Write();
        TParameter<double>("down",integrated).Write();
        if(tag=="total") return;
        TParameter<int>("treatment",treatment[j]).Write();
        TNamed("decision",reason[j]).Write();
        TNamed("pt_rule",PtSystematics::rule(tag,treatment[j])).Write();
        TNamed("source",sourceName[j]).Write();
        nom.pt->Write("dsigma_dpt_nominal");nom.pt2->Write("dsigma_dpt2_nominal");
        for(int k:groups.at(tag)){
            auto &r=variations[k];
            TString label=r.name;label.ReplaceAll("@","");
            r.pt->Write("dsigma_dpt_"+label);r.pt2->Write("dsigma_dpt2_"+label);
            TParameter<double>("sigma_"+label,r.sigma).Write();
            TParameter<double>("sigma_stat_"+label,r.stat).Write();
            if(r.name!="@yield"){
                TParameter<int>("R_bootstrap_pass_"+label,r.bootstrapTrials-r.bootstrapFailed).Write();
                TParameter<int>("R_bootstrap_trials_"+label,r.bootstrapTrials).Write();
            }
        }
    };
    for(int j=0;j<nSources;j++){
        const TString tag=sourceTag[j];
        double integrated=0, *bins=assigned[j];
        treatment[j]=4;
        if(common.count(tag)){
            integrated=common.at(tag);
            for(int b=0;b<nPtBins;b++) bins[b]=integrated;
            treatment[j]=tag=="pileup_weight"?3:2;
        }else if(PtSystematics::perBin(tag)){
            const bool cut=PtSystematics::cut(tag);
            treatment[j]=cut?0:1;
            bool found=false;
            for(int k:groups.at(tag)){
                const auto &r=variations[k];
                if(r.test=="check") continue;
                found=true;
                double sd=std::sqrt(std::abs(r.diagonal-nom.diagonal));
                integrated=std::max(integrated,PtSystematics::contribution(r.sigma-nom.sigma,sd,cut)/nom.sigma);
                PtSystematics::accumulate(ptLog,tag,r.name,nom.pt,r.pt,bins);
            }
            check(found,"No assigned variation for "+tag);
        }
        total=std::hypot(total,integrated);
        for(int b=0;b<nPtBins;b++) sum[b]=std::hypot(sum[b],bins[b]);
        fprintf(text,"%-20s %5.1f%%        %-9s %s\n",sourceName[j],100*integrated,treatmentName[treatment[j]],reason[j]);
        writeSource(j,integrated,bins);
    }
    fclose(ptLog);
    writeSource(nSources,total,sum);
    fprintf(text,"\nPART 3: totals\n");
    fprintf(text,"%-20s +%.1f -%.1f%%   in quadrature\n","TOTAL systematic",100*total,100*total);
    fprintf(text,"%-20s %5.1f%%\n","statistical",100*nom.stat/nom.sigma);
    CrossSectionScale::print(text);
    fprintf(text,"The inclusive spectrum has no overlap uncertainty.\n");
    fprintf(text,"\nresult: sigma = %.4f +- %.4f (stat) +%.4f -%.4f (syst) mb\n",nom.sigma,nom.stat,nom.sigma*total,nom.sigma*total);
    printf("Intermediate: sigma = %.4f +- %.4f (stat) +%.4f -%.4f (syst) mb;  systematic +%.1f -%.1f%%\n",
           nom.sigma,nom.stat,nom.sigma*total,nom.sigma*total,100*total,100*total);
    out.cd();
    TParameter<double>("syst_up",total).Write();TParameter<double>("syst_down",total).Write();
    TParameter<double>("stat",nom.stat/nom.sigma).Write();
    CrossSectionScale::writeParameters();
    gStyle->SetOptStat(0);
    TH1D *hist[]={nom.pt,nom.pt2};
    TGraphAsymmErrors band[2];
    for(int o=0;o<2;o++){
        TString name=o?"dsigma_dpt2":"dsigma_dpt";
        band[o].SetName(name+"_syst");
        fprintf(text,"\nper bin, %s: value, statistical, systematic\n",o?"dsigma/dpT^2 [mb/(GeV/c)^2]":"dsigma/dpT [mb/(GeV/c)]");
        for(int b=1;b<=nPtBins;b++){
            double y=hist[o]->GetBinContent(b),w=.3*hist[o]->GetBinWidth(b),e=y*sum[b-1];
            band[o].SetPoint(b-1,hist[o]->GetBinCenter(b),y);
            band[o].SetPointError(b-1,w,w,e,e);
            fprintf(text,o?"  %6.4f - %6.4f":"  %6.3f - %6.3f",hist[o]->GetBinLowEdge(b),hist[o]->GetBinLowEdge(b+1));
            fprintf(text,"   %9.4f +- %7.4f (stat) +%7.4f -%7.4f (syst)",y,hist[o]->GetBinError(b),e,e);
            if(!o) fprintf(text,"   [+%.1f -%.1f%%]",100*sum[b-1],100*sum[b-1]);
            fprintf(text,"\n");
        }
        band[o].Write();
    }
    PtSystematics::writeSummary(text,base,false,hist,sourceTag,treatment,assigned,assigned,sum,sum);
    fclose(text);
    TCanvas bands("bands","Intermediate",1350,500);
    bands.Divide(3,1);
    for(int i=0;i<3;i++){
        bands.cd(i+1);gPad->SetLeftMargin(.16);gPad->SetBottomMargin(.14);
        int o=i?1:0;
        if(i==2)gPad->SetLogy();
        auto h=hist[o];
        auto frame=gPad->DrawFrame(h->GetXaxis()->GetXmin(),i==2?.25:0,h->GetXaxis()->GetXmax(),2.3*h->GetMaximum(),
            o?";pair p_{T}^{2} [(GeV/c)^{2}];d#sigma/dp_{T}^{2} [mb/(GeV/c)^{2}]":";pair p_{T} [GeV/c];d#sigma/dp_{T} [mb/(GeV/c)]");
        frame->GetYaxis()->SetTitleOffset(1.7);
        band[o].SetFillColorAlpha(kAzure+2,.45);band[o].Draw("E2 SAME");
        h->SetMarkerStyle(20);h->SetLineColor(kBlack);h->Draw("E1 X0 SAME");
        TLegend leg(.50,.75,.88,.87);leg.SetBorderSize(0);
        leg.AddEntry(h,"data, statistical","pe");leg.AddEntry(&band[o],"systematic","f");leg.DrawClone();
        TLatex t;t.SetNDC();t.SetTextSize(.04);t.DrawLatex(.16,.925,i==2?"log scale":"Intermediate #phi, |y| < 0.5");
    }
    bands.Print(base+"systematics_bands.pdf");bands.Print(base+"systematics_bands.png");
    bars.SetBinContent(1,100*nom.stat/nom.sigma);bars.GetXaxis()->SetBinLabel(1,"statistical");
    TCanvas sources("sources","",900,900);sources.SetLeftMargin(.29);sources.SetGridx();
    bars.SetFillColor(kAzure+2);bars.SetBarWidth(.7);bars.SetBarOffset(.15);
    bars.GetXaxis()->SetLabelSize(.031);bars.SetMaximum(1.15*bars.GetMaximum());bars.Draw("HBAR");
    TLatex head;head.SetNDC();head.SetTextSize(.035);head.DrawLatex(.29,.92,"Intermediate #phi, integrated uncertainties");
    sources.Print(base+"systematics_sources.pdf");sources.Print(base+"systematics_sources.png");
    bars.Write();
    TCanvas canvas("variation_shifts","Intermediate",950,184+32*n);
    canvas.Range(0,0,1,1);
    double dy=1./(n+5);
    TLatex label;
    label.SetTextFont(43); label.SetTextSize(25);
    label.DrawLatex(.045,1-1.35*dy,"Intermediate #phi   |   Cross section shifts from nominal [%]");
    label.SetTextSize(19);
    label.DrawLatex(.045,1-3.1*dy,"Variation");
    label.SetTextAlign(31);
    const char *heads[]={"Integrated","0.10 < p_{T} #leq 0.20","0.20 < p_{T} #leq 0.30"};
    for(int j=0;j<3;j++) label.DrawLatex(.51+.22*j,1-3.1*dy,heads[j]);
    TText value;
    value.SetTextFont(43); value.SetTextSize(18);
    TLine divider; divider.SetLineColor(kGray);
    for(int k=0;k<n;k++){
        const auto &r=variations[k];
        double y=1-(4.4+k)*dy;
        if (!k || r.source!=variations[k-1].source) divider.DrawLine(.04,y+.69*dy,.96,y+.69*dy);
        value.SetTextAlign(11); value.SetTextColor(kBlack);
        value.DrawText(.045,y,r.name);
        value.SetTextAlign(31);
        for(int j=0;j<3;j++){
            double d=100*shifts.GetBinContent(j+1,n-k);
            if (std::abs(d)<0.005) d=0;
            value.SetTextColor(!d?kBlack:d>0?kBlue+2:kRed+2);
            value.DrawText(.51+.22*j,y,Form("%+.2f",d));
        }
    }
    label.SetTextAlign(11); label.SetTextSize(16);
    label.DrawLatex(.045,.43*dy,"Pair p_{T} in GeV/c. Signed shifts before applying the systematic rules.");
    canvas.Print(base+"variation_shifts.pdf");
    canvas.Print(base+"variation_shifts.png");
}
