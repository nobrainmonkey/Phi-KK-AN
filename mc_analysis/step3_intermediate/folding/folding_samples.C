#include "../Intermediate.h"
// From folding/: root -l -b -q folding_samples.C
// Same source-entry split as step1_coherent and step2_incoherent. Even entries
// build A, odd entries form independent B pseudodata. The two weights reuse
// the same events within each half. Save both pT grids from one tree pass.
#include "FoldingEvents.h"
#include "TH2D.h"
#include <memory>

// Pass true after both scans to compare the joint fit with the best_b variant.
void folding_samples(bool bestB=false)
{
    CombinedPt shape;
    shape.load();
    TFile input("../../efficiencies/minitree/minitree.root");
    auto tree=input.Get<TTree>("mc");
    if (!tree) throw std::runtime_error("Missing mc");
    const char *tag[]={"combined",bestB?"best_b":"flat"};
    const char *altDir=bestB?"best_b_response":"flat_response";
    CombinedPt tuned[2];
    const TString folder[]={"","equal_pt2/"};
    TFile *out[2];
    TH1D *gen[2][2][2], *feed[2][2][2];
    TH2D *counts[2][2][2], *cross[2][2][2];
    TH2D *shared[2][3]; // odd B: gen-gen, gen-reco, reco-reco
    TTree *skim=nullptr;
    double pt, rc, wc, wf;
    for (int v=0;v<2;v++) {
        const double split=Intermediate::splitPt(v ? "equal_pt2" : "nominal");
        const double edges[]={0,.10,split,.30,1.};
        if(bestB) tuned[v].load("../"+folder[v]+"b_pt_weight_scan_analysis_bins.root",split);
        out[v]=TFile::Open(folder[v]+(bestB?"folding_samples_best_b.root":"folding_samples.root"),"RECREATE");
        if (!out[v] || out[v]->IsZombie()) throw std::runtime_error("Missing folding output directory");
        if (bestB) TParameter<double>("best_b",tuned[v].par[5]).Write();
        if (!v && !bestB) {
            // All selected events, including feed-in, for the forward shape check.
            skim=new TTree("selected","Selected pairs for the pT scan");
            skim->Branch("pt",&pt); skim->Branch("rc",&rc);
            skim->Branch("combined",&wc); skim->Branch("flat",&wf);
        }
        for(int m=0;m<2;m++) for(int h=0;h<2;h++) {
            TString name=Form("%c_%s",h?'B':'A',tag[m]);
            gen[v][m][h]=new TH1D("hGen"+name,"Generated;Generated pair p_{T} [GeV/c];Weighted pairs",4,edges);
            feed[v][m][h]=new TH1D("hFeed"+name,"Outside truth acceptance;Reconstructed pair p_{T} [GeV/c];Weighted pairs",2,edges+1);
            counts[v][m][h]=new TH2D("hCounts"+name,"Selected;Reconstructed pair p_{T} [GeV/c];Generated pair p_{T} [GeV/c]",2,edges+1,4,edges);
            cross[v][m][h]=(TH2D*)counts[v][m][h]->Clone("hCross"+name);
            gen[v][m][h]->Sumw2(); feed[v][m][h]->Sumw2(); counts[v][m][h]->Sumw2();
        }
        for(int k=0;k<3;k++) shared[v][k]=new TH2D(Form("hShared%d",k),"Shared B weights",2,edges+1,4,edges);
    }

    forEachPair(tree,shape,[&](Long64_t entry,bool selected,bool inside,double truth,double reco,
                              const double *weights,double pid,bool,double,double) {
        int h=entry%2;
        pt=truth==0 ? 0 : std::nextafter(truth,1.);
        if (selected && skim) {
            rc=reco; wc=weights[0]*pid; wf=weights[1]*pid;
            skim->Fill();
        }
        if (!inside && !selected) return;
        for(int v=0;v<2;v++) {
            const double w[]={weights[0], bestB ? weights[1]*tuned[v].weight(pt) : weights[1]};
            for(int m=0;m<2;m++) {
                if(!inside) { feed[v][m][h]->Fill(reco,w[m]*pid); continue; }
                gen[v][m][h]->Fill(truth,w[m]);
                if(selected) {
                    counts[v][m][h]->Fill(reco,truth,w[m]*pid);
                    cross[v][m][h]->Fill(reco,truth,w[m]*w[m]*pid);
                }
            }
            if(h && inside) {
                shared[v][0]->Fill(.15,truth,w[0]*w[1]);
                if(selected) {
                    shared[v][1]->Fill(reco,truth,w[0]*w[1]*pid);
                    shared[v][2]->Fill(reco,truth,w[0]*w[1]*pid*pid);
                }
            }
        }
    });
    for(int v=0;v<2;v++) {
        TFile full(folder[v]+"folding.root");
        std::unique_ptr<TFile> tunedFull;
        if(bestB) tunedFull.reset(TFile::Open(folder[v]+"folding_best_b.root"));
        out[v]->cd();
        if (!v && skim) skim->Write();
        for(auto a:shared[v]) a->Write();
        for(int m=0;m<2;m++) {
            out[v]->cd();
            auto dir=m ? out[v]->mkdir(altDir) : (TDirectory*)out[v];
            TDirectory *reference = !m ? &full : bestB ? tunedFull.get() : full.GetDirectory("flat_response");
            if(!reference) throw std::runtime_error("Missing reference response");
            auto G=reference->Get<TH1D>("hPtGen");
            auto C=reference->Get<TH2D>("hResponse");
            auto F=reference->Get<TH1D>("hFeedIn");
            if (!G||!C||!F) throw std::runtime_error("Run folding.C for both splits first");
            auto check=[](double x,double y){
                if (std::abs(x-y)>1e-8*std::max(1.,std::abs(y))) throw std::runtime_error("A+B mismatch with folding.root");
            };
            auto g=gen[v][m]; auto c=counts[v][m]; auto f=feed[v][m];
            auto response=(TH2D*)c[0]->Clone("hResponseA"); response->Reset();
            for(int i=1;i<=2;i++){
                check(f[0]->GetBinContent(i)+f[1]->GetBinContent(i),F->GetBinContent(i));
                for(int j=1;j<=4;j++) {
                    double den=g[0]->GetBinContent(j);
                    check(den+g[1]->GetBinContent(j),G->GetBinContent(j));
                    check(c[0]->GetBinContent(i,j)+c[1]->GetBinContent(i,j),C->GetBinContent(i,j));
                    if(!(den>0)) throw std::runtime_error("Empty generated bin");
                    double p=c[0]->GetBinContent(i,j)/den;
                    double var=std::pow(c[0]->GetBinError(i,j),2)+std::pow(p*g[0]->GetBinError(j),2)
                               -2*p*cross[v][m][0]->GetBinContent(i,j);
                    response->SetBinContent(i,j,p);
                    response->SetBinError(i,j,std::sqrt(std::max(0.,var))/den);
                }
            }
            g[1]->Write(); c[1]->Write(); f[1]->Write(); cross[v][m][1]->Write();
            c[1]->ProjectionX(Form("hRecB_%s",tag[m]),1,4,"e")->Write();
            dir->cd();
            g[0]->SetName("hGenA"); g[0]->Write(); c[0]->SetName("hCountsA"); c[0]->Write();
            f[0]->SetName("hFeedA"); f[0]->Write(); response->Write();
            printf("%s%s: A+B checked against full MC, %.0f / %.0f truth entries\n",folder[v].Data(),tag[m],g[0]->GetEntries(),g[1]->GetEntries());
            delete response;
        }
        out[v]->Close();
    }
}
