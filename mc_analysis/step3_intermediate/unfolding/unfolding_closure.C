// From unfolding/: root -l -b -q unfolding_closure.C
// step2_incoherent closure, pair pT. Rows use combined and flat A respectively.
// MC B is already truth-accepted. Real data use hPtRec/hRecoAll exactly once.
#include "unfolding.C"
#include <fstream>

void unfolding_closure(bool bestB=false)
{
    const TString suffix=bestB?"_best_b":"";
    const char *altDir=bestB?"best_b_response":"flat_response";
    for(TString folder : {"","equal_pt2/"}) {
        TFile samples("../folding/"+folder+"folding_samples"+suffix+".root");
        TFile full("../folding/"+folder+"folding.root");
        std::unique_ptr<TFile> tuned;
        if(bestB) tuned.reset(TFile::Open("../folding/"+folder+"folding_best_b.root"));
        TFile result(folder+"unfolding_closure"+suffix+".root","RECREATE");
        std::ofstream log((folder+"unfolding_closure"+suffix+".txt").Data());
        log<<"# % differences in lower, upper bin. B is the independent odd sample.\n";
        auto raw=full.Get<TH1D>("hDataPt");
        const double *edges=raw->GetXaxis()->GetXbins()->GetArray();
        const char *tag[]={"combined",bestB?"best_b":"flat"};
        const char *names[]={"hSameBias","hRewBias","hDataPriorDiff","hPriorOnlyDiff","hFeedInDiff"};
        const char *axes=";pair p_{T} [GeV/c];Difference [%]";
        TDirectory *dest[]={&result,result.mkdir(altDir)};
        TDirectory *A[]={&samples,samples.GetDirectory(altDir)};
        TDirectory *D[]={&full,bestB?tuned.get():full.GetDirectory(altDir)};
        if(!A[1] || !D[1]) throw std::runtime_error("Missing alternate response");
        auto unfold=[](TH1D *data, TDirectory *response, TDirectory *prior, bool split, int it, double *t) {
            double f[12]={}, cov[12][12]={};
            unfoldWithJacobian(data,response->Get<TH2D>(split?"hResponseA":"hResponseNorm"),
                prior->Get<TH1D>(split?"hGenA":"hPtGen"),2,it,t,f,cov);
        };
        TH1D *input[2];
        for(int m=0;m<2;m++) {
            dest[m]->cd();
            input[m]=(TH1D*)raw->Clone("data_pt");
            auto inside=D[m]->Get<TH1D>("hPtRec"), all=D[m]->Get<TH1D>("hRecoAll");
            for(int b=1;b<=2;b++) {
                double k=inside->GetBinContent(b)/all->GetBinContent(b);
                input[m]->SetBinContent(b,k*raw->GetBinContent(b));
                input[m]->SetBinError(b,k*raw->GetBinError(b));
            }
        }
        const int nScan=4, scanIters[]={1,2,3,5};
        const int colors[]={kRed+1,kBlue+1,kGray+2,kGreen+2}, markers[]={20,22,24,21};
        gStyle->SetOptStat(0);
        TCanvas canvas("cClosure","Pair pT closure",1500,920);
        canvas.Divide(3,2);
        for(int p=0;p<2;p++) {
            dest[p]->cd();
            TParameter<int>("applyFeedIn",1).Write();
            TString title[] = {Form("Response %s, test %s",tag[p],tag[p]),Form("Response %s, test %s",tag[p],tag[1-p]),
                Form("Data, %s / %s (matched MC)",tag[1-p],tag[p]),Form("Data, %s response, prior swapped",tag[p]),
                Form("Data, %s, no feed-in correction / default",tag[p])};
            TH1D *rowPanels[5][nScan];
            for(int it=1;it<=5;it++) {
                double ref[12]={}, changed[12]={}, other[12]={}, noFeed[12]={};
                unfold(input[p],D[p],D[p],false,it,ref);
                unfold(input[1-p],D[1-p],D[1-p],false,it,other);
                unfold(input[p],D[p],D[1-p],false,it,changed);
                unfold(raw,D[p],D[p],false,it,noFeed);
                for(int col=0;col<5;col++) {
                    int m=col==0?p:1-p;
                    auto measured=samples.Get<TH1D>(Form("hRecB_%s",tag[m]));
                    auto truth=samples.Get<TH1D>(Form("hGenB_%s",tag[m]));
                    double est[12]={};
                    if(col<2) unfold(measured,A[p],A[p],true,it,est);
                    TString key=Form("%s_pt_iter%d",names[col],it);
                    auto h=new TH1D(key,title[col]+axes,2,edges);
                    log<<title[col]<<"  iter "<<it;
                    for(int b=1;b<=2;b++) {
                        double ratio=col<2 ? est[b]/truth->GetBinContent(b+1) : (col==2?other[b]:(col==3?changed[b]:noFeed[b]))/ref[b];
                        h->SetBinContent(b,100*(ratio-1));
                        h->SetBinError(b,0);
                        log<<"   "<<100*(ratio-1);
                    }
                    log<<"\n";
                    h->Write();
                    for(int k=0;k<nScan;k++) if(it==scanIters[k]) rowPanels[col][k]=h;
                }
            }
            const double xMin=edges[0],xMax=edges[2];
            auto c=&canvas;
            for (int col = 0; col < 3; col++) {
                c->cd(3 * p + col + 1);
                gPad->SetLeftMargin(0.14);
                gPad->SetRightMargin(0.04);

                for (int k = 0; k < nScan; k++) {
                    TH1D *h = rowPanels[col][k];
                    h->SetMinimum(bestB ? -16.0 : -12.0);
                    h->SetMaximum(bestB ? 24.0 : 13.0);
                    h->SetLineColor(colors[k]);
                    h->SetMarkerColor(colors[k]);
                    h->SetMarkerStyle(markers[k]);
                    h->SetMarkerSize(1.2);
                    h->SetLineWidth(2);
                    h->Draw(k == 0 ? "LP" : "LP SAME");
                }

                TLine *zero = new TLine(xMin, 0.0, xMax, 0.0);
                zero->SetLineStyle(2);
                zero->SetLineColor(kBlack);
                zero->Draw();

                TLegend *leg=new TLegend(.17,.76,.91,.86); leg->SetNColumns(4);
                leg->SetBorderSize(0);
                leg->SetFillStyle(0);
                leg->SetTextSize(0.04);
                for (int k = 0; k < nScan; k++) {
                    leg->AddEntry(rowPanels[col][k], Form("Iter %d%s", scanIters[k], scanIters[k]==Intermediate::iterations?"*":""), "lp");
                }
                leg->Draw();
            }
    }


        canvas.Print(folder+"unfolding_closure"+suffix+".png");
        canvas.Print(folder+"unfolding_closure"+suffix+".pdf");
    }
}
