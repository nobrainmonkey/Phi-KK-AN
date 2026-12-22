// coherent phi MC (pT 0-0.15): templates in (rec pT, rec dphi) with weight 1 and with weight cos(2 true dphi); acceptance and resolution included
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>
double dph(double a,double b,double P){ double q2=2*a*a+2*b*b-P*P; if(q2<=0||P<=0) return 0; double c=std::abs(a*a-b*b)/(P*std::sqrt(q2)); return std::acos(std::min(1.,c)); }
void a2_coh_mc(int part=0,int nparts=1,int shape=0){ auto sp=[&](double p){ if(shape==1) return p*std::exp(-280*p*p); if(shape==2) return p; return p*std::exp(-410.625*p*p)*(1-0.913722*std::exp(-p*p/(2*0.0205251*0.0205251))); }; TString R="../../../results/coherent/output/"; TFile*WF=TFile::Open(R+"nominal/mc_event_weights/mc_event_weights.root"); TH2D*hr=(TH2D*)WF->Get("w_run_zdc"); TH1D*hv=(TH1D*)WF->Get("w_vz"); TFile*F=TFile::Open(R+"mc_minitree/minitree.root"); TTree*t=(TTree*)F->Get("mc"); t->SetBranchStatus("*",0); auto A=[&](const char*b,void*a){ t->SetBranchStatus(b,1); t->SetBranchAddress(b,a); };
  Int_t run,npv,nsv,nps,both,same,vnp,h1,h2; Float_t zdc,vz,mpt,my,k1,k2,r1,r2,vx,vy,rvz,rm,rpt,ry; A("run",&run);A("zdc_rate",&zdc);A("mc_vz",&vz);A("mc_pt",&mpt);A("mc_y",&my);A("n_prim_vertices",&npv);A("n_stored_vertices",&nsv);A("n_prim_sum",&nps);A("mc_kp_pt",&k1);A("mc_km_pt",&k2);A("rc_both",&both);A("rc_same_vertex",&same);A("rc_kp_vtx_nprim",&vnp);A("rc_kp_nhits_fit",&h1);A("rc_km_nhits_fit",&h2);A("rc_kp_pt",&r1);A("rc_km_pt",&r2);A("rc_kp_vx",&vx);A("rc_kp_vy",&vy);A("rc_kp_vz",&rvz);A("rc_mass",&rm);A("rc_pt",&rpt);A("rc_y",&ry);
  TFile*O=new TFile(Form("work/cohs%d_%d.root",shape,part),"RECREATE"); TH1::SetDefaultSumw2(); TH2D*g[2],*n0[2],*nc[2]; for(int k=0;k<2;k++){ g[k]=new TH2D(Form("gen%d",k),"",30,0,0.15,18,0,90); n0[k]=new TH2D(Form("n0_%d",k),"",30,0,0.15,18,0,90); nc[k]=new TH2D(Form("nc_%d",k),"",30,0,0.15,18,0,90); }
  TH2D*reso=new TH2D("reso","",30,0,0.15,100,-0.05,0.05); double ymax=0; Long64_t N=t->GetEntries(),a=N*part/nparts,b=N*(part+1)/nparts; const double D=180/M_PI; double sh=0; (void)sh;
  for(Long64_t i=a;i<b;i++){ t->GetEntry(i); if(run==-999) continue; double w=hr->GetBinContent(hr->FindBin(run,zdc))*hv->Interpolate(vz); if(w==0) continue; ymax=std::max(ymax,(double)std::abs(my)); double md=dph(k1,k2,mpt),c=std::cos(2*md); for(int k=0;k<2;k++) if(std::abs(vz+5)<=45&&std::abs(my)<(k?1:0.5)) g[k]->Fill(mpt,std::min(md*D,89.99),w*sp(mpt));
    if(both!=1||same!=1||vnp!=2||nps!=2||npv!=nsv||h1<21||h2<21||std::abs(rvz+5)>45||std::hypot(vx,vy)>5||rm<=1.00||rm>=1.04) continue; double rd=std::min(dph(r1,r2,rpt)*D,89.99); for(int k=0;k<2;k++) if(std::abs(ry)<(k?1:0.5)){ double u=w*sp(mpt); n0[k]->Fill(rpt,rd,u); nc[k]->Fill(rpt,rd,u*c); if(!k) reso->Fill(mpt,rpt-mpt,w); } }
  O->Write(); printf("part %d: |y| generated up to %.2f, selected %.0f\n",part,ymax,n0[0]->GetEntries()); O->Close(); }
