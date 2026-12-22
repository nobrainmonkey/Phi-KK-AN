// slim phi tuple. chi2_KK with the chain's nSigmaKaon shift (no_bbc_veto run of the incoherent chain).
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
void slim_phi(){
  TFile*F=TFile::Open("../../../data/phi-kk-mudst.root");
  TFile*C=TFile::Open("../../../results/incoherent/output/no_bbc_veto/nsigma_kaon_shift/nsigma_kaon_shift.root"); TH1D*S=(TH1D*)C->Get("hMeanNSigmaKaon"); double lo=S->GetBinCenter(1),hi=S->GetBinCenter(S->GetNbinsX());
  TFile*O=new TFile("work/phi_slim.root","RECREATE"); TTree*T=new TTree("t","phi slim");
  Int_t sign,run,evt,nvtx,sh,ntof; UInt_t nprim,nglob; UShort_t be,bw,se,sw,ze,zw,tm,nh1,nh2,hz,ncm,nw,ne; Double_t m,pt,y,phi,vx,vy,vz,k1,k2,x2pp,x2ee,rate,re,rw,pt1,pt2,eta1,eta2,x2kk,raw;
  T->Branch("sign",&sign);T->Branch("m",&m);T->Branch("pt",&pt);T->Branch("y",&y);T->Branch("phi",&phi);T->Branch("vx",&vx);T->Branch("vy",&vy);T->Branch("vz",&vz);T->Branch("x2kk",&x2kk);T->Branch("x2pipi",&x2pp);T->Branch("x2ee",&x2ee);T->Branch("ntof",&ntof);
  T->Branch("nprim",&nprim);T->Branch("nglob",&nglob);T->Branch("nvtx",&nvtx);T->Branch("be",&be);T->Branch("bw",&bw);T->Branch("se",&se);T->Branch("sw",&sw);T->Branch("ze",&ze);T->Branch("zw",&zw);T->Branch("tofmult",&tm);T->Branch("rate",&rate);T->Branch("haszdc",&hz);
  T->Branch("nh1",&nh1);T->Branch("nh2",&nh2);T->Branch("pt1",&pt1);T->Branch("pt2",&pt2);T->Branch("eta1",&eta1);T->Branch("eta2",&eta2);T->Branch("run",&run);T->Branch("evt",&evt);T->Branch("samehalf",&sh);
  for(int s=0;s<2;s++){ TString p=s?"ls":"uls"; TTree*t=(TTree*)F->Get(p+"_data"); t->SetBranchStatus("*",0);
    auto A=[&](const char*b,void*a){ TString n=p+b; t->SetBranchStatus(n,1); t->SetBranchAddress(n,a); };
    A("_phi_mass",&m);A("_phi_pt",&pt);A("_phi_rapidity",&y);A("_phi_azimuthal_angle",&phi);A("_pair_event_vx",&vx);A("_pair_event_vy",&vy);A("_pair_event_vz",&vz);A("_kaon1_nsigma_kaon",&k1);A("_kaon2_nsigma_kaon",&k2);A("_phi_x2pipi",&x2pp);A("_phi_x2ee",&x2ee);A("_pair_n_tof_matched",&ntof);
    A("_pair_event_n_primary_tracks",&nprim);A("_pair_event_n_global_tracks",&nglob);A("_pair_event_nvtx",&nvtx);A("_pair_BBC_Veto_East",&be);A("_pair_BBC_Veto_West",&bw);A("_pair_BBC_Small_East",&se);A("_pair_BBC_Small_West",&sw);A("_pair_ZDC_UA_East",&ze);A("_pair_ZDC_UA_West",&zw);A("_pair_TofMult",&tm);
    A("_pair_ZDC_CoincidenceRate",&rate);A("_pair_has_zdc_data",&hz);A("_kaon1_nhits",&nh1);A("_kaon2_nhits",&nh2);A("_kaon1_pt",&pt1);A("_kaon2_pt",&pt2);A("_kaon1_eta",&eta1);A("_kaon2_eta",&eta2);A("_pair_run_number",&run);A("_pair_event_number",&evt);A("_pair_vertex_n_cross_cm",&ncm);A("_pair_vertex_n_tpc_west_only",&nw);A("_pair_vertex_n_tpc_east_only",&ne);
    sign=s; Long64_t n=t->GetEntries(),kept=0; for(Long64_t i=0;i<n;i++){ t->GetEntry(i);
      if(std::hypot(vx,vy)>5||std::abs(vz+5)>100||std::abs(y)>=1) continue;
      auto c=[&](double pp,double e){ double q=pp*std::cosh(e); return q<lo?lo:(q>hi?hi:q); };
      double a=k1-S->Interpolate(c(pt1,eta1)),b=k2-S->Interpolate(c(pt2,eta2)); x2kk=a*a+b*b; if(x2kk>40) continue;
      sh=!(ncm>0||(nw>0&&ne>0)); O->cd(); T->Fill(); kept++; } printf("%s %lld kept %lld\n",p.Data(),n,kept); }
  O->cd(); T->Write(); O->Close();
}
