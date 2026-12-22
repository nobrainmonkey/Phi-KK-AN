// slim phi tuple for the A2 study: phi_slim.root plus the TOF information of the two kaons
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
void a2_slim(){ TFile*F=TFile::Open("../../../data/phi-kk-mudst.root"); TString R="../../../results/incoherent/output/";
  TFile*C=TFile::Open(R+"nominal/nsigma_kaon_shift/nsigma_kaon_shift.root"); TH1D*S=(TH1D*)C->Get("hMeanNSigmaKaon"); double lo=S->GetBinCenter(1),hi=S->GetBinCenter(S->GetNbinsX());
  TFile*W=TFile::Open(R+"nominal/pileup_weight/pileup_weight.root"); TH1D*hw=(TH1D*)W->Get("w_same_half");
  TFile*O=new TFile("work/phi.root","RECREATE"); TTree*T=new TTree("t","phi pairs");
  Int_t sign,tof1,tof2,sh,run; UInt_t nprim; UShort_t be,bw,nh1,nh2,ncm,nw,ne; Double_t m,pt,y,vx,vy,vz,k1,k2,x2pp,pt1,pt2,eta1,eta2,x2kk,w,phi1,phi2; Float_t t1,t2; UShort_t nbt; Int_t nmatch;
  T->Branch("sign",&sign);T->Branch("m",&m);T->Branch("pt",&pt);T->Branch("y",&y);T->Branch("pt1",&pt1);T->Branch("pt2",&pt2);T->Branch("eta1",&eta1);T->Branch("eta2",&eta2);T->Branch("x2kk",&x2kk);T->Branch("x2pipi",&x2pp);T->Branch("be",&be);T->Branch("bw",&bw);T->Branch("tof1",&tof1);T->Branch("tof2",&tof2);T->Branch("samehalf",&sh);T->Branch("w",&w);T->Branch("run",&run);T->Branch("nmatch",&nmatch);T->Branch("phi1",&phi1);T->Branch("phi2",&phi2);
  for(int s=0;s<2;s++){ TString p=s?"ls":"uls"; TTree*t=(TTree*)F->Get(p+"_data"); t->SetBranchStatus("*",0); auto A=[&](const char*b,void*a){ TString n=p+b; t->SetBranchStatus(n,1); t->SetBranchAddress(n,a); };
    A("_phi_mass",&m);A("_phi_pt",&pt);A("_phi_rapidity",&y);A("_pair_event_vx",&vx);A("_pair_event_vy",&vy);A("_pair_event_vz",&vz);A("_kaon1_nsigma_kaon",&k1);A("_kaon2_nsigma_kaon",&k2);A("_phi_x2pipi",&x2pp);A("_pair_event_n_primary_tracks",&nprim);A("_pair_BBC_Veto_East",&be);A("_pair_BBC_Veto_West",&bw);A("_kaon1_nhits",&nh1);A("_kaon2_nhits",&nh2);A("_kaon1_pt",&pt1);A("_kaon2_pt",&pt2);A("_kaon1_eta",&eta1);A("_kaon2_eta",&eta2);A("_kaon1_tof_time",&t1);A("_kaon2_tof_time",&t2);A("_pair_vertex_n_cross_cm",&ncm);A("_pair_vertex_n_tpc_west_only",&nw);A("_pair_vertex_n_tpc_east_only",&ne);A("_pair_run_number",&run);A("_kaon1_azimuthal_angle",&phi1);A("_kaon2_azimuthal_angle",&phi2);A("_pair_vertex_n_btof_match",&nbt);
    sign=s; Long64_t n=t->GetEntries(),kept=0; for(Long64_t i=0;i<n;i++){ t->GetEntry(i); if(nprim!=2||std::hypot(vx,vy)>5||std::abs(vz+5)>45||std::abs(y)>=0.5||nh1<20||nh2<20||pt>=1) continue;
      auto c=[&](double pp,double e){ double q=pp*std::cosh(e); return q<lo?lo:(q>hi?hi:q); }; double a=k1-S->Interpolate(c(pt1,eta1)),b=k2-S->Interpolate(c(pt2,eta2)); x2kk=a*a+b*b; if(x2kk>15) continue;
      sh=!(ncm>0||(nw>0&&ne>0)); w=sh?hw->GetBinContent(hw->FindBin(std::abs(vz+5))):1; tof1=t1>0; tof2=t2>0; nmatch=nbt; O->cd(); T->Fill(); kept++; } printf("%s %lld kept %lld\n",p.Data(),n,kept); }
  O->cd(); T->Write(); O->Close(); }
