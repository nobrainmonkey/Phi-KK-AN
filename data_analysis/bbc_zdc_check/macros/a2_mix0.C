// selected MC pairs with the full reconstructed kaon momenta (for event mixing), same selection as a2_mc.C
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include "TLorentzVector.h"
#include "TVector3.h"
#include <cmath>
#include <cstdio>
const double mK=0.493677;
double helWeight(const TLorentzVector&kp,const TLorentzVector&P){ TVector3 b=P.BoostVector(); TLorentzVector k=kp; k.Boost(-b); TVector3 n=k.Vect().Unit(); double wz=1-n.Z()*n.Z(); if(wz<1e-3) wz=1e-3; double wh=0; for(int s=-1;s<=1;s+=2){ TLorentzVector t(0,0,s,1); t.Boost(-b); double c=n.Dot(t.Vect().Unit()); wh+=0.5*(1-c*c); } return wh/wz; }
void a2_mix0(int part=0,int nparts=1){ TString R="../../../results/incoherent/output/"; TFile*WF=TFile::Open(R+"nominal/mc_event_weights/mc_event_weights.root"); TH2D*hr=(TH2D*)WF->Get("w_run_zdc"); TH1D*hv=(TH1D*)WF->Get("w_vz");
  TFile*F=TFile::Open(R+"mc_minitree/minitree.root"); TTree*t=(TTree*)F->Get("mc"); t->AddFriend("pid",R+"nominal/pid_mc_weight/pid_friend.root"); t->SetBranchStatus("*",0); auto A=[&](const char*b,void*a){ t->SetBranchStatus(b,1); t->SetBranchAddress(b,a); };
  Int_t run,be,bw,npv,nsv,nps,both,same,vnp,h1,h2; Float_t zdc,vz,mpt,k1,e1,f1,k2,e2,f2,r1,re1,rf1,r2,re2,rf2,vx,vy,rvz,rm,rpt,ry,pid=1;
  A("run",&run);A("zdc_rate",&zdc);A("mc_vz",&vz);A("mc_pt",&mpt);A("bbc_east",&be);A("bbc_west",&bw);A("n_prim_vertices",&npv);A("n_stored_vertices",&nsv);A("n_prim_sum",&nps);A("mc_kp_pt",&k1);A("mc_kp_eta",&e1);A("mc_kp_phi",&f1);A("mc_km_pt",&k2);A("mc_km_eta",&e2);A("mc_km_phi",&f2);A("rc_both",&both);A("rc_same_vertex",&same);A("rc_kp_vtx_nprim",&vnp);A("rc_kp_nhits_fit",&h1);A("rc_km_nhits_fit",&h2);A("rc_kp_pt",&r1);A("rc_kp_eta",&re1);A("rc_kp_phi",&rf1);A("rc_km_pt",&r2);A("rc_km_eta",&re2);A("rc_km_phi",&rf2);A("rc_kp_vx",&vx);A("rc_kp_vy",&vy);A("rc_kp_vz",&rvz);A("rc_mass",&rm);A("rc_pt",&rpt);A("rc_y",&ry);A("pid_p",&pid);
  TFile*O=new TFile(Form("work/mix_%d.root",part),"RECREATE"); TTree*T=new TTree("t","selected MC pairs"); Float_t w,wh; T->Branch("w",&w);T->Branch("wh",&wh);T->Branch("mpt",&mpt);T->Branch("rpt",&rpt);T->Branch("p1",&r1);T->Branch("e1",&re1);T->Branch("f1",&rf1);T->Branch("p2",&r2);T->Branch("e2",&re2);T->Branch("f2",&rf2);
  Long64_t N=t->GetEntries(),a=N*part/nparts,b=N*(part+1)/nparts; for(Long64_t i=a;i<b;i++){ t->GetEntry(i); if(run==-999||both!=1||same!=1||vnp!=2||nps!=2||npv!=nsv||(be&&bw)||h1<21||h2<21||std::abs(rvz+5)>45||std::hypot(vx,vy)>5||std::abs(ry)>=0.5||rm<=1.00||rm>=1.04) continue; double we=hr->GetBinContent(hr->FindBin(run,zdc))*hv->Interpolate(vz); if(we==0) continue; TLorentzVector p,m; p.SetPtEtaPhiM(k1,e1,f1,mK); m.SetPtEtaPhiM(k2,e2,f2,mK); wh=helWeight(p,p+m); w=we*pid; T->Fill(); } O->Write(); O->Close(); }
