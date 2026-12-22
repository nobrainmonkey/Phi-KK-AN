// A2 study, MC side. One pass over the incoherent-chain minitree (pT 0-1 GeV/c), same cuts and event weights as step16.
// Output: slim tree of selected pairs + generated (pT, dphi) histograms, for two decay models:
//   z : as generated, sin^2(theta) about the beam axis in the phi rest frame, uniform azimuth
//   h : s-channel helicity conservation, sin^2(theta) about the helicity axis (opposite to the target direction in the phi rest frame)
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
// lab angle between P=p1+p2 and Q=p1-p2 in the transverse plane, folded to 0..pi/2, from |p1|,|p2|,|P|
double foldedDphi(double p1,double p2,double P){ double q2=2*p1*p1+2*p2*p2-P*P; if(q2<=0||P<=0) return 0; double c=std::abs(p1*p1-p2*p2)/(P*std::sqrt(q2)); return std::acos(std::min(1.,c)); }
// ratio of decay distributions helicity / beam axis for this generated decay (averaged over the two photon directions)
double helWeight(const TLorentzVector&kp,const TLorentzVector&P){ TVector3 b=P.BoostVector(); TLorentzVector k=kp; k.Boost(-b); TVector3 n=k.Vect().Unit(); double wz=1-n.Z()*n.Z(); if(wz<1e-3) wz=1e-3; double wh=0; for(int s=-1;s<=1;s+=2){ TLorentzVector t(0,0,s,1); t.Boost(-b); TVector3 h=-t.Vect().Unit(); double c=n.Dot(h); wh+=0.5*(1-c*c); } return wh/wz; }
void a2_mc(int part=0,int nparts=1){
  TString R="../../../results/incoherent/output/";
  TFile*WF=TFile::Open(R+"nominal/mc_event_weights/mc_event_weights.root"); TH2D*hr=(TH2D*)WF->Get("w_run_zdc"); TH1D*hv=(TH1D*)WF->Get("w_vz");
  TFile*F=TFile::Open(R+"mc_minitree/minitree.root"); TTree*t=(TTree*)F->Get("mc"); t->AddFriend("pid",R+"nominal/pid_mc_weight/pid_friend.root"); t->SetBranchStatus("*",0);
  Int_t run,be,bw,npv,nsv,nps,both,same,vnp,h1,h2; Float_t zdc,vz,mpt,my,k1,e1,f1,k2,e2,f2,r1,r2,vx,vy,rvz,rm,rpt,ry,pid=1;
  auto A=[&](const char*b,void*a){ t->SetBranchStatus(b,1); t->SetBranchAddress(b,a); };
  A("run",&run);A("zdc_rate",&zdc);A("mc_vz",&vz);A("mc_pt",&mpt);A("mc_y",&my);A("bbc_east",&be);A("bbc_west",&bw);A("n_prim_vertices",&npv);A("n_stored_vertices",&nsv);A("n_prim_sum",&nps);
  A("mc_kp_pt",&k1);A("mc_kp_eta",&e1);A("mc_kp_phi",&f1);A("mc_km_pt",&k2);A("mc_km_eta",&e2);A("mc_km_phi",&f2);
  A("rc_both",&both);A("rc_same_vertex",&same);A("rc_kp_vtx_nprim",&vnp);A("rc_kp_nhits_fit",&h1);A("rc_km_nhits_fit",&h2);A("rc_kp_pt",&r1);A("rc_km_pt",&r2);A("rc_kp_vx",&vx);A("rc_kp_vy",&vy);A("rc_kp_vz",&rvz);A("rc_mass",&rm);A("rc_pt",&rpt);A("rc_y",&ry);A("pid_p",&pid);
  TFile*O=new TFile(Form("work/mc_%d.root",part),"RECREATE"); TH1::SetDefaultSumw2();
  TH2D*gz=new TH2D("gen_z","",100,0,1,90,0,TMath::PiOver2()),*gh=new TH2D("gen_h","",100,0,1,90,0,TMath::PiOver2());
  TTree*T=new TTree("t","selected MC pairs"); Float_t w,wh,md,rd; Int_t pat; T->Branch("w",&w);T->Branch("wh",&wh);T->Branch("mpt",&mpt);T->Branch("md",&md);T->Branch("rpt",&rpt);T->Branch("rd",&rd);T->Branch("r1",&r1);T->Branch("r2",&r2);T->Branch("k1",&k1);T->Branch("k2",&k2);T->Branch("rm",&rm);T->Branch("my",&my);T->Branch("ry",&ry);T->Branch("pat",&pat);
  Long64_t N=t->GetEntries(),a=N*part/nparts,b=N*(part+1)/nparts;
  for(Long64_t i=a;i<b;i++){ t->GetEntry(i); if(run==-999) continue; double we=hr->GetBinContent(hr->FindBin(run,zdc))*hv->Interpolate(vz); if(we==0) continue;
    bool den=std::abs(vz+5)<=45&&std::abs(my)<0.5; bool sel=both==1&&same==1&&vnp==2&&nps==2&&npv==nsv&&!(be&&bw)&&h1>=21&&h2>=21&&std::abs(rvz+5)<=45&&std::hypot(vx,vy)<=5&&std::abs(ry)<0.5&&rm>1.00&&rm<1.04;
    if(!den&&!sel) continue; TLorentzVector p,m; p.SetPtEtaPhiM(k1,e1,f1,mK); m.SetPtEtaPhiM(k2,e2,f2,mK); wh=helWeight(p,p+m); md=foldedDphi(k1,k2,mpt);
    if(den){ gz->Fill(mpt,md,we); gh->Fill(mpt,md,we*wh); }
    if(sel){ w=we*pid; rd=foldedDphi(r1,r2,rpt); pat=(be?1:0)+(bw?2:0); T->Fill(); } }
  O->Write(); printf("part %d: %lld read, %lld selected\n",part,b-a,T->GetEntries()); O->Close(); }
