// Shared by the A2 macros. A2 = 2<cos 2dphi>, dphi between P=p1+p2 and Q=p1-p2 (transverse, lab).
#ifndef A2C
#define A2C
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include "TMath.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include <functional>
const TString kA="work/";
struct D{ Int_t sign,tof1,tof2,samehalf,run,nmatch; UShort_t be,bw; Double_t m,pt,y,pt1,pt2,eta1,eta2,x2kk,x2pipi,w; double d,c2; int pat; bool win; };
struct M{ Float_t w,wh,mpt,md,rpt,rd,r1,r2,k1,k2,rm,my,ry; Int_t pat; };
inline double fold(double p1,double p2,double P){ double q2=2*p1*p1+2*p2*p2-P*P; if(q2<=0||P<=0) return 0; double c=std::abs(p1*p1-p2*p2)/(P*std::sqrt(q2)); return std::acos(std::min(1.,c)); }
inline double ratioR(double pt){ return pt<0.1?0.0980:pt<0.3?0.0719:0.1506; }       // sideband ratio of the chain, per pT region
inline bool selD(const D&e){ return e.pt<0.1 ? e.x2kk<=15 : (e.x2kk<=10&&e.x2pipi>=15); }
inline const std::vector<D>& data(){ static std::vector<D> v; if(v.size()) return v; TFile*F=TFile::Open(kA+"phi.root"); TTree*t=(TTree*)F->Get("t"); D e; 
  t->SetBranchAddress("sign",&e.sign);t->SetBranchAddress("tof1",&e.tof1);t->SetBranchAddress("tof2",&e.tof2);t->SetBranchAddress("samehalf",&e.samehalf);t->SetBranchAddress("run",&e.run);t->SetBranchAddress("nmatch",&e.nmatch);t->SetBranchAddress("be",&e.be);t->SetBranchAddress("bw",&e.bw);t->SetBranchAddress("m",&e.m);t->SetBranchAddress("pt",&e.pt);t->SetBranchAddress("y",&e.y);t->SetBranchAddress("pt1",&e.pt1);t->SetBranchAddress("pt2",&e.pt2);t->SetBranchAddress("eta1",&e.eta1);t->SetBranchAddress("eta2",&e.eta2);t->SetBranchAddress("x2kk",&e.x2kk);t->SetBranchAddress("x2pipi",&e.x2pipi);t->SetBranchAddress("w",&e.w);
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); e.d=fold(e.pt1,e.pt2,e.pt); e.c2=std::cos(2*e.d); e.pat=(e.be?1:0)+(e.bw?2:0); e.win=e.m>1.00&&e.m<1.04; if(selD(e)) v.push_back(e); } F->Close(); return v; }
inline const std::vector<M>& mc(){ static std::vector<M> v; if(v.size()) return v; TChain t("t"); t.Add(kA+"mc_?.root"); M e; t.SetBranchAddress("w",&e.w);t.SetBranchAddress("wh",&e.wh);t.SetBranchAddress("mpt",&e.mpt);t.SetBranchAddress("md",&e.md);t.SetBranchAddress("rpt",&e.rpt);t.SetBranchAddress("rd",&e.rd);t.SetBranchAddress("r1",&e.r1);t.SetBranchAddress("r2",&e.r2);t.SetBranchAddress("k1",&e.k1);t.SetBranchAddress("k2",&e.k2);t.SetBranchAddress("rm",&e.rm);t.SetBranchAddress("my",&e.my);t.SetBranchAddress("ry",&e.ry);t.SetBranchAddress("pat",&e.pat); Long64_t n=t.GetEntries(); v.reserve(n); for(Long64_t i=0;i<n;i++){ t.GetEntry(i); v.push_back(e); } return v; }
inline TH2D* gen(const char*n){ TH2D*s=0; for(int p=0;p<10;p++){ TFile*F=TFile::Open(kA+Form("mc_%d.root",p)); TH2D*h=(TH2D*)F->Get(n); if(!s){ s=(TH2D*)h->Clone(TString(n)+"_sum"); s->SetDirectory(0);} else s->Add(h); F->Close(); } return s; }
inline double slopeB(){ static double b=-1; if(b<0){ TFile*F=TFile::Open("../../../results/incoherent/output/nominal/pt_shape/pt_shape.root"); b=((TParameter<double>*)F->Get("best_b"))->GetVal(); F->Close(); } return b; }
inline double shape(double pt){ return pt*std::exp(-slopeB()*pt*pt); }                // generated pT weight of the incoherent chain
struct Acc{ double s=0,sc=0,s2=0,s2c=0,s2cc=0; long n=0; void add(double u,double c){ s+=u; sc+=u*c; s2+=u*u; s2c+=u*u*c; s2cc+=u*u*c*c; n++; }
  double a() const { return s?2*sc/s:0; } double e() const { if(!s) return 0; double m=sc/s; return 2*std::sqrt(std::max(0.,s2cc-2*m*s2c+m*m*s2))/std::abs(s); } double y() const { return s; } double ye() const { return std::sqrt(s2);} };
#endif
