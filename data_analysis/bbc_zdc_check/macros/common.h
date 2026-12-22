// Shared definitions of the BBC-mode-2 study. Everything is read from rho_slim.root / phi_slim.root
// (slim copies of data/rho_pipi_mudst.root and data/phi-kk-mudst.root, made by slim_rho.C / slim_phi.C).
#ifndef COMMON_H
#define COMMON_H
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include "TMath.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include <functional>
const TString kDir="work/";
const TString kRes="../../../results/";
// BBC pattern of an event: 0 neither side, 1 East only, 2 West only, 3 both sides
inline int pattern(int be,int bw){ return (be?1:0)+(bw?2:0); }
struct Ev{ // one pair (rho or phi tuple)
  Int_t sign,ntof,run,evt,nvtx,samehalf; UInt_t nprim,nglob; UShort_t be,bw,se,sw,ze,zw,tofmult,nh1,nh2,haszdc;
  Double_t m,pt,y,phi,vx,vy,vz,nsp1,nsp2,x2ee,x2kk,x2pipi,rate,pt1,pt2,eta1,eta2; double w; int pat; };
inline void loop(bool isRho,std::function<void(const Ev&)> f){
  TFile*F=TFile::Open(kDir+(isRho?"rho_slim.root":"phi_slim.root")); TTree*t=(TTree*)F->Get("t"); static Ev e; e=Ev();
  auto A=[&](const char*n,void*a){ t->SetBranchAddress(n,a); };
  A("sign",&e.sign);A("run",&e.run);A("evt",&e.evt);A("nvtx",&e.nvtx);A("samehalf",&e.samehalf);A("nprim",&e.nprim);A("nglob",&e.nglob);A("be",&e.be);A("bw",&e.bw);A("se",&e.se);A("sw",&e.sw);A("ze",&e.ze);A("zw",&e.zw);A("tofmult",&e.tofmult);A("nh1",&e.nh1);A("nh2",&e.nh2);A("haszdc",&e.haszdc);
  A("m",&e.m);A("pt",&e.pt);A("y",&e.y);A("phi",&e.phi);A("vx",&e.vx);A("vy",&e.vy);A("vz",&e.vz);A("x2ee",&e.x2ee);A("x2kk",&e.x2kk);A("rate",&e.rate);A("pt1",&e.pt1);A("pt2",&e.pt2);A("eta1",&e.eta1);A("eta2",&e.eta2);
  if(isRho){A("nsp1",&e.nsp1);A("nsp2",&e.nsp2);A("ntof",&e.ntof);} else A("x2pipi",&e.x2pipi);   // the phi tuple has no TOF-match counter
  // pileup (in-time) weight of the phi pairs, from the chain (incoherent, no BBC veto)
  TFile*W=TFile::Open(kRes+"incoherent/output/no_bbc_veto/pileup_weight/pileup_weight.root"); TH1D*h=(TH1D*)W->Get("w_same_half"); h->SetDirectory(0); W->Close();
  Long64_t n=t->GetEntries(); for(Long64_t i=0;i<n;i++){ t->GetEntry(i); e.w=e.samehalf?h->GetBinContent(h->FindBin(std::abs(e.vz+5))):1; e.pat=pattern(e.be,e.bw); f(e); }
  F->Close(); }
inline bool eventCuts(const Ev&e,double ymax=0.5){ return e.nprim==2&&std::abs(e.vz+5)<=45&&std::hypot(e.vx,e.vy)<=5&&std::abs(e.y)<ymax; }
inline bool rhoSel(const Ev&e,double ymax=0.5){ return eventCuts(e,ymax)&&e.ntof>=1&&std::abs(e.nsp1)<3&&std::abs(e.nsp2)<3; }
inline bool rhoWin(const Ev&e){ return e.m>0.60&&e.m<0.95; }
// phi selection of the chain in the three regions: chi2_KK <= 15 coherent, <= 10 elsewhere; chi2_pipi >= 15 except coherent (cuts.h)
inline bool phiBase(const Ev&e){ return eventCuts(e)&&e.nh1>=20&&e.nh2>=20; }
// fraction a/(a+b) of two independent yields
struct Val{double v,e;};
inline Val frac(double a,double va,double b,double vb){ double s=a+b; if(s<=0) return {0,0}; return {a/s,std::sqrt(b*b*va+a*a*vb)/(s*s)}; }
#endif
