// Check (read-only): momenta of the kaons of the 54 coherent mass-window pairs (chain data skim, nominal):
// fraction below 0.2 GeV/c, largest momentum, mean pT; and the pseudorapidity of a decay kaon emitted
// transverse to the beam in the rest frame of a phi with pT = 0 at y = 0.5 (PDG masses).
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>

void coherent_kaon_momenta(){
  TFile*f=TFile::Open("../../../results/coherent/output/nominal/data_skim/skim.root");
  TTree*t=(TTree*)f->Get("uls");
  double pt1,pt2,eta1,eta2; int win;
  t->SetBranchAddress("kaon1_pt",&pt1); t->SetBranchAddress("kaon2_pt",&pt2);
  t->SetBranchAddress("kaon1_eta",&eta1); t->SetBranchAddress("kaon2_eta",&eta2);
  t->SetBranchAddress("in_window",&win);
  int n=0,below02=0,below03=0; double pmax=0,sumpt=0;
  for(Long64_t e=0;e<t->GetEntries();e++){
    t->GetEntry(e); if(!win) continue;
    double pts[2]={pt1,pt2},etas[2]={eta1,eta2};
    for(int k=0;k<2;k++){
      double p=pts[k]*std::cosh(etas[k]);
      n++; sumpt+=pts[k]; if(p<0.2) below02++; if(p<0.3) below03++; if(p>pmax) pmax=p;
    }
  }
  printf("coherent window tracks: %d; p < 0.2 GeV/c: %d (%.2f); p < 0.3 GeV/c: %d; largest p = %.3f GeV/c; mean pT = %.3f GeV/c\n",
         n,below02,double(below02)/n,below03,pmax,sumpt/n);
  const double mphi=1.019461, mk=0.493677;
  double ps=std::sqrt(mphi*mphi/4-mk*mk), es=mphi/2;
  double pz=es*std::sinh(0.5);
  printf("p* = %.1f MeV/c; m_phi - 2 m_K = %.1f MeV/c^2; kaon at 90 deg in the rest frame, phi at y = 0.5: eta = %.2f\n",
         1000*ps,1000*(mphi-2*mk),std::asinh(pz/ps));
}
