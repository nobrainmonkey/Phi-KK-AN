// Check (read-only): momentum distribution of the TOF-identified kaons of the nSigmaKaon calibration
// (|nSigmaKaon| < 5, 0.22 < m^2 < 0.27 GeV^2/c^4, as in kaon_tof.C and results/*/step02) in the first
// calibration bin, 0.1 < p < 0.2 GeV/c: lowest momentum and counts per 10 MeV/c.
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <vector>

void tof_kaon_low_p(){
  TFile*f=TFile::Open("../../../data/kaon_mudst.root");
  TTree*t=(TTree*)f->Get("KaonTree");
  std::vector<double>*pt=nullptr,*eta=nullptr,*nsk=nullptr,*m2=nullptr;
  t->SetBranchStatus("*",0);
  for(const char*b:{"track_pt","track_eta","track_nSigmaKaon","track_m2"}) t->SetBranchStatus(b,1);
  t->SetBranchAddress("track_pt",&pt); t->SetBranchAddress("track_eta",&eta);
  t->SetBranchAddress("track_nSigmaKaon",&nsk); t->SetBranchAddress("track_m2",&m2);
  long cnt[10]={0}; double pmin=1e9; long nfirst=0;
  for(Long64_t e=0;e<t->GetEntries();e++){
    t->GetEntry(e);
    for(size_t i=0;i<pt->size();i++){
      if(std::abs((*nsk)[i])>=5) continue;
      if((*m2)[i]<=0.22||(*m2)[i]>=0.27) continue;
      double p=(*pt)[i]*std::cosh((*eta)[i]);
      if(p<0.1||p>=0.2) continue;
      nfirst++; if(p<pmin) pmin=p;
      cnt[int((p-0.1)/0.01)]++;
    }
  }
  printf("TOF kaons with 0.1 <= p < 0.2 GeV/c: %ld, lowest p = %.4f GeV/c\n",nfirst,pmin);
  for(int i=0;i<10;i++) printf("  %.2f-%.2f GeV/c: %ld\n",0.1+0.01*i,0.11+0.01*i,cnt[i]);
}
