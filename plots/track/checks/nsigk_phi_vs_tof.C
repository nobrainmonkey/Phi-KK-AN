// Check (read-only): mean nSigmaKaon of kaons from phi decays (tag and probe, kaon_phi.C) against the
// TOF-identified kaons (kaon_tof.C, the nominal calibration) per momentum bin, and their difference in
// standard deviations. Reads the ROOT outputs of the two plot macros; writes nothing.
#include "TFile.h"
#include "TH1D.h"
#include <cmath>
#include <cstdio>

void nsigk_phi_vs_tof(){
  TFile*fphi=TFile::Open("../PID/phi/nsigmakaon_phi_mean_vs_p.root");
  TFile*ftof=TFile::Open("../PID/nsigmakaon_mean_vs_p.root");
  TH1D*hphi=(TH1D*)fphi->Get("hMeanNSigmaKaonPhi");
  TH1D*hn=(TH1D*)fphi->Get("hNKaonPhi");
  TH1D*htof=(TH1D*)ftof->Get("hMeanNSigmaKaon");
  printf("p [GeV/c]     N_K(phi)  <nsK> phi kaons     <nsK> TOF kaons     diff/sigma\n");
  int agree=0,n=0;
  for(int b=1;b<=hphi->GetNbinsX();b++){
    if(hphi->GetBinError(b)<=0) continue;
    double p=hphi->GetBinCenter(b);
    int bt=htof->FindBin(p);
    double d=hphi->GetBinContent(b)-htof->GetBinContent(bt);
    double s=std::hypot(hphi->GetBinError(b),htof->GetBinError(bt));
    printf("%.1f-%.1f   %8.1f   %6.3f +- %.3f     %6.3f +- %.3f      %+5.2f\n",hphi->GetBinLowEdge(b),hphi->GetBinLowEdge(b+1),
           hn->GetBinContent(b),hphi->GetBinContent(b),hphi->GetBinError(b),htof->GetBinContent(bt),htof->GetBinError(bt),d/s);
    n++; if(std::abs(d/s)<2) agree++;
  }
  printf("bins with |diff| < 2 sigma: %d of %d\n",agree,n);
}
