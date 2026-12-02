// Check (read-only): range of the ZDC coincidence rate of the analyzed zdcmb events (hAllEventZDCCoincidenceRate,
// the histogram of all_bbc_zdc_coin.pdf), the fraction of events between 1.5 and 5.0 kHz, and the implied mean time
// between collisions at those rates.
#include "TFile.h"
#include "TH1.h"
#include <cstdio>

void zdc_rate_range(){
  TFile*f=TFile::Open("../../../data/phi-kk-mudst.root");
  TH1*h=(TH1*)f->Get("hAllEventZDCCoincidenceRate");
  int nb=h->GetNbinsX();
  int first=0,last=0;
  for(int b=1;b<=nb;b++) if(h->GetBinContent(b)>0){ if(!first) first=b; last=b; }
  double all=h->Integral(0,nb+1);
  printf("events %.0f (bin width %g Hz), underflow %g, overflow %g\n",all,h->GetBinWidth(1),h->GetBinContent(0),h->GetBinContent(nb+1));
  printf("first filled bin %.0f-%.0f Hz, last filled bin %.0f-%.0f Hz\n",h->GetBinLowEdge(first),h->GetBinLowEdge(first+1),
         h->GetBinLowEdge(last),h->GetBinLowEdge(last+1));
  // range containing all but 1e-4 of the events on each side
  double c=0,lo=0,hi=0;
  for(int b=1;b<=nb;b++){ c+=h->GetBinContent(b); if(!lo&&c>1e-4*all) lo=h->GetBinLowEdge(b); if(!hi&&c>(1-1e-4)*all) hi=h->GetBinLowEdge(b+1); }
  printf("0.01%% and 99.99%% quantiles: %.0f Hz, %.0f Hz\n",lo,hi);
  double in=h->Integral(h->FindBin(1500.+1e-6),h->FindBin(5000.-1e-6));
  printf("fraction of events with 1.5 <= R_ZDC < 5.0 kHz: %.4f\n",in/all);
  printf("1/R at 5.0 kHz: %.0f us, at 1.5 kHz: %.0f us\n",1e6/5000.,1e6/1500.);
}
