#include "common.h"
// East against West BBC amplitude for hadronic Au+Au (70-80%) and for incoherent rho0; bin 1 = quiet
void g_map(){ const int NB=9; double ed[NB+1]={0,20,40,80,160,320,640,1280,2560,1e9}; auto b=[&](double x){ if(x<20) return 1; for(int i=1;i<NB;i++) if(x<ed[i+1]) return i+1; return NB; };
  TFile*O=new TFile("work/g_map.root","RECREATE"); const char*nm[4]={"had","rhoinc","rhocoh","phiinc"}; TH2D*h[4]; for(int i=0;i<4;i++) h[i]=new TH2D(nm[i],"",NB,0,NB,NB,0,NB);
  TFile*H=TFile::Open("work/hadronic.root"); TH2D*q=(TH2D*)H->Get("hEW"); for(int i=0;i<=q->GetNbinsX()+1;i++) for(int j=0;j<=q->GetNbinsY()+1;j++){ double c=q->GetBinContent(i,j); if(c) h[0]->Fill(b(q->GetXaxis()->GetBinLowEdge(i)+1)-0.5,b(q->GetYaxis()->GetBinLowEdge(j)+1)-0.5,c); }
  loop(true,[&](const Ev&e){ if(!rhoSel(e)||!rhoWin(e)) return; int k=e.pt<=0.1?2:(e.pt>0.3&&e.pt<0.9)?1:-1; if(k>0) h[k]->Fill(b(e.se)-0.5,b(e.sw)-0.5,e.sign?-1:1); });
  loop(false,[&](const Ev&e){ if(e.sign||!phiBase(e)||e.pt<=0.3||e.pt>=0.9||e.x2kk>10||e.x2pipi<15||e.m<=1.00||e.m>=1.04) return; h[3]->Fill(b(e.se)-0.5,b(e.sw)-0.5); });
  for(int i=0;i<4;i++){ double t=h[i]->Integral(),n=h[i]->GetBinContent(1,1),E=h[i]->Integral(2,NB,1,1),W=h[i]->Integral(1,1,2,NB),B=h[i]->Integral(2,NB,2,NB); printf("%s total %.0f neither %.4f Eonly %.4f Wonly %.4f both %.4f\n",nm[i],t,n/t,E/t,W/t,B/t); } O->Write(); O->Close(); }
