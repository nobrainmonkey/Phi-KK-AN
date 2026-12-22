#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include <map>
#include <array>
#include <vector>
#include <algorithm>
#include <cstdio>
// The peripheral hadronic Au+Au sample (TOF kaons, 70-80% central, no N_prim cut): one entry per event, BBC East and West sums with thresholds
void hadronic2(){ TFile*F=TFile::Open("../../../data/kaon_mudst.root"); TTree*t=(TTree*)F->Get("KaonTree"); t->SetBranchStatus("*",0); for(auto b:{"event_bbc_east","event_bbc_west","event_refMult","event_runNumber","event_eventId","event_nPrimaryTracks"}) t->SetBranchStatus(b,1); UShort_t be,bw; Int_t rm,run,ev,np; t->SetBranchAddress("event_bbc_east",&be);t->SetBranchAddress("event_bbc_west",&bw);t->SetBranchAddress("event_refMult",&rm);t->SetBranchAddress("event_runNumber",&run);t->SetBranchAddress("event_eventId",&ev);t->SetBranchAddress("event_nPrimaryTracks",&np);
  TFile*O=new TFile("work/hadronic.root","RECREATE"); TH2D*h=new TH2D("hEW",";East;West",300,0,3000,300,0,3000); int th[5]={0,20,50,100,200}; std::map<int,std::array<std::array<double,5>,5>> m; std::vector<double> ve,vw; int pr=-1,pe=-1; Long64_t n=t->GetEntries(); double N=0; static double tot[5][5]={};
  for(Long64_t i=0;i<n;i++){ t->GetEntry(i); if(run==pr&&ev==pe) continue; pr=run;pe=ev; N++; h->Fill(be,bw); if(ve.size()<1000000){ve.push_back(be);vw.push_back(bw);} auto&a=m[rm]; for(int j=0;j<5;j++){ int k=(be>th[j]?1:0)+(bw>th[j]?2:0); a[j][k]++; a[j][4]++; tot[j][k]++; tot[j][4]++; } }
  printf("events %.0f\n",N); for(int j=0;j<5;j++) printf("  sum > %3d: neither %.6f E only %.5f W only %.5f both %.5f\n",th[j],tot[j][0]/N,tot[j][1]/N,tot[j][2]/N,tot[j][3]/N);
  std::sort(ve.begin(),ve.end());std::sort(vw.begin(),vw.end()); size_t c=ve.size(); printf("  East sum q05 %.0f q10 %.0f median %.0f q90 %.0f | West q05 %.0f q10 %.0f median %.0f q90 %.0f\n",ve[c/20],ve[c/10],ve[c/2],ve[9*c/10],vw[c/20],vw[c/10],vw[c/2],vw[9*c/10]);
  for(auto&p:m) printf("  refMult %d  N %.0f  one side only: >0 %.5f  >20 %.5f  >50 %.5f  >100 %.5f\n",p.first,p.second[0][4],(p.second[0][1]+p.second[0][2])/p.second[0][4],(p.second[1][1]+p.second[1][2])/p.second[1][4],(p.second[2][1]+p.second[2][2])/p.second[2][4],(p.second[3][1]+p.second[3][2])/p.second[3][4]); h->Write(); O->Close(); }
