// Check (read-only): UPC-like vertices of data/phi-kk-mudst-vz.root in |Vz| intervals: core (Vr < 1.5 cm),
// ring (3 < Vr < 5 cm, the beam pipe) and 1.8 < Vr < 2.4 cm; Vr spectra at small and large |Vz|.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TString.h"
#include <cstdio>

void vr_ring(){
  TFile*f=TFile::Open("../../../data/phi-kk-mudst-vz.root");
  TTree*t=(TTree*)f->Get("vz_data");
  // UPC-like: either-side veto (bits 1,2 of lastDSM1 zero), two primary tracks on the vertex
  TString sel="vertex_position_valid";
  const int nz=6; double zlo[nz]={0,25,50,75,100,150}, zhi[nz]={25,50,75,100,150,200};
  printf("|Vz| range    core(Vr<1.5)  ring(3<Vr<5)  gap(1.8<Vr<2.4)  ring/core\n");
  for(int i=0;i<nz;i++){
    TString s=sel+Form(" && abs(vertex_vz)>=%g && abs(vertex_vz)<%g",zlo[i],zhi[i]);
    double core=t->GetEntries(s+" && vertex_vr<1.5");
    double r=t->GetEntries(s+" && vertex_vr>3 && vertex_vr<5");
    double g=t->GetEntries(s+" && vertex_vr>1.8 && vertex_vr<2.4");
    printf("%5.0f-%5.0f  %10.0f  %10.0f  %10.0f  %8.3f\n",zlo[i],zhi[i],core,r,g,r/core);
  }
  // peak position of Vr in 2.5-6 for small and large |Vz|
  TH1D*h1=new TH1D("h1","",70,0,7); TH1D*h2=new TH1D("h2","",70,0,7);
  t->Draw("vertex_vr>>h1",sel+" && abs(vertex_vz)<50","goff");
  t->Draw("vertex_vr>>h2",sel+" && abs(vertex_vz)>100","goff");
  for(int b=1;b<=70;b++) printf("%4.1f %8.0f %8.0f\n",h1->GetBinCenter(b),h1->GetBinContent(b),h2->GetBinContent(b));
}
