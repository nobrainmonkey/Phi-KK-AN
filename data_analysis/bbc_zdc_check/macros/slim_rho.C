// slim rho tuple: everything needed for the BBC study, no cut beyond the tuple's own (N_prim==2, same vertex)
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
void slim_rho(){
  TFile*F=TFile::Open("../../../data/rho_pipi_mudst.root");
  TFile*O=new TFile("work/rho_slim.root","RECREATE"); TTree*T=new TTree("t","rho slim");
  Int_t sign,ntof,run,evt,nvtx; UInt_t nprim,nglob; UShort_t be,bw,se,sw,ze,zw,tm,nh1,nh2,hz,ncm,nw,ne,trg; Double_t m,pt,y,phi,vx,vy,vz,p1,p2,k1,k2,e1,e2,x2ee,x2kk,rate,re,rw,pt1,pt2,eta1,eta2; Float_t zvz; Int_t sh;
  T->Branch("sign",&sign);T->Branch("m",&m);T->Branch("pt",&pt);T->Branch("y",&y);T->Branch("phi",&phi);T->Branch("vx",&vx);T->Branch("vy",&vy);T->Branch("vz",&vz);
  T->Branch("nsp1",&p1);T->Branch("nsp2",&p2);T->Branch("x2ee",&x2ee);T->Branch("x2kk",&x2kk);T->Branch("ntof",&ntof);T->Branch("nprim",&nprim);T->Branch("nglob",&nglob);T->Branch("nvtx",&nvtx);
  T->Branch("be",&be);T->Branch("bw",&bw);T->Branch("se",&se);T->Branch("sw",&sw);T->Branch("ze",&ze);T->Branch("zw",&zw);T->Branch("tofmult",&tm);T->Branch("rate",&rate);T->Branch("rateE",&re);T->Branch("rateW",&rw);T->Branch("haszdc",&hz);
  T->Branch("nh1",&nh1);T->Branch("nh2",&nh2);T->Branch("pt1",&pt1);T->Branch("pt2",&pt2);T->Branch("eta1",&eta1);T->Branch("eta2",&eta2);T->Branch("run",&run);T->Branch("evt",&evt);T->Branch("samehalf",&sh);
  for(int s=0;s<2;s++){ TString p=s?"ls":"uls"; TTree*t=(TTree*)F->Get(p+"_data"); t->SetBranchStatus("*",0);
    auto A=[&](const char*b,void*a){ TString n=p+b; t->SetBranchStatus(n,1); t->SetBranchAddress(n,a); };
    A("_phi_mass",&m);A("_phi_pt",&pt);A("_phi_rapidity",&y);A("_phi_azimuthal_angle",&phi);A("_pair_event_vx",&vx);A("_pair_event_vy",&vy);A("_pair_event_vz",&vz);A("_kaon1_nsigma_pion",&p1);A("_kaon2_nsigma_pion",&p2);A("_phi_x2ee",&x2ee);A("_phi_x2kk",&x2kk);
    A("_pair_n_tof_matched",&ntof);A("_pair_event_n_primary_tracks",&nprim);A("_pair_event_n_global_tracks",&nglob);A("_pair_event_nvtx",&nvtx);A("_pair_BBC_Veto_East",&be);A("_pair_BBC_Veto_West",&bw);A("_pair_BBC_Small_East",&se);A("_pair_BBC_Small_West",&sw);A("_pair_ZDC_UA_East",&ze);A("_pair_ZDC_UA_West",&zw);A("_pair_TofMult",&tm);
    A("_pair_ZDC_CoincidenceRate",&rate);A("_pair_ZDC_EastRate",&re);A("_pair_ZDC_WestRate",&rw);A("_pair_has_zdc_data",&hz);A("_kaon1_nhits",&nh1);A("_kaon2_nhits",&nh2);A("_kaon1_pt",&pt1);A("_kaon2_pt",&pt2);A("_kaon1_eta",&eta1);A("_kaon2_eta",&eta2);A("_pair_run_number",&run);A("_pair_event_number",&evt);A("_pair_vertex_n_cross_cm",&ncm);A("_pair_vertex_n_tpc_west_only",&nw);A("_pair_vertex_n_tpc_east_only",&ne);
    sign=s; Long64_t n=t->GetEntries(); for(Long64_t i=0;i<n;i++){ t->GetEntry(i); sh=!(ncm>0||(nw>0&&ne>0)); O->cd(); T->Fill(); } printf("%s %lld\n",p.Data(),n); }
  O->cd(); T->Write(); O->Close();
}
