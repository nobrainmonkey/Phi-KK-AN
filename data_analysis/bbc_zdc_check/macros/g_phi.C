#include "common.h"
#include "TGraphAsymmErrors.h"
// phi: pass fraction in pT bins and regions, and the mass spectra by BBC pattern
void g_phi(){ std::vector<double> ed={0,0.1,0.3,0.525,0.675,0.9}; std::vector<std::pair<double,double>> bins; for(size_t i=0;i+1<ed.size();i++) bins.push_back({ed[i],ed[i+1]}); bins.push_back({0.3,0.9}); int NB=bins.size();
  std::vector<std::array<double,4>> W(NB),W2(NB),O(NB),O2(NB),Nw(NB),L(NB); for(auto*v:{&W,&W2,&O,&O2,&Nw,&L}) for(auto&x:*v) x.fill(0);
  TFile*F=new TFile("work/g_phi.root","RECREATE"); TH1D*h[2][2][3]; for(int r=0;r<2;r++) for(int s=0;s<2;s++) for(int k=0;k<3;k++){ h[r][s][k]=new TH1D(Form("m_%s_%s_%d",r?"inc":"int",s?"ls":"uls",k),"",40,0.98,1.14); h[r][s][k]->Sumw2(); }
  loop(false,[&](const Ev&e){ if(!phiBase(e)||e.m<=2*0.493677||e.m>=1.2) return; bool coh=e.pt<=0.1; if(e.x2kk>(coh?15:10)||(!coh&&e.x2pipi<15)) return; int k=e.pat==0?0:e.pat==3?2:1; if(e.pt>0.1&&e.pt<0.9) h[e.pt>0.3?1:0][e.sign][k]->Fill(e.m); bool in=e.m>1.00&&e.m<1.04;
    for(int i=0;i<NB;i++) if(e.pt>bins[i].first&&e.pt<=bins[i].second&&e.pt<0.9){ if(e.sign){ if(in) L[i][e.pat]++; continue; } if(in){Nw[i][e.pat]++;W[i][e.pat]+=e.w;W2[i][e.pat]+=e.w*e.w;} else {O[i][e.pat]+=e.w;O2[i][e.pat]+=e.w*e.w;} } });
  FILE*T=fopen("work/n_phi.txt","w"); fprintf(T,"# phi -> KK, chain selection, in-time weighted, S = W_win - R W_out with the no-veto R of each region (0.0980, 0.0719, 0.1506)\n# ptlo pthi  pass1 err  pass2 err  | S: neither, one side, both (err) | window pairs neither E W both | LS window pairs\n");
  for(int i=0;i<NB;i++){ double R=bins[i].second<0.11?0.0980:bins[i].second<0.31?0.0719:0.1506,S[4],V[4],s=0; for(int k=0;k<4;k++){S[k]=W[i][k]-R*O[i][k];V[k]=W2[i][k]+R*R*O2[i][k];s+=S[k];} Val a=frac(S[0],V[0],s-S[0],V[1]+V[2]+V[3]),b=frac(s-S[3],V[0]+V[1]+V[2],S[3],V[3]);
    fprintf(T,"%.3f %.3f  %.4f %.4f  %.4f %.4f  | %.1f %.1f  %.1f %.1f  %.1f %.1f | %.0f %.0f %.0f %.0f | %.0f %.0f %.0f %.0f\n",bins[i].first,bins[i].second,a.v,a.e,b.v,b.e,S[0],sqrt(V[0]),S[1]+S[2],sqrt(V[1]+V[2]),S[3],sqrt(V[3]),Nw[i][0],Nw[i][1],Nw[i][2],Nw[i][3],L[i][0],L[i][1],L[i][2],L[i][3]); }
  fclose(T); F->Write(); F->Close(); }
