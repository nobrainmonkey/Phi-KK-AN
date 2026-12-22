#include "common.h"
// which side fires against the pair rapidity, |y| < 1 (only-East and only-West shares)
void g_y(){ const int NY=8; const int NP=2; const char*rn[3]={"coherent","intermediate","incoherent"}; static double N[3][NY][4],V[3][NY][4],P[NP*2][4],Q[NP*2][4]; double Rr[3]={0.0980,0.0719,0.1506};
  loop(true,[&](const Ev&e){ if(!rhoSel(e,1.0)||!rhoWin(e)) return; int r=e.pt<=0.1?0:e.pt<=0.3?1:e.pt<0.9?2:-1; if(r<0) return; int i=(int)((e.y+1)/0.25); if(i<0||i>=NY) return; N[r][i][e.pat]+=e.sign?-1:1;V[r][i][e.pat]++; });
  loop(false,[&](const Ev&e){ if(e.sign||!eventCuts(e,1.0)||e.nh1<20||e.nh2<20||e.m<=2*0.493677||e.m>=1.2||e.pt<=0.3||e.pt>=0.9||e.x2kk>10||e.x2pipi<15) return; bool in=e.m>1.00&&e.m<1.04; double w=in?e.w:-Rr[2]*e.w; int i=(int)((e.y+1)/0.5); if(i<0||i>=4) return; P[i][e.pat]+=w;Q[i][e.pat]+=w*w; });
  FILE*T=fopen("work/n_y.txt","w"); fprintf(T,"# share of events in which only East / only West fired, by pair rapidity\n# sample region ylo yhi  Eonly err  Wonly err\n");
  for(int r=0;r<3;r++) for(int i=0;i<NY;i++){ double*d=N[r][i],*v=V[r][i]; Val a=frac(d[1],v[1],d[0]+d[2]+d[3],v[0]+v[2]+v[3]),b=frac(d[2],v[2],d[0]+d[1]+d[3],v[0]+v[1]+v[3]); fprintf(T,"rho %d %.2f %.2f %.4f %.4f %.4f %.4f\n",r,-1+0.25*i,-0.75+0.25*i,a.v,a.e,b.v,b.e); }
  for(int i=0;i<4;i++){ double*d=P[i],*v=Q[i]; Val a=frac(d[1],v[1],d[0]+d[2]+d[3],v[0]+v[2]+v[3]),b=frac(d[2],v[2],d[0]+d[1]+d[3],v[0]+v[1]+v[3]); fprintf(T,"phi 2 %.2f %.2f %.4f %.4f %.4f %.4f\n",-1+0.5*i,-0.5+0.5*i,a.v,a.e,b.v,b.e); } fclose(T);
  // sign convention: +eta must be the West TPC
  TFile*F=TFile::Open("../../../data/rho_pipi_mudst.root"); TTree*t=(TTree*)F->Get("uls_data"); Long64_t n=200000; printf("tracks with eta>0.3: vertices with both tracks West-only %lld, East-only %lld\n",t->GetEntries("Entry$<200000&&uls_kaon1_eta>0.3&&uls_kaon2_eta>0.3&&uls_pair_vertex_n_tpc_west_only==2"),t->GetEntries("Entry$<200000&&uls_kaon1_eta>0.3&&uls_kaon2_eta>0.3&&uls_pair_vertex_n_tpc_east_only==2")); }
