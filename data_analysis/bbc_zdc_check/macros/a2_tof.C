// kaon TOF matching efficiency in data against kaon pT, from the number of matched tracks (0,1,2) of the phi pairs (EM), and its effect on A2 in the MC
#include "a2_common.h"
const int nT=7; const double te[nT+1]={0,0.18,0.22,0.27,0.32,0.38,0.46,1.0};
int tb(double p){ for(int i=0;i<nT;i++) if(p<te[i+1]) return i; return nT-1; }
void a2_tof(){
  long c[3]={0,0,0},vt=0; std::vector<const D*> s; for(auto&e:data()) if(e.sign==0&&e.win&&e.pt>0.3&&e.pt<0.9&&e.pat!=3){ s.push_back(&e); c[std::min(2,e.nmatch)]++; vt+=(e.tof1||e.tof2); }
  printf("incoherent window pairs %zu: matched tracks 0/1/2 = %ld/%ld/%ld; pairs with a valid TOF time %ld\n",s.size(),c[0],c[1],c[2],vt);
  std::vector<double> ef(nT,0.4); std::vector<double> num,den; for(int it=0;it<500;it++){ num.assign(nT,0); den.assign(nT,0); for(auto*e:s){ int a=tb(e->pt1),b=tb(e->pt2); double p=ef[a],q=ef[b]; den[a]++; den[b]++; if(e->nmatch>=2){ num[a]++; num[b]++; } else if(e->nmatch==1){ double x=p*(1-q),y=q*(1-p),t=x+y; if(t>0){ num[a]+=x/t; num[b]+=y/t; } } } for(int i=0;i<nT;i++) ef[i]=den[i]?num[i]/den[i]:0; }
  printf("kaon TOF matching efficiency (EM)\n"); for(int i=0;i<nT;i++) printf("  %.2f-%.2f  %.3f  +- %.3f  (%.0f tracks)\n",te[i],te[i+1],ef[i],std::sqrt(ef[i]*(1-ef[i])/den[i]),den[i]);
  double exp2=0,exp1=0; for(auto*e:s){ double p=ef[tb(e->pt1)],q=ef[tb(e->pt2)]; exp2+=p*q; exp1+=p*(1-q)+q*(1-p); } printf("closure: expected 1 match %.1f, 2 matches %.1f\n",exp1,exp2);
  TH1D*h=new TH1D("tofeff","",nT,te); for(int i=0;i<nT;i++){ h->SetBinContent(i+1,ef[i]); h->SetBinError(i+1,std::sqrt(ef[i]*(1-ef[i])/den[i])); } TFile O(kA+"tofeff.root","RECREATE"); h->Write(); O.Close();
  struct Bin{ const char*n; double lo,hi; }; std::vector<Bin> bins={{"0.3-0.9",0.3,0.9},{"0.3-0.5",0.3,0.5},{"0.5-0.7",0.5,0.7},{"0.7-0.9",0.7,0.9}};
  printf("\npredicted RAW A2 from MC (z = beam-axis polarised, h = helicity conserving), and data\n%-8s | %-15s %-15s %-15s | data: %-18s %-18s %-18s\n","pT","no TOF  z / h",">=1 TOF z / h","2 TOF  z / h","no TOF",">=1 matched","2 matched");
  for(auto&b:bins){ Acc a[3][2],d[3]; for(auto&e:mc()) if(e.rpt>b.lo&&e.rpt<=b.hi){ double u=e.w*shape(e.mpt),c=std::cos(2*e.rd),p=ef[tb(e.r1)],q=ef[tb(e.r2)]; double f[3]={1,1-(1-p)*(1-q),p*q}; for(int k=0;k<3;k++){ a[k][0].add(u*f[k],c); a[k][1].add(u*f[k]*e.wh,c); } }
    for(auto&e:data()) if(e.sign==0&&e.pat!=3&&e.pt>b.lo&&e.pt<=b.hi) for(int k=0;k<3;k++) if(e.nmatch>=k) d[k].add(e.win?(k?1:e.w):-ratioR(e.pt)*(k?1:e.w),e.c2);
    printf("%-8s |",b.n); for(int k=0;k<3;k++) printf(" %+.3f %+.3f  ",a[k][0].a(),a[k][1].a()); printf("|"); for(int k=0;k<3;k++) printf(" %+.3f+-%.3f (%.0f)",d[k].a(),d[k].e(),d[k].y()); printf("\n"); }
}
