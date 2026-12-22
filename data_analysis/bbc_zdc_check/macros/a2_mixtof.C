// closure of the mixed-event correction on MC for one decay model (0 beam axis, 1 helicity kept) and one TOF condition (0 none, 1 >=1 kaon, 2 both), 0.5 < pT < 0.9
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
const double mK=0.493677,b0=3.395; struct K{ float x,y,z,e; }; K mk(float p,float eta,float f){ K k; k.x=p*std::cos(f); k.y=p*std::sin(f); k.z=p*std::sinh(eta); k.e=std::sqrt(p*p+k.z*k.z+mK*mK); return k; }
double formula(double g,double w){ return (g-w)/(1-g*w/2); }
bool okPair(const K&a,const K&b,double&c2){ double x=a.x+b.x,y=a.y+b.y,p2=x*x+y*y; if(p2<0.25||p2>0.81) return false; double e=a.e+b.e,z=a.z+b.z,m2=e*e-p2-z*z; if(m2<=1.0||m2>=1.04*1.04) return false; if(std::abs(0.5*std::log((e+z)/(e-z)))>=0.5) return false; double qx=a.x-b.x,qy=a.y-b.y; c2=std::cos(2*(std::atan2(y,x)-std::atan2(qy,qx))); return true; }
void a2_mixtof(int m=1,int tof=0){ TFile*T=TFile::Open("work/tofeff.root"); TH1D*h=(TH1D*)T->Get("tofeff"); auto te=[&](double p){ return h->GetBinContent(h->FindBin(std::min(p,0.99))); };
  TChain t("t"); t.Add("work/mix_?.root"); Float_t w,wh,mpt,rpt,p1,e1,f1,p2,e2,f2; t.SetBranchAddress("w",&w);t.SetBranchAddress("wh",&wh);t.SetBranchAddress("mpt",&mpt);t.SetBranchAddress("rpt",&rpt);t.SetBranchAddress("p1",&p1);t.SetBranchAddress("e1",&e1);t.SetBranchAddress("f1",&f1);t.SetBranchAddress("p2",&p2);t.SetBranchAddress("e2",&e2);t.SetBranchAddress("f2",&f2);
  std::vector<K> a,b; std::vector<float> u,pt; for(Long64_t i=0;i<t.GetEntries();i++){ t.GetEntry(i); if(rpt<0.1||rpt>0.98) continue; double s=w*mpt*std::exp(-b0*mpt*mpt)*(m?wh:1); if(tof){ double p=te(p1),q=te(p2); s*=tof==2?p*q:1-(1-p)*(1-q); } if(s<=0) continue; a.push_back(mk(p1,e1,f1)); b.push_back(mk(p2,e2,f2)); u.push_back(s); pt.push_back(rpt); }
  std::vector<float> c(u); size_t n998=size_t(0.998*c.size()); std::nth_element(c.begin(),c.begin()+n998,c.end()); double mx=c[n998]; TRandom3 r(11+10*m+tof); std::vector<int> all,bin; double rs=0,rc=0,q; for(size_t i=0;i<a.size();i++) if(r.Rndm()<u[i]/mx){ all.push_back(i); if(pt[i]>0.5&&pt[i]<0.9) bin.push_back(i); if(okPair(a[i],b[i],q)){ rs++; rc+=q; } }
  FILE*tab=fopen(Form("work/mixtof_%d_%d.dat",m,tof),"w"); // read by a2_fig13.C: decay model, TOF condition, same pT bin, A2
  double g=2*rc/rs; for(int k=0;k<2;k++){ auto&v=k?bin:all; double s=0,cc=0; for(long i=0;i<25000000;i++){ int j=v[r.Integer(v.size())],l=v[r.Integer(v.size())]; if(j!=l&&okPair(a[j],b[l],q)){ s++; cc+=q; } } double w2=2*cc/s; printf("MC true %s  TOF %s  pool %-9s raw %+.3f+-%.3f  mixed w2 %+.3f+-%.3f  corrected %+.3f\n",m?"+0.03":"+0.17",tof==0?"none":tof==1?">=1 ":"both",k?"same bin":"all",g,1.41/std::sqrt(rs),w2,1.41/std::sqrt(s),formula(g,w2)); fprintf(tab,"%d %d %d %+.3f\n",m,tof,k,formula(g,w2)); }
  fclose(tab); }
