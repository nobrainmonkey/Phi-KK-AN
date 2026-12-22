// Correct A2 for acceptance with the MC. 1: formula of the STAR rho paper (Eq. 9). 2: every pair weighted by 1/eff(pT,dphi). 3: binned in dphi, fit.
#include "a2_common.h"
#include "TF1.h"
struct Bin{ const char*n; double lo,hi; };
const std::vector<Bin> bins={{"0.3-0.9",0.3,0.9},{"0.3-0.5",0.3,0.5},{"0.5-0.7",0.5,0.7},{"0.7-0.9",0.7,0.9}};
const int NP=20,ND=18; const double PH=TMath::PiOver2();
typedef std::function<double(const M&)> FM; typedef std::function<bool(const D&)> FD;
TH1D*tof=0; double te(double p){ return tof->GetBinContent(tof->FindBin(std::min(p,0.99))); }
double sb(double pt,double b){ return pt*std::exp(-b*pt*pt); }
struct Eff{ TH2D*e; TH1D*all; double w2; };
// efficiency = selected(rec pT, rec dphi) / generated(gen pT, gen dphi); f = extra weight / cut on the MC pair; hel = helicity model for both
Eff eff(FM f,bool hel,double b,double lo,double hi){ static int id=0; id++; static TH2D*gz=gen("gen_z"),*gh=gen("gen_h"); TH2D*g=hel?gh:gz; TH2D*n=new TH2D(Form("mN_%d",id),"",NP,0,1,ND,0,PH),*d=new TH2D(Form("mD_%d",id),"",NP,0,1,ND,0,PH); TH1D*n1=new TH1D(Form("eN_%d",id),"",ND,0,PH),*d1=new TH1D(Form("eD_%d",id),"",ND,0,PH);
  for(auto&e:mc()){ double u=e.w*sb(e.mpt,b)*(hel?e.wh:1)*f(e); if(u==0) continue; n->Fill(e.rpt,e.rd,u); if(e.rpt>lo&&e.rpt<=hi) n1->Fill(e.rd,u); }
  for(int i=1;i<=100;i++) for(int j=1;j<=90;j++){ double p=g->GetXaxis()->GetBinCenter(i),q=g->GetYaxis()->GetBinCenter(j),u=g->GetBinContent(i,j)*sb(p,b); d->Fill(p,q,u); if(p>lo&&p<=hi) d1->Fill(q,u); }
  n->Divide(d); n1->Divide(d1); double s=0,c=0; for(int j=1;j<=ND;j++){ s+=n1->GetBinContent(j); c+=n1->GetBinContent(j)*std::cos(2*n1->GetBinCenter(j)); } return {n,n1,2*c/s}; }
double formula(double g,double w){ return (g-w)/(1-g*w/2); } double dform(double g,double w){ return (1-w*w/2)/std::pow(1-g*w/2,2); }
Acc raw(const Bin&b,FD f,double(*bk)(const D&)){ Acc a; for(auto&e:data()) if(e.sign==0&&e.pt>b.lo&&e.pt<=b.hi&&f(e)){ double u=bk(e); if(u) a.add(u,e.c2); } return a; }
Acc cor(const Bin&b,FD f,double(*bk)(const D&),const Eff&E){ Acc a; for(auto&e:data()) if(e.sign==0&&e.pt>b.lo&&e.pt<=b.hi&&f(e)){ double u=bk(e); double ef=E.e->GetBinContent(E.e->FindBin(e.pt,std::min(e.d,PH-1e-6))); if(u&&ef>0) a.add(u/ef,e.c2); } return a; }
double bkNom(const D&e){ return e.win?e.w:-ratioR(e.pt)*e.w; } double bkNone(const D&e){ return e.win?e.w:0; }
double bkNear(const D&e){ return e.win?e.w:(e.m>1.04&&e.m<1.10?-0.444*e.w:0); } double bkFar(const D&e){ return e.win?e.w:(e.m>=1.10?-0.243*e.w:0); }
double bkNoPile(const D&e){ return e.win?1:-ratioR(e.pt); } double bkTight(const D&e){ return e.m>1.01&&e.m<1.03?e.w:(e.win?0:-0.5*ratioR(e.pt)*e.w); }
void a2_corr(){ TFile*T=TFile::Open(kA+"tofeff.root"); tof=(TH1D*)T->Get("tofeff"); double b0=slopeB(); FM one=[](const M&){return 1.;}; FD m2=[](const D&e){return e.pat!=3;};
  int nn=0,nf=0,ns=0; for(auto&e:data()) if(e.sign==0&&e.pt>0.3&&e.pt<=0.9&&e.pat!=3&&!e.win){ ns++; nn+=e.m>1.04&&e.m<1.10; nf+=e.m>=1.10; } printf("sideband counts: all %d, 1.04-1.10 %d, >1.10 %d; R for equal background: near %.3f far %.3f\n",ns,nn,nf,0.1506*ns/nn,0.1506*ns/nf);
  printf("\n%-8s | raw data | w2 of the efficiency | corrected: formula | weights 1/eff | efficiency from helicity model: formula, weights\n","pT");
  for(auto&b:bins){ Eff z=eff(one,false,b0,b.lo,b.hi),h=eff(one,true,b0,b.lo,b.hi); Acc r=raw(b,m2,bkNom),c=cor(b,m2,bkNom,z),ch=cor(b,m2,bkNom,h); printf("%-8s | %+.3f+-%.3f | %+.3f %+.3f | %+.3f+-%.3f | %+.3f+-%.3f | %+.3f, %+.3f+-%.3f\n",b.n,r.a(),r.e(),z.w2,h.w2,formula(r.a(),z.w2),r.e()*dform(r.a(),z.w2),c.a(),c.e(),formula(r.a(),h.w2),ch.a(),ch.e()); }
  // closure: MC pairs of one decay model, corrected with the efficiency of the other
  printf("\nclosure on MC: true lab A2, after correction with the same / the other model's efficiency\n"); for(auto&b:bins){ Eff E[2]={eff(one,false,b0,b.lo,b.hi),eff(one,true,b0,b.lo,b.hi)}; TH2D*g[2]={gen("gen_z"),gen("gen_h")}; for(int k=0;k<2;k++){ double s=0,c=0; for(int i=1;i<=100;i++){ double p=g[k]->GetXaxis()->GetBinCenter(i); if(p<b.lo||p>b.hi) continue; for(int j=1;j<=90;j++){ double u=g[k]->GetBinContent(i,j)*sb(p,b0); s+=u; c+=u*std::cos(2*g[k]->GetYaxis()->GetBinCenter(j)); } } Acc a[2]; for(auto&e:mc()) if(e.rpt>b.lo&&e.rpt<=b.hi) for(int q=0;q<2;q++){ double ef=E[q].e->GetBinContent(E[q].e->FindBin(e.rpt,std::min((double)e.rd,PH-1e-6))); if(ef>0) a[q].add(e.w*sb(e.mpt,b0)*(k?e.wh:1)/ef,std::cos(2*e.rd)); } printf("  %-8s %s true %+.3f | z-eff %+.3f | h-eff %+.3f\n",b.n,k?"helicity ":"beam axis",2*c/s,a[0].a(),a[1].a()); } }
  // robustness, 0.3-0.9
  Bin I=bins[0]; Eff z=eff(one,false,b0,I.lo,I.hi); auto line=[&](const char*n,FD f,double(*bk)(const D&),const Eff&E){ Acc r=raw(I,f,bk),c=cor(I,f,bk,E); printf("  %-38s N %6.1f  raw %+.3f+-%.3f  w2 %+.3f  formula %+.3f+-%.3f  weights %+.3f+-%.3f\n",n,r.y(),r.a(),r.e(),E.w2,formula(r.a(),E.w2),r.e()*dform(r.a(),E.w2),c.a(),c.e()); };
  printf("\nrobustness, 0.3 < pT < 0.9\n"); line("nominal",m2,bkNom,z); line("no background subtraction",m2,bkNone,z); line("sideband 1.04-1.10 only",m2,bkNear,z); line("sideband above 1.10 only",m2,bkFar,z); line("no pileup weight",m2,bkNoPile,z); line("tight mass window 1.01-1.03",m2,bkTight,z);
  TFile*SF=TFile::Open("../../../results/incoherent/output/nominal/pt_shape/pt_shape.root"); double bl=((TParameter<double>*)SF->Get("b_low"))->GetVal(),bh=((TParameter<double>*)SF->Get("b_high"))->GetVal(); line(Form("pT slope lower bound b = %.2f",bl),m2,bkNom,eff(one,false,bl,I.lo,I.hi)); line(Form("pT slope upper bound b = %.2f",bh),m2,bkNom,eff(one,false,bh,I.lo,I.hi)); line("efficiency from helicity model",m2,bkNom,eff(one,true,b0,I.lo,I.hi));
  for(double c:{0.16,0.18,0.20,0.22}) line(Form("both kaons pT > %.2f",c),[c](const D&e){return e.pat!=3&&e.pt1>c&&e.pt2>c;},bkNom,eff([c](const M&e){return e.r1>c&&e.r2>c?1.:0.;},false,b0,I.lo,I.hi));
  line("neither BBC side fired",[](const D&e){return e.pat==0;},bkNom,z); line("one BBC side fired",[](const D&e){return e.pat==1||e.pat==2;},bkNom,z); line("no BBC veto at all",[](const D&){return true;},bkNom,z);
  line(">= 1 kaon TOF matched",[](const D&e){return e.pat!=3&&e.nmatch>=1;},bkNoPile,eff([](const M&e){return 1-(1-te(e.r1))*(1-te(e.r2));},false,b0,I.lo,I.hi)); line("both kaons TOF matched",[](const D&e){return e.pat!=3&&e.nmatch>=2;},bkNoPile,eff([](const M&e){return te(e.r1)*te(e.r2);},false,b0,I.lo,I.hi));
}
