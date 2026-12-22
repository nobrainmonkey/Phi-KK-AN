// eps_BBC(pT) of rho0 -> pi pi with the background taken out.
// Same sample and pion cuts as step 08 of the chain (data/rho_pipi_upcdst.root). In every pT bin the pairs that
// pass and that fail the veto are fitted together: one common Soding shape (the chain's function; Gamma_rho, M_omega,
// Gamma_omega fixed to the PDG as in results/intermediate/check_bbc_ls.C), eps = pass/(pass+fail) is a fit parameter.
// Raw counts, Poisson likelihood, like-sign mean profiled bin by bin.
//   model 0: ULS = S + (1+alpha) * LS   (data-driven remnant)      model 1: ULS = S + LS + line
#include "TFile.h"
#include "TH1D.h"
#include "TTree.h"
#include "TString.h"
#include "TMath.h"
#include "Math/Factory.h"
#include "Math/Functor.h"
#include "Math/Minimizer.h"
#include <complex>
#include <cstdio>
#include <memory>
#include <vector>
const double kPi=0.13957, GR=0.1474, MW=0.78266, GW=0.00868; const int NM=60; const double LO=0.60, HI=1.20;
typedef std::complex<double> C;
double shapeAt(double M,double Mr,double rB,double rC,double ph){ double Gr=GR*(Mr/M)*pow((M*M-4*kPi*kPi)/(Mr*Mr-4*kPi*kPi),1.5),Gw=GW*(MW/M)*pow((M*M-9*kPi*kPi)/(MW*MW-9*kPi*kPi),1.5),Gwpp=0.0153*GW*(MW/M)*pow((M*M-4*kPi*kPi)/(MW*MW-4*kPi*kPi),1.5);
  return std::norm(std::sqrt(M*Mr*Gr)/C(M*M-Mr*Mr,Mr*Gr)+rB+rC*std::polar(1.,ph)*std::sqrt(M*MW*Gwpp)/C(M*M-MW*MW,MW*Gw)); }
struct Data{ double u[2][NM]={},l[2][NM]={}; };
double dev(double n,double mu){ if(mu<=0) return n>0?1e9:0; return n>0?2*(mu-n+n*log(n/mu)):2*mu; }
struct Fit{ const Data*d; int model; double shape[NM];
  double operator()(const double*p){ double s=0; for(int i=0;i<NM;i++){ double w=(HI-LO)/NM,a=0; for(int k=0;k<6;k++) a+=shapeAt(LO+w*(i+(k+0.5)/6),p[0],p[1],p[2],p[3])/6; shape[i]=a; s+=a; }
    double D=0; for(int c=0;c<2;c++){ double Y=p[4]*(c==0?p[5]:1-p[5]); for(int i=0;i<NM;i++){ double S=Y*shape[i]/s,u=d->u[c][i],l=d->l[c][i]; double x=LO+(HI-LO)*(i+0.5)/NM; double a=1; if(model==0) a=1+p[6+c]; else S+=p[6+2*c]+p[7+2*c]*(x-0.9);
        double b; if(S<=0&&u>0&&l==0){ D+=1e4*(1+S*S); continue; } double q=(a+1)*S-a*(u+l); double disc=q*q+4*a*(a+1)*l*S; b=(-q+sqrt(TMath::Max(0.,disc)))/(2*a*(a+1)); if(b<0) b=0; double mu=S+a*b; if(mu<=0){ D+=u>0?1e4:0; continue; } D+=dev(u,mu)+dev(l,b); } } return D; } };
struct Out{ double eps,err,chi,n,nerr,m,rB; int st; double lo,up; };
Out fitOne(const Data&d,int model,double eps0,double fixRB=1e9){
  Fit f; f.d=&d; f.model=model; int np=model==0?8:10; ROOT::Math::Functor fn([&](const double*p){return f(p);},np);
  double tot=0; for(int i=0;i<NM;i++) tot+=d.u[0][i]+d.u[1][i]-d.l[0][i]-d.l[1][i];
  std::vector<double> x0={0.775,-0.7,0.3,0,0.7*tot,eps0}; if(model==0){x0.push_back(1);x0.push_back(1);} else {x0.push_back(0.1*tot/NM);x0.push_back(0);x0.push_back(0.03*tot/NM);x0.push_back(0);}
  auto minimise=[&](std::vector<double> x,double fixEps,std::vector<double>&best,int&st){ std::unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad")); m->SetFunction(fn); m->SetMaxFunctionCalls(40000); m->SetStrategy(1); m->SetPrintLevel(-1); m->SetErrorDef(1); m->SetTolerance(0.01);
    m->SetLimitedVariable(0,"M",x[0],0.002,0.74,0.81); if(fixRB<1e8) m->SetFixedVariable(1,"rB",fixRB); else m->SetLimitedVariable(1,"rB",x[1],0.05,-4,1); m->SetLimitedVariable(2,"rC",x[2],0.05,0,5); m->SetVariable(3,"ph",x[3],0.1); m->SetLimitedVariable(4,"N",x[4],0.03*tot,0,3*tot); if(fixEps>-1) m->SetFixedVariable(5,"eps",fixEps); else m->SetLimitedVariable(5,"eps",x[5],0.003,0.0,1.0);
    if(model==0){ m->SetLimitedVariable(6,"aP",x[6],0.1,-0.999,20); m->SetLimitedVariable(7,"aF",x[7],0.1,-0.999,20); } else { m->SetVariable(6,"c0P",x[6],1); m->SetVariable(7,"c1P",x[7],1); m->SetVariable(8,"c0F",x[8],1); m->SetVariable(9,"c1F",x[9],1); }
    m->Minimize(); best.assign(m->X(),m->X()+np); st=m->Status(); return m->MinValue(); };
  double D=1e18; std::vector<double> X,x; int st=0,sb=0; for(double ph:{-2.,0.,1.,2.5}){ x0[3]=ph; double v=minimise(x0,-9,x,st); v=minimise(x,-9,x,st); if(v<D){D=v;X=x;sb=st;} }
  auto prof=[&](double e){ std::vector<double> y; int q; double v=1e18; for(double ph:{X[3],X[3]+1.5}){ std::vector<double> z=X; z[3]=ph; double w=minimise(z,e,y,q); w=minimise(y,e,y,q); v=TMath::Min(v,w);} if(v<D){D=v;} return v; };
  auto edge=[&](int sgn){ double a=X[5],s=0.002,b=a; while(true){ b=a+sgn*s; if(b>=1){b=0.99999; if(prof(b)-D<1) return b; break;} if(b<=0){b=1e-4;break;} if(prof(b)-D>1) break; s*=1.6; } double in=a,out=b; for(int i=0;i<14;i++){ double mid=0.5*(in+out); if(prof(mid)-D>1) out=mid; else in=mid; } return 0.5*(in+out); };
  double lo=edge(-1),up=edge(+1); return {X[5],0.5*(up-lo),D,X[4],0,X[0],X[1],sb,lo-X[5],up-X[5]}; }
void rhofit_all(){
  std::vector<std::pair<double,double>> bins={{0,0.05},{0.05,0.1},{0.1,0.2},{0.2,0.3},{0.3,0.425},{0.425,0.6},{0.6,0.9},{0,0.1},{0.1,0.3},{0.3,0.9}}; int nb=bins.size(); std::vector<Data> D[2]; D[0].resize(nb);D[1].resize(nb);
  TFile*F=TFile::Open("../../../data/rho_pipi_upcdst.root"); for(int s=0;s<2;s++){ TString p=s?"ls":"uls"; TTree*t=(TTree*)F->Get(p+"_data"); t->SetBranchStatus("*",0); auto A=[&](const char*b,void*a){t->SetBranchStatus(p+b,1);t->SetBranchAddress(p+b,a);}; Double_t m,pt,y,a1,a2; Int_t nt; UShort_t be,bw; A("_phi_mass",&m);A("_phi_pt",&pt);A("_phi_rapidity",&y);A("_kaon1_nsigma_pion",&a1);A("_kaon2_nsigma_pion",&a2);A("_pair_n_tof_matched",&nt);A("_pair_BBC_Veto_East",&be);A("_pair_BBC_Veto_West",&bw);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(nt<1||fabs(a1)>=3||fabs(a2)>=3||fabs(y)>=0.5||m<LO||m>=HI) continue; int im=(int)((m-LO)/(HI-LO)*NM); for(int b=0;b<nb;b++) if(pt>bins[b].first&&pt<=bins[b].second){ int f1=(be||bw)?1:0,f2=(be&&bw)?1:0; (s?D[0][b].l:D[0][b].u)[f1][im]++; (s?D[1][b].l:D[1][b].u)[f2][im]++; } } }
  FILE*T=fopen("work/rhofit.txt","w"); fprintf(T,"# eps_BBC of rho0 (0.60-1.20 GeV/c^2 Soding yield, |y|<0.5), pass and fail fitted together; errors: MINOS (down up)\n# mode ptlo pthi | count err | LS template eps down up D st | linear remnant eps down up D st | linear, B/A fixed to -0.77 (coherent) eps down up D st\n");
  for(int mode=0;mode<2;mode++) for(int b=0;b<nb;b++){ double u0=0,u1=0,l0=0,l1=0; for(int i=0;i<NM;i++){u0+=D[mode][b].u[0][i];u1+=D[mode][b].u[1][i];l0+=D[mode][b].l[0][i];l1+=D[mode][b].l[1][i];} double P=u0-l0,Q=u1-l1,cnt=P/(P+Q),ce=sqrt(Q*Q*(u0+l0)+P*P*(u1+l1))/pow(P+Q,2);
    Out a=fitOne(D[mode][b],0,cnt),c=fitOne(D[mode][b],1,cnt),e=fitOne(D[mode][b],1,cnt,-0.77);
    fprintf(T,"%d %.3f %.3f  %.4f %.4f  %.4f %.4f %.4f %.0f %d  %.4f %.4f %.4f %.0f %d  %.4f %.4f %.4f %.0f %d\n",mode+1,bins[b].first,bins[b].second,cnt,ce,a.eps,a.lo,a.up,a.chi,a.st,c.eps,c.lo,c.up,c.chi,c.st,e.eps,e.lo,e.up,e.chi,e.st); fflush(T); }
  fclose(T);
}

// eps_BBC(pT) of rho0 inside the incoherent region, finer bins; mode 1 (East OR West) or 2 (East AND West), |y| < ymax
void rhopt(int mode,double ymax,int set){ std::vector<double> ed; if(set==0) ed={0.3,0.4,0.5,0.6,0.7,0.9}; else ed={0.3,0.425,0.6,0.9}; int nb=ed.size()-1; std::vector<Data> D(nb); std::vector<double> sp(nb,0),sn(nb,0);
  TFile*F=TFile::Open("../../../data/rho_pipi_upcdst.root"); for(int s=0;s<2;s++){ TString p=s?"ls":"uls"; TTree*t=(TTree*)F->Get(p+"_data"); t->SetBranchStatus("*",0); auto A=[&](const char*b,void*a){t->SetBranchStatus(p+b,1);t->SetBranchAddress(p+b,a);}; Double_t m,pt,y,a1,a2; Int_t nt; UShort_t be,bw; A("_phi_mass",&m);A("_phi_pt",&pt);A("_phi_rapidity",&y);A("_kaon1_nsigma_pion",&a1);A("_kaon2_nsigma_pion",&a2);A("_pair_n_tof_matched",&nt);A("_pair_BBC_Veto_East",&be);A("_pair_BBC_Veto_West",&bw);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(nt<1||fabs(a1)>=3||fabs(a2)>=3||fabs(y)>=ymax||m<LO||m>=HI||pt<=ed[0]||pt>ed[nb]) continue; int im=(int)((m-LO)/(HI-LO)*NM),b=0; while(b<nb-1&&pt>ed[b+1]) b++; int f=mode==1?((be||bw)?1:0):((be&&bw)?1:0); (s?D[b].l:D[b].u)[f][im]++; if(m<0.95){ double w=s?-1:1; sp[b]+=w*pt; sn[b]+=w; } } }
  for(int b=0;b<nb;b++){ double u0=0,u1=0,l0=0,l1=0; for(int i=0;i<NM;i++){u0+=D[b].u[0][i];u1+=D[b].u[1][i];l0+=D[b].l[0][i];l1+=D[b].l[1][i];} double P=u0-l0,Q=u1-l1,cnt=P/(P+Q),ce=sqrt(Q*Q*(u0+l0)+P*P*(u1+l1))/pow(P+Q,2); Out a=fitOne(D[b],0,cnt),c=fitOne(D[b],1,cnt),e=fitOne(D[b],1,cnt,-0.77);
    printf("PT %d %.1f %d  %.3f %.3f %.4f  %.4f %.4f  %.4f %.4f %.4f %d  %.4f %.4f %.4f %d  %.4f %.4f %.4f %d\n",mode,ymax,set,ed[b],ed[b+1],sp[b]/sn[b],cnt,ce,a.eps,a.lo,a.up,a.st,c.eps,c.lo,c.up,c.st,e.eps,e.lo,e.up,e.st); fflush(stdout); } }

// background-removed firing probability of one side against pair pT: which = 0 side the pair moves toward (struck), 1 the other side; ylo < |y| < yhi
void rhoside(int which,double ylo,double yhi){ std::vector<double> ed={0,0.05,0.1,0.2,0.3,0.425,0.6,0.9}; int nb=ed.size()-1; std::vector<Data> D(nb); std::vector<double> sp(nb,0),sn(nb,0);
  TFile*F=TFile::Open("../../../data/rho_pipi_upcdst.root"); for(int s=0;s<2;s++){ TString p=s?"ls":"uls"; TTree*t=(TTree*)F->Get(p+"_data"); t->SetBranchStatus("*",0); auto A=[&](const char*b,void*a){t->SetBranchStatus(p+b,1);t->SetBranchAddress(p+b,a);}; Double_t m,pt,y,a1,a2; Int_t nt; UShort_t be,bw; A("_phi_mass",&m);A("_phi_pt",&pt);A("_phi_rapidity",&y);A("_kaon1_nsigma_pion",&a1);A("_kaon2_nsigma_pion",&a2);A("_pair_n_tof_matched",&nt);A("_pair_BBC_Veto_East",&be);A("_pair_BBC_Veto_West",&bw);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(nt<1||fabs(a1)>=3||fabs(a2)>=3||fabs(y)>=yhi||fabs(y)<=ylo||m<LO||m>=HI||pt>ed[nb]) continue; int im=(int)((m-LO)/(HI-LO)*NM),b=0; while(b<nb-1&&pt>ed[b+1]) b++; bool west=(y>0)==(which==0); int f=(west?bw:be)?1:0; (s?D[b].l:D[b].u)[f][im]++; if(m<0.95){ double w=s?-1:1; sp[b]+=w*pt; sn[b]+=w; } } }
  for(int b=0;b<nb;b++){ double u0=0,u1=0; for(int i=0;i<NM;i++){u0+=D[b].u[0][i]-D[b].l[0][i];u1+=D[b].u[1][i]-D[b].l[1][i];} double cnt=u0/(u0+u1); Out a=fitOne(D[b],0,cnt),c=fitOne(D[b],1,cnt); printf("SIDE %d %.3f %.3f %.4f  count %.4f  LS %.4f %.4f %.4f  linear %.4f %.4f %.4f  st %d %d\n",which,ed[b],ed[b+1],sp[b]/sn[b],1-cnt,1-a.eps,-a.up,-a.lo,1-c.eps,-c.up,-c.lo,a.st,c.st); fflush(stdout); } }
