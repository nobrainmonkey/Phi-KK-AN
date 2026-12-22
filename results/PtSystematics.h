#ifndef PHI_PT_SYSTEMATICS_H
#define PHI_PT_SYSTEMATICS_H

#include "TH1D.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

// Use the same variation and envelope rules for the pT and y projections.
// Evaluate each pT shift before changing bin widths to pT^2. The relative
// uncertainty is invariant under that change. Never sum the local envelopes
// to estimate an integral or use them as independent shifts in a fit.
// The macros save the signed variation spectra for those two operations.
namespace PtSystematics {
// Integrated incoherent no_nprim2 Barlow result, shared across the three spectra.
// Keep standalone sample jobs independent. The combined driver checks the assignment.
constexpr double nPrimScale = 0.043803482773;

// A tighter track requirement can change the acceptance as a function of
// momentum. Apply the subset test separately in each analysis bin.
inline bool cut(const TString &tag)
{
    return tag=="nhits" || tag=="chi2_kk" || tag=="chi2_pipi";
}
inline bool perBin(const TString &tag)
{
    // These sources change the signal/background mixture, the efficiency or
    // the migration between bins. Overlap is already binned by the joint fit.
    return cut(tag) || tag=="mass_window" || tag=="signal_shape" || tag=="fit_range" ||
           tag=="yield_method" || tag=="correction_method" || tag=="generated_pt_shape";
}
// The joint fit resolves overlap in pT only. Its sample fraction applies across y.
inline const char *rule(const TString &tag, int treatment, bool rapidity=false)
{
    if (cut(tag)) return "per-bin Barlow";
    if (perBin(tag)) return "per-bin full";
    if (treatment==5) return rapidity ? "sample down only" : "per-bin down only";
    if (treatment==4) return "no assignment";
    return "sample-wide";
}
// delta and sd are in the same units. A zero sd gives no defined Barlow ratio.
// The caller divides by the nominal cross section of the bin or of the integral.
inline double contribution(double delta, double sd, bool barlow)
{
    if (!barlow) return std::abs(delta);
    if (sd==0 || std::abs(delta)<=2*sd) return 0;
    return std::sqrt(delta*delta-sd*sd);
}
inline void accumulate(FILE *log, TString tag, TString variation, const TH1D *nom,
                       const TH1D *var, double *envelope)
{
    int n=nom->GetNbinsX();
    if (!var || var->GetNbinsX()!=n) throw std::runtime_error("Missing or incompatible "+variation);
    for (int i=1;i<=n;i++) {
        if (nom->GetBinLowEdge(i)!=var->GetBinLowEdge(i) || nom->GetBinLowEdge(i+1)!=var->GetBinLowEdge(i+1))
            throw std::runtime_error("Inconsistent analysis bin edges for "+variation);
        double y=nom->GetBinContent(i), d=var->GetBinContent(i)-y;
        double sd=std::sqrt(std::abs(std::pow(var->GetBinError(i),2)-std::pow(nom->GetBinError(i),2)));
        if (!(y>0) || !std::isfinite(d) || !std::isfinite(sd)) throw std::runtime_error("Invalid bin for "+variation);
        double amount=contribution(d,sd,cut(tag))/y;
        envelope[i-1]=std::max(envelope[i-1],amount);
        fprintf(log,"%-20s %-20s %2d %8.3f %8.3f %+10.4f ",tag.Data(),variation.Data(),i,
                nom->GetBinLowEdge(i),nom->GetBinLowEdge(i+1),100*d/y);
        if (cut(tag)) {
            double ratio=sd>0 ? std::abs(d)/sd : 0;
            fprintf(log,"%9.4f %8.3f %-9s",100*sd/y,ratio,sd==0?"no-test":ratio>2?"FAIL":ratio>1?"GREY":"pass");
        } else fprintf(log,"%9s %8s %-9s","--","--","full");
        fprintf(log," %10.4f\n",100*amount);
    }
}
// The note reads one TSV for pT and pT^2 and one for rapidity. The same
// arrays feed systematics.txt, the ROOT source histograms and the error bands.
template <int nSources, int capacity>
inline void writeSummary(FILE *report, TString outDir, bool rapidity, TH1D *const *hist,
                         const char *const (&sourceTag)[nSources], const int (&treatment)[nSources],
                         const double (&up)[nSources][capacity], const double (&down)[nSources][capacity],
                         const double *totalUp, const double *totalDown)
{
    const int first = rapidity ? 2 : 0, last = rapidity ? 2 : 1;
    const TH1D *axis=hist[first];
    const int n=axis->GetNbinsX();
    const char *projection = rapidity ? "y" : "pT and pT^2";
    fprintf(report,"\nPART %d: relative %s uncertainties [%%], +up/-down, in increasing bin order\n",
            rapidity ? 5 : 4, projection);
    fprintf(report,"%-22s %-19s","source",rapidity ? "y rule" : "pT rule");
    for (int b=1;b<=n;b++) fprintf(report,"  %6.3f-%6.3f",axis->GetBinLowEdge(b),axis->GetBinLowEdge(b+1));
    fprintf(report,"\n");
    for (int k=0;k<nSources;k++) {
        fprintf(report,"%-22s %-19s",sourceTag[k],rule(sourceTag[k],treatment[k],rapidity));
        for (int i=0;i<n;i++) fprintf(report," +%.3f/-%.3f",100*up[k][i],100*down[k][i]);
        fprintf(report,"\n");
    }
    FILE *table=fopen(outDir+(rapidity ? "y_summary.tsv" : "pt_summary.tsv"),"w");
    if (!table) throw std::runtime_error("Cannot write differential summary in "+outDir);
    fprintf(table,"low\thigh");
    const char *keys[]={"pt","pt2","y"};
    for (int o=first;o<=last;o++)
        fprintf(table,"\td%s\tstat_%s\tup_%s\tdown_%s",keys[o],keys[o],keys[o],keys[o]);
    fprintf(table,"\ttotal_up_pct\ttotal_down_pct");
    for (int k=0;k<nSources;k++) fprintf(table,"\t%s_up_pct\t%s_down_pct",sourceTag[k],sourceTag[k]);
    fprintf(table,"\n");
    for (int i=0;i<n;i++) {
        fprintf(table,"%.3f\t%.3f",axis->GetBinLowEdge(i+1),axis->GetBinLowEdge(i+2));
        for (int o=first;o<=last;o++) {
            double value=hist[o]->GetBinContent(i+1);
            fprintf(table,"\t%.10g\t%.10g\t%.10g\t%.10g",value,hist[o]->GetBinError(i+1),value*totalUp[i],value*totalDown[i]);
        }
        fprintf(table,"\t%.8f\t%.8f",100*totalUp[i],100*totalDown[i]);
        for (int k=0;k<nSources;k++) fprintf(table,"\t%.8f\t%.8f",100*up[k][i],100*down[k][i]);
        fprintf(table,"\n");
    }
    fclose(table);
}

inline FILE *openLog(TString folder, bool rapidity=false)
{
    FILE *f=fopen(folder+(rapidity ? "y_assignments.txt" : "pt_assignments.txt"),"w");
    if (!f) throw std::runtime_error("Cannot write variation table in "+folder);
    fprintf(f,"# %s. delta = signed shift, sd = sqrt(abs(var_stat^2 - nom_stat^2)), both relative to nominal [%%].\n",rapidity ? "Pair rapidity y" : "pT in GeV/c");
    fprintf(f,"# Barlow: |delta|/sd > 2 gives sqrt(delta^2 - sd^2), otherwise zero. Full gives |delta|. Take the maximum contribution [%%] per source and bin.\n");
    fprintf(f,"%-20s %-20s %2s %8s %8s %10s %9s %8s %-9s %10s\n","source","variation","i","low","high","delta","sd","ratio","test","contrib");
    return f;
}
}
#endif
