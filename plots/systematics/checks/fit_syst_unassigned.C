// Check (read-only): what the sources with no assignment (V_z, BBC veto, background shape) would add to the
// systematic uncertainty of R_WS and b of the combined fit (remark on tab:joint_syst): the Barlow formula
// sqrt(Delta^2 - sigma_Delta^2) for every V_z and BBC variation (if |Delta|/sigma_Delta > 1), the full
// difference for the background shapes, and the totals with them added in quadrature to R_sys and slope_sys.
// Reads results/combined/output/joint_fit.root (variation_R, variation_slope, R_sys, slope_sys). Writes nothing.
// Written for the audit of the note; no older macro was found.
// Run from this folder:   root -l -b -q fit_syst_unassigned.C+
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

void fit_syst_unassigned()
{
    TFile *f = TFile::Open("../../../results/combined/output/joint_fit.root");
    const char *histName[2] = {"variation_R", "variation_slope"};
    const char *sysName[2] = {"R_sys", "slope_sys"};
    const char *title[2] = {"R_WS [fm]", "b [(GeV/c)^-2]"};
    const char *bkg[3] = {"bkg_power", "bkg_linear", "bkg_sqrtlinear"};
    for (int p = 0; p < 2; p++)
    {
        TH1D *h = (TH1D *)f->Get(histName[p]);
        double nominal = h->GetBinContent(1), nominalErr = h->GetBinError(1);
        double assigned = ((TParameter<double> *)f->Get(sysName[p]))->GetVal();
        double largest[3] = {0, 0, 0}; // vertex z, BBC veto, background shape
        printf("\n%s: nominal %.4f +- %.4f, assigned systematic %.4f\n", title[p], nominal, nominalErr, assigned);
        for (int b = 2; b <= h->GetNbinsX(); b++)
        {
            TString label = h->GetXaxis()->GetBinLabel(b);
            int source = -1;
            if (label.Contains("vz")) source = 0;
            else if (label.Contains("bbc")) source = 1;
            else
                for (int k = 0; k < 3; k++)
                    if (label.Contains(bkg[k])) source = 2;
            if (source < 0) continue;
            double delta = h->GetBinContent(b) - nominal;
            double sigmaDelta = std::sqrt(std::abs(h->GetBinError(b) * h->GetBinError(b) - nominalErr * nominalErr));
            double value;
            if (source == 2) value = std::abs(delta); // full difference
            else value = (sigmaDelta > 0 && std::abs(delta) > sigmaDelta) ? std::sqrt(delta * delta - sigmaDelta * sigmaDelta) : 0;
            if (value > largest[source]) largest[source] = value;
            printf("  %-34s Delta %+.4f  sigma_Delta %.4f  ratio %5.2f  -> %.4f\n", label.Data(), delta, sigmaDelta, sigmaDelta > 0 ? std::abs(delta) / sigmaDelta : 0., value);
        }
        double total = std::sqrt(assigned * assigned + largest[0] * largest[0] + largest[1] * largest[1] + largest[2] * largest[2]);
        printf("  largest: vertex z %.4f, BBC veto %.4f, background shape %.4f;  total with them %.4f (assigned %.4f)\n", largest[0], largest[1], largest[2], total,
               assigned);
    }
}
