// Check (read-only): simpler estimate of the XnXn photon flux n(k+) + n(k-) for phi at mid-rapidity with the flux
// of a point charge (5.1, no longer in the note), from inputs OUTSIDE the repository:
//   n(k) = k dN/dk = Int 2 pi b db  (Z^2 alpha / pi^2) x^2 K1(x)^2 / b^2  *  P_XnXn(b) * P_noHadronic(b)
//   x = k b / (gamma hbarc),  k = (M_phi / 2) exp(y)
// P_XnXn(b):       hnxnx in ~/phi-kk-results/calculation/XnXn_differential.root (b from 12 fm, 1 fm bins)
// P_noHadronic(b): graph "breakupmode=5" in ~/photon-flux-UPCs/Table_noHadronicCollisions_RHIC_BreakUpMode.root
// Point-charge flux (no smearing over the target nucleus), so only a cross-check of the table.
// Copied from scratch macro xsec/flux_check.C of session 3f2a7a4b (needs ROOT built with MathMore). Writes nothing.
// Run from this folder:   root -l -b -q photon_flux_point_charge.C+
#include "TFile.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TMath.h"
#include "Math/SpecFuncMathMore.h"
#include <cmath>
#include <cstdio>

void photon_flux_point_charge()
{
    const double hbarc = 0.1973269718, alpha = 1 / 137.035999, Z = 79, gamma = 108.4, mass = 1.019461;
    TFile fp("/Users/xihehan/phi-kk-results/calculation/XnXn_differential.root");
    TH1D *pXnXn = (TH1D *)fp.Get("hnxnx");
    TFile fh("/Users/xihehan/photon-flux-UPCs/Table_noHadronicCollisions_RHIC_BreakUpMode.root");
    TGraph *pNoHad = (TGraph *)fh.Get("breakupmode=5");
    double bLast = pNoHad->GetX()[pNoHad->GetN() - 1];

    const int nY = 100;
    double sum = 0, atZero = 0;
    for (int iy = 0; iy < nY; iy++)
    {
        double y = -0.5 + (iy + 0.5) / nY;
        double flux[2];
        for (int side = 0; side < 2; side++)
        {
            double k = 0.5 * mass * exp(side == 0 ? y : -y);
            double n = 0;
            for (int bin = 1; bin <= pXnXn->GetNbinsX(); bin++)
            {
                double b = pXnXn->GetBinCenter(bin), db = pXnXn->GetBinWidth(bin);
                double x = k * b / (gamma * hbarc);
                double k1 = ROOT::Math::cyl_bessel_k(1, x);
                double noHad = b < bLast ? pNoHad->Eval(b) : 1.0;
                if (noHad > 1) noHad = 1;
                if (noHad < 0) noHad = 0;
                n += 2 * TMath::Pi() * b * db * Z * Z * alpha / (TMath::Pi() * TMath::Pi()) * x * x * k1 * k1 / (b * b) * pXnXn->GetBinContent(bin) * noHad;
            }
            flux[side] = n;
        }
        sum += flux[0] + flux[1];
        if (iy == nY / 2) atZero = flux[0] + flux[1];
    }
    printf("independent check: n(k+) + n(k-) near y = 0: %.3f,  average over |y| < 0.5: %.3f\n", atZero, sum / nY);
}
