// Check (read-only): position of the kaon band in nSigmaPion of the TOF kaon donor candidates
// (histogram nsigma_pion of ../pid_donor_figures.root, made by pid_donor_figures.C), per 10 MeV/c box
// from 0.40 to 0.50 GeV/c: peak and mean of nSigmaPion above 3. Below 0.50 GeV/c a kaon is this many
// sigma above the pion band, where the donors with |nSigmaPion| < 3 are removed.
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include <cstdio>

void pid_kaon_nsigma_pion()
{
    TFile *file = TFile::Open("../pid_donor_figures.root");
    TH2D *h = (TH2D *)file->Get("nsigma_pion");
    double lowest = 1e9;
    for (double p = 0.405; p < 0.5; p += 0.01)
    {
        int bin = h->GetXaxis()->FindBin(p);
        TH1D *proj = h->ProjectionY(Form("proj%d", bin), bin, bin);
        proj->GetXaxis()->SetRangeUser(3, 40);
        double peak = proj->GetBinCenter(proj->GetMaximumBin());
        printf("p %.2f - %.2f GeV/c: kaon band at nSigmaPion %.2f (peak), %.2f (mean above 3)\n", h->GetXaxis()->GetBinLowEdge(bin),
               h->GetXaxis()->GetBinUpEdge(bin), peak, proj->GetMean());
        if (proj->GetMean() < lowest) lowest = proj->GetMean();
    }
    printf("lowest mean below 0.50 GeV/c: %.2f\n", lowest);
}
