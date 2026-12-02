// Check (read-only): fraction of same-half pairs (both kaons in one TPC half, the pairs that get a
// pileup weight below one) among the phi candidates in the mass window of the nominal data skims,
// in bins of |pair y|.
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>

void phi_same_half_by_y()
{
    const char *sample[2] = {"coherent", "incoherent"};
    const double edges[4] = {0, 0.1, 0.3, 0.5};
    for (int s = 0; s < 2; s++)
    {
        TFile *file = TFile::Open(Form("../../../results/%s/output/nominal/data_skim/skim.root", sample[s]));
        TTree *tree = (TTree *)file->Get("uls");
        Double_t y;
        Int_t inWindow, sameHalf;
        tree->SetBranchAddress("pair_y", &y);
        tree->SetBranchAddress("in_window", &inWindow);
        tree->SetBranchAddress("same_half", &sameHalf);
        double n[3] = {}, nSame[3] = {};
        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);
            if (!inWindow) continue;
            for (int b = 0; b < 3; b++)
                if (std::abs(y) >= edges[b] && std::abs(y) < edges[b + 1])
                {
                    n[b]++;
                    if (sameHalf) nSame[b]++;
                }
        }
        printf("%-10s same-half pairs in the mass window:", sample[s]);
        for (int b = 0; b < 3; b++) printf("  %.1f <= |y| < %.1f: %.0f / %.0f = %.3f", edges[b], edges[b + 1], nSame[b], n[b], nSame[b] / n[b]);
        printf("\n");
        file->Close();
    }
}
