// Check (read-only): momenta p = pT cosh(eta) of the kaons of the coherent phi candidates in the mass
// window (nominal data skim of the coherent chain): minimum, 5%, median, 95%, maximum, and how many
// are above 0.3 GeV/c.
#include "TFile.h"
#include "TTree.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

void coherent_kaon_momenta()
{
    TFile *file = TFile::Open("../../../results/coherent/output/nominal/data_skim/skim.root");
    TTree *tree = (TTree *)file->Get("uls");
    Double_t pt1, pt2, eta1, eta2;
    Int_t inWindow;
    tree->SetBranchAddress("kaon1_pt", &pt1);
    tree->SetBranchAddress("kaon2_pt", &pt2);
    tree->SetBranchAddress("kaon1_eta", &eta1);
    tree->SetBranchAddress("kaon2_eta", &eta2);
    tree->SetBranchAddress("in_window", &inWindow);
    std::vector<double> p;
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        if (!inWindow) continue;
        p.push_back(pt1 * std::cosh(eta1));
        p.push_back(pt2 * std::cosh(eta2));
    }
    std::sort(p.begin(), p.end());
    long above = std::count_if(p.begin(), p.end(), [](double x) { return x > 0.3; });
    printf("coherent phi candidates in the mass window: %zu kaons; p [GeV/c] min %.3f, 5%% %.3f, median %.3f, 95%% %.3f, max %.3f; above 0.3: %ld\n",
           p.size(), p.front(), p[p.size() / 20], p[p.size() / 2], p[p.size() * 19 / 20], p.back(), above);
}
