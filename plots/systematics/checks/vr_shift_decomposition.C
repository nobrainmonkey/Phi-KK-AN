// Check (read-only): decomposition of the shift of the cross section under V_r <= 3 cm (tab:syst_vr).
//   Y0  nominal yield (nominal pairs, nominal pileup map, nominal R)
//   Y1  pairs of the vr3 skim with the NOMINAL pileup map and the nominal R
//   Y2  pairs of the vr3 skim with the vr3 pileup map (their weight w) and the nominal R
//   Y3  pairs of the vr3 skim with the vr3 map and the refitted R (= the yield of the vr3 chain run)
//   E   fraction of the selected embedded pairs at V_r <= 5 cm that also have V_r <= 3 cm (mc_vr of
//       plots/mc/mc_checks_<sample>.root, all weights; the embedding number of fig:mc_vr_coh); for comparison
//       also the ratio of the selected pairs of the vr3 and nominal chain runs (rc_pt of the MC efficiency step)
// Rows: Y1/(Y0 E) - 1, (Y2 - Y1)/(Y0 E), (Y3 - Y2)/(Y0 E), and the remainder to the full variation
// (sum of the pT bins of the nominal correction). Also prints R nominal and vr3 in units of sigma_R
// and the in-time fraction w_same_half of the two pileup maps in every |vz + 5| bin.
// Written for the audit of the note; no older macro was found. Writes nothing.
// Run from this folder:   root -l -b -q vr_shift_decomposition.C+
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

double getPar(TFile *f, const char *name) { return ((TParameter<double> *)f->Get(name))->GetVal(); }

// S = sum_win w - R sum_out w over the uls pairs of a skim; useMap: weight from that map instead of the stored w
double yieldOf(TTree *t, double R, TH1D *map)
{
    Double_t w, vz;
    Int_t inWindow, sameHalf;
    t->SetBranchAddress("w", &w);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("in_window", &inWindow);
    t->SetBranchAddress("same_half", &sameHalf);
    double win = 0, out = 0;
    for (Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        double weight = w;
        if (map) weight = sameHalf ? map->GetBinContent(map->FindBin(std::abs(vz + 5))) : 1;
        if (inWindow) win += weight;
        else out += weight;
    }
    return win - R * out;
}

void vr_shift_decomposition()
{
    const char *sample[2] = {"coherent", "incoherent"};
    for (int s = 0; s < 2; s++)
    {
        TString base = TString("../../../results/") + sample[s] + "/output/";
        TFile *yNom = TFile::Open(base + "nominal/yield_2d/yield_2d.root");
        TFile *yVr = TFile::Open(base + "vr3/yield_2d/yield_2d.root");
        double rNom = getPar(yNom, "R_nominal"), rVr = getPar(yVr, "R_nominal"), sigmaR = getPar(yNom, "R_sigma");
        TFile *mNom = TFile::Open(base + "nominal/pileup_weight/pileup_weight.root");
        TFile *mVr = TFile::Open(base + "vr3/pileup_weight/pileup_weight.root");
        TH1D *mapNom = (TH1D *)mNom->Get("w_same_half");
        TH1D *mapVr = (TH1D *)mVr->Get("w_same_half");
        TFile *kNom = TFile::Open(base + "nominal/data_skim/skim.root");
        TFile *kVr = TFile::Open(base + "vr3/data_skim/skim.root");
        TTree *tNom = (TTree *)kNom->Get("uls");
        TTree *tVr = (TTree *)kVr->Get("uls");
        TFile *eNom = TFile::Open(base + "nominal/mc_efficiency/mc_efficiency.root");
        TFile *eVr = TFile::Open(base + "vr3/mc_efficiency/mc_efficiency.root");
        double eChain = ((TH1D *)eVr->Get("rc_pt"))->Integral() / ((TH1D *)eNom->Get("rc_pt"))->Integral();
        TFile *mcChecks = TFile::Open(TString("../../mc/mc_checks_") + sample[s] + ".root");
        TH1D *mcVr = (TH1D *)mcChecks->Get("mc_vr");
        double E = mcVr->Integral(1, mcVr->FindBin(3 - 1e-6)) / mcVr->Integral(1, mcVr->FindBin(5 - 1e-6));
        TFile *xNom = TFile::Open(base + "nominal/cross_section/cross_section.root");
        TFile *xVr = TFile::Open(base + "vr3/cross_section/cross_section.root");
        TString method = s == 0 ? "sideband_unfolding" : "sideband_binbybin";
        double full = getPar(xVr, "sigma_from_pt_" + method) / getPar(xNom, "sigma_from_pt_" + method) - 1;

        double y0 = yieldOf(tNom, rNom, 0);
        double y1 = yieldOf(tVr, rNom, mapNom);
        double y2 = yieldOf(tVr, rNom, 0);
        double y3 = yieldOf(tVr, rVr, 0);
        double c1 = y1 / (y0 * E) - 1, c2 = (y2 - y1) / (y0 * E), c3 = (y3 - y2) / (y0 * E);
        printf("\n%s: R nominal %.4f, vr3 %.4f (%+.2f sigma_R, sigma_R = %.4f); embedding V_r <= 3 / V_r <= 5 %.4f (loss %.1f%%; chain runs vr3/nominal %.4f)\n", sample[s], rNom, rVr,
               (rVr - rNom) / sigmaR, sigmaR, E, 100 * (1 - E), eChain);
        printf("  yields: Y0 %.2f  Y1 %.2f  Y2 %.2f  Y3 %.2f (data loss with nominal map and R: %.1f%%)\n", y0, y1, y2, y3, 100 * (1 - y1 / y0));
        printf("  pairs removed, map and R unchanged   %+5.1f%%\n", 100 * c1);
        printf("  pileup map rebuilt                    %+5.1f%%\n", 100 * c2);
        printf("  R refitted                            %+5.1f%%\n", 100 * c3);
        printf("  other recalibrations (remainder)      %+5.1f%%\n", 100 * (full - c1 - c2 - c3));
        printf("  full variation (%s)     %+5.1f%%;  without the R refit: %+5.1f%%\n", method.Data(), 100 * full, 100 * (full - c3));
        printf("  in-time fraction w_same_half, |vz+5| bins, vr3 - nominal [points]:");
        for (int b = 1; b <= mapNom->GetNbinsX(); b++) printf(" %+.1f", 100 * (mapVr->GetBinContent(b) - mapNom->GetBinContent(b)));
        printf("\n");
    }
}
