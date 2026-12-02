// Check (read-only): phi candidates of the data tuple whose event has N_prim != 2, in the coherent and the
// incoherent mass window and above it (sec:syst_nprim, "2 of 53 pairs in the coherent mass window").
// Selection as in the scratch macro it is copied from (nprim/nprim_look.C of session 3f2a7a4b): either-side
// BBC veto, |vz + 5| <= 45 cm, vr <= 5 cm, |y| < 0.5, nhits >= 20, and the RAW chi2_KK of the tuple (no
// nSigma_K shift, strict < cut), no pileup weight. The chain applies the shifted chi2_KK and counts 56 coherent
// pairs in the window without the N_prim requirement and 54 with it (data_skim/skim.txt of no_nprim2 and nominal).
// Reads ../../../data/phi-kk-mudst.root. Writes nothing. Run from this folder:   root -l -b -q nprim_fail_count.C+
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include <cmath>
#include <cstdio>

void line(TTree *t, const char *label, TString cut)
{
    double all = t->GetEntries(cut);
    double fail = t->GetEntries(cut + "&&uls_pair_event_n_primary_tracks!=2");
    double f = all > 0 ? fail / all : 0;
    printf("%-58s %8.0f pairs, N_prim != 2: %6.0f = %.3f +- %.3f\n", label, all, fail, f, all > 0 ? std::sqrt(f * (1 - f) / all) : 0);
}

void nprim_fail_count()
{
    TString ev = "abs(uls_pair_event_vz+5)<=45&&sqrt(uls_pair_event_vx*uls_pair_event_vx+uls_pair_event_vy*uls_pair_event_vy)<=5&&abs(uls_phi_rapidity)<0.5"
                 "&&uls_pair_BBC_Veto_East==0&&uls_pair_BBC_Veto_West==0";
    TString hits = "&&uls_kaon1_nhits>=20&&uls_kaon2_nhits>=20";
    TFile *fp = TFile::Open("../../../data/phi-kk-mudst.root");
    TTree *phi = (TTree *)fp->Get("uls_data");
    printf("phi tuple (phi-kk-mudst.root), raw chi2_KK (no shift)\n");
    line(phi, "coherent, pT <= 0.1, chi2_KK < 15, window 1.00-1.04", ev + hits + "&&uls_phi_pt<=0.1&&uls_phi_x2kk<15&&uls_phi_mass>1.00&&uls_phi_mass<1.04");
    line(phi, "coherent, pT <= 0.1, chi2_KK < 15, 1.04 < M < 1.20", ev + hits + "&&uls_phi_pt<=0.1&&uls_phi_x2kk<15&&uls_phi_mass>1.04&&uls_phi_mass<1.20");
    line(phi, "incoherent, 0.3-0.9, chi2_KK < 10, window", ev + hits + "&&uls_phi_pt>0.3&&uls_phi_pt<0.9&&uls_phi_x2kk<10&&uls_phi_x2pipi>15&&uls_phi_mass>1.00&&uls_phi_mass<1.04");
    line(phi, "incoherent, 0.3-0.9, chi2_KK < 10, 1.04 < M < 1.20", ev + hits + "&&uls_phi_pt>0.3&&uls_phi_pt<0.9&&uls_phi_x2kk<10&&uls_phi_x2pipi>15&&uls_phi_mass>1.04&&uls_phi_mass<1.20");
}
