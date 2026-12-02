// Check (read-only): signal of the embedding outside the mass window but inside the fit range, relative to the
// signal in the window (TParameter signal_tail_over_window of the MC efficiency step), and that fraction times
// the nominal sideband ratio R, which is the part of the signal subtracted with the sideband (sec:syst_signal).
// Writes nothing. Run from this folder:   root -l -b -q signal_tail_fraction.C+
#include "TFile.h"
#include "TParameter.h"
#include "TString.h"
#include <cstdio>

void signal_tail_fraction()
{
    const char *sample[2] = {"coherent", "incoherent"};
    for (int s = 0; s < 2; s++)
    {
        TString base = TString("../../../results/") + sample[s] + "/output/nominal/";
        TFile *eff = TFile::Open(base + "mc_efficiency/mc_efficiency.root");
        TFile *yield = TFile::Open(base + "yield_2d/yield_2d.root");
        double tail = ((TParameter<double> *)eff->Get("signal_tail_over_window"))->GetVal();
        double R = ((TParameter<double> *)yield->Get("R_nominal"))->GetVal();
        printf("%-10s tail / window = %.3f%%,  R = %.4f,  R x tail = %.3f%%\n", sample[s], 100 * tail, R, 100 * R * tail);
    }
}
