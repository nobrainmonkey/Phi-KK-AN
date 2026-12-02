// Input files of the incoherent chain, and where every step writes.
//
// The files below are the ONLY things the chain reads from outside this folder: the data
// tuples, the MC files and the UPCDst class sources (for the reader library). Everything else
// is made by the step macros and stays in output/.
//
// All macros are run from this folder (results/incoherent/), so the paths are relative to it.
#ifndef INPUTS_H
#define INPUTS_H
#include "TString.h"
#include "TSystem.h"

// -----------------------------------------------------------------------------------------
// Data
// -----------------------------------------------------------------------------------------
// phi -> K+ K- candidates (trees uls_data, ls_data), the all-event scaler table (zdc_rate_table)
// and the per-run event counts used for the luminosity
const char *inputPhiData = "../../data/phi-kk-mudst.root";
// rho0 -> pi+ pi- pairs from the MuDst: pileup weight, pT shape of the coherent peak
const char *inputRhoMuDst = "../../data/rho_pipi_mudst.root";
// di-pions from the UPCDst: luminous region (vertex efficiency), BBC veto efficiency
const char *inputRhoUpcDst = "../../data/rho_pipi_upcdst.root";
// rho0 -> pi+ pi- with all vertices of the event: N_prim == 2 cut
const char *inputRhoAllVertices = "../../data/rho-pipi-mudst-pileup.root";
// TOF-identified kaons, peripheral Au+Au (70-80%): nSigmaKaon shift
const char *inputKaonTof = "../../data/kaon_mudst.root";
// TOF-identified kaons, peripheral Au+Au (60-80%), with the dE/dx branches: donors of the PID efficiency
const char *inputKaonTofPool = "../../data/kaon_mudst_an.root";
// Integrated luminosity per run, from the STAR luminosity database (a copy is kept here)
const char *inputLumiTable = "lumi_by_run.txt";

// -----------------------------------------------------------------------------------------
// MC: phi embedding, generated flat in pair pT 0 - 1 GeV/c (the incoherent sample set)
// -----------------------------------------------------------------------------------------
const char *mcDir = "../../mc/";
const int nMcFiles = 10;
const char *mcFiles[nMcFiles] = {
    "rcf_pT0to1_vz18p6_0.root", "rcf_pT0to1_vz18p6_1.root",
    "osc_pT0to1_vz18p6_0.root", "osc_pT0to1_vz18p6_1.root", "osc_pT0to1_vz18p6_2.root",
    "osc_pT0to1_vz40_0.root",   "osc_pT0to1_vz40_1.root",   "osc_pT0to1_vz40_2.root",
    "osc_pT0to1_vz40_3.root",   "osc_pT0to1_vz40_4.root"};
// Reader library for the MC files, built by build_upcdst.sh from ../../mc/upcdst
const char *upcDstLibrary = "lib/libUPCDst.so";

// -----------------------------------------------------------------------------------------
// Outputs
// -----------------------------------------------------------------------------------------
// The MC minitree has no analysis cut, so it is made once and shared by all variations.
const char *minitreeFile = "output/mc_minitree/minitree.root";

// Folder of one step for one variation: output/<variation>/<step>/ . It is created if missing.
TString outputDir(TString variation, TString step)
{
    TString dir = "output/" + variation + "/" + step + "/";
    gSystem->mkdir(dir, true);
    return dir;
}

#endif
