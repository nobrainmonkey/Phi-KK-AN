// Run the intermediate macros from results/intermediate/.
#ifndef INTERMEDIATE_INPUTS_H
#define INTERMEDIATE_INPUTS_H
#include "TString.h"
#include "TSystem.h"
#include <stdexcept>
#include <string>

// These three data tuples are the only external inputs for steps 02-06.
const char *inputKaonTof = "../../data/kaon_mudst.root";
const char *inputRhoMuDst = "../../data/rho_pipi_mudst.root";
const char *inputPhiData = "../../data/phi-kk-mudst.root";
// TOF-matched di-pions for the longitudinal vertex efficiency.
const char *inputRhoUpcDst = "../../data/rho_pipi_upcdst.root";
// Step 09 only. The all-vertex rho tuple was skimmed with BBC mode 1.
const char *inputRhoAllVertices = "../../data/rho-pipi-mudst-pileup.root";
// TOF-identified kaons, peripheral Au+Au (60-80%), with the dE/dx branches: donors of the PID efficiency
const char *inputKaonTofPool = "../../data/kaon_mudst_an.root";
// Integrated luminosity per run, from the STAR luminosity database.
const char *inputLumiTable = "lumi_by_run.txt";

// MC: phi embedding, generated flat in pair pT 0 - 1 GeV/c.
// Keep both sides of the intermediate window for migration studies.
const char *mcDir = "../../mc/";
const int nMcFiles = 10;
const char *mcFiles[nMcFiles] = {
    "rcf_pT0to1_vz18p6_0.root", "rcf_pT0to1_vz18p6_1.root",
    "osc_pT0to1_vz18p6_0.root", "osc_pT0to1_vz18p6_1.root", "osc_pT0to1_vz18p6_2.root",
    "osc_pT0to1_vz40_0.root",   "osc_pT0to1_vz40_1.root",   "osc_pT0to1_vz40_2.root",
    "osc_pT0to1_vz40_3.root",   "osc_pT0to1_vz40_4.root"};
// Reader library for the MC files, built by build_upcdst.sh from ../../mc/upcdst
const char *upcDstLibrary = "lib/libUPCDst.so";

// The MC minitree has no analysis cut, so it is made once and shared by all variations.
const char *minitreeFile = "output/mc_minitree/minitree.root";

TString outputDir(TString variation, TString step)
{
    TString dir = "output/" + variation + "/" + step + "/";
    if (gSystem->AccessPathName(dir) && gSystem->mkdir(dir, true) != 0)
        throw std::runtime_error("Cannot create " + std::string(dir.Data()));
    return dir;
}
#endif
