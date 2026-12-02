// Run from mc_analysis/ after ./build_upcdst.sh:  root -l -b -q mc_skimmer.C
// MC, event level: one entry per generated phi (every event, also the ones with
// nothing reconstructed), for the Vz and ZDC-rate reweighting. The event weights do
// not depend on the phi kinematics, so all samples go into one tuple; `sample` tells
// the coherent (pT 0-0.15) and incoherent (pT 0-1) samples apart.
// The embedding sets the run number to 1. The zero-bias run is recovered from the ZDC
// scalers: (fill, East, West, coincidence rate) belongs to exactly one run in the
// zdc_rate_table of the data file; run = -999 if the reading is not in the good-run data.
// It is stored as `run` here, and for each MC input in a friend tree with the same file
// name, zb_run/<input name> (tree "zb", branch "run", one entry per event, same order):
//   upcTree->AddFriend("zb", "zb_run/osc_pT0to0p15_vz40_0.root");
//   upcTree->SetBranchAddress("run", &run);   // plain branch name
// The input file names are saved next to the tree as the list "input_files" (index =
// fileIndex). weights/write_friend.C uses the tuple to write the event weights.
#include "Rtypes.h" // defines R__ADD_INCLUDE_PATH / R__LOAD_LIBRARY
// clang-format off
R__ADD_INCLUDE_PATH(../mc/upcdst/include)
R__LOAD_LIBRARY(lib/libUPCDst.so)
// clang-format on

#include "stdio.h"
#include <cmath>
#include <map>
#include <tuple>
#include "TFile.h"
#include "TTree.h"
#include "TList.h"
#include "TObjString.h"
#include "TSystem.h"

#include "StUPCEvent.h"
#include "StUPCVertex.h"
#include "StUPCMCTrack.h"
#include "StUPCMCVertex.h"

void mc_skimmer(const char *output = "mc_event_tuple.root", const char *dataFile = "../data/phi-kk-mudst.root")
{
    // Scaler reading -> zero-bias run, from the data.
    TFile *data = TFile::Open(dataFile);
    TTree *table = (TTree *)data->Get("zdc_rate_table");
    Int_t tRun = 0, tFill = 0;
    Double_t tEast = 0, tWest = 0, tCoinc = 0;
    table->SetBranchAddress("run_number", &tRun);
    table->SetBranchAddress("fill_number", &tFill);
    table->SetBranchAddress("zdc_east_rate", &tEast);
    table->SetBranchAddress("zdc_west_rate", &tWest);
    table->SetBranchAddress("zdc_coincidence_rate", &tCoinc);
    std::map<std::tuple<int, long, long, long>, int> runOf;
    for (Long64_t i = 0; i < table->GetEntries(); i++)
    {
        table->GetEntry(i);
        runOf[std::make_tuple(tFill, std::lround(tEast), std::lround(tWest), std::lround(tCoinc))] = tRun;
    }
    data->Close();
    gSystem->mkdir("zb_run", true);

    // Samples, their generated Vz width, and coherent (0, pT 0-0.15) / incoherent (1, pT 0-1).
    const Int_t nFiles = 20;
    const char *inputs[nFiles] = {
        "../mc/rcf_pT0to0p15_vz18p6_0.root",
        "../mc/rcf_pT0to0p15_vz18p6_1.root",
        "../mc/osc_pT0to0p15_vz18p6_0.root",
        "../mc/osc_pT0to0p15_vz18p6_1.root",
        "../mc/osc_pT0to0p15_vz18p6_2.root",
        "../mc/osc_pT0to0p15_vz40_0.root",
        "../mc/osc_pT0to0p15_vz40_1.root",
        "../mc/osc_pT0to0p15_vz40_2.root",
        "../mc/osc_pT0to0p15_vz40_3.root",
        "../mc/osc_pT0to0p15_vz40_4.root",
        "../mc/rcf_pT0to1_vz18p6_0.root",
        "../mc/rcf_pT0to1_vz18p6_1.root",
        "../mc/osc_pT0to1_vz18p6_0.root",
        "../mc/osc_pT0to1_vz18p6_1.root",
        "../mc/osc_pT0to1_vz18p6_2.root",
        "../mc/osc_pT0to1_vz40_0.root",
        "../mc/osc_pT0to1_vz40_1.root",
        "../mc/osc_pT0to1_vz40_2.root",
        "../mc/osc_pT0to1_vz40_3.root",
        "../mc/osc_pT0to1_vz40_4.root"};
    Float_t sigmaVzs[nFiles] = {18.6, 18.6, 18.6, 18.6, 18.6, 40, 40, 40, 40, 40,
                                18.6, 18.6, 18.6, 18.6, 18.6, 40, 40, 40, 40, 40}; // cm
    Int_t samples[nFiles] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};

    // Output variables.
    Int_t fileIndex;
    Int_t sample;             // 0 coherent (pT 0-0.15), 1 incoherent (pT 0-1)
    Float_t sigmaVz;          // generated Vz width of the sample [cm]
    Int_t run;                // zero-bias run from the ZDC scalers, -999 if not in the good-run data
    Int_t fill;               // RHIC fill of the zero-bias event
    Float_t zdcRate;          // ZDC coincidence rate [Hz]
    Float_t zdcEastRate;      // ZDC East singles rate [Hz]
    Float_t zdcWestRate;      // ZDC West singles rate [Hz]
    Int_t bbcEast, bbcWest;   // lastDSM(1) bits 1 and 2
    Float_t trueVz;           // start vertex of the generated kaons [cm]
    Float_t recoVz;           // first stored vertex with 2 primary tracks, -999 if none [cm]
    Int_t nPrimVertices;      // all vertices, also the ones not stored (> 4 tracks)
    Int_t nStoredVertices;
    Int_t nPrimSum;           // primary tracks summed over the stored vertices

    TFile *outputFile = new TFile(output, "RECREATE");
    TTree *eventTree = new TTree("event", "MC, one entry per generated phi");
    eventTree->Branch("fileIndex", &fileIndex);
    eventTree->Branch("sample", &sample);
    eventTree->Branch("sigmaVz", &sigmaVz);
    eventTree->Branch("run", &run);
    eventTree->Branch("fill", &fill);
    eventTree->Branch("zdcRate", &zdcRate);
    eventTree->Branch("zdcEastRate", &zdcEastRate);
    eventTree->Branch("zdcWestRate", &zdcWestRate);
    eventTree->Branch("bbcEast", &bbcEast);
    eventTree->Branch("bbcWest", &bbcWest);
    eventTree->Branch("trueVz", &trueVz);
    eventTree->Branch("recoVz", &recoVz);
    eventTree->Branch("nPrimVertices", &nPrimVertices);
    eventTree->Branch("nStoredVertices", &nStoredVertices);
    eventTree->Branch("nPrimSum", &nPrimSum);

    for (Int_t f = 0; f < nFiles; f++)
    {
        TFile *inputFile = TFile::Open(inputs[f]);
        TTree *upcTree = (TTree *)inputFile->Get("mUPCTree");
        StUPCEvent *evt = nullptr;
        upcTree->SetBranchAddress("mUPCEvent", &evt);
        Long64_t nEntries = upcTree->GetEntries();

        // Friend tree with the zero-bias run, same file name as the input.
        TFile *friendFile = new TFile(Form("zb_run/%s", gSystem->BaseName(inputs[f])), "RECREATE");
        TTree *zbTree = new TTree("zb", "zero-bias run from the ZDC scalers (mc_skimmer.C)");
        zbTree->Branch("run", &run);
        Long64_t noRun = 0;

        fileIndex = f;
        sample = samples[f];
        sigmaVz = sigmaVzs[f];

        for (Long64_t e = 0; e < nEntries; e++)
        {
            upcTree->GetEntry(e);

            fill = evt->getFillNumber();
            zdcRate = evt->getZDCCoincRate();
            zdcEastRate = evt->getZDCEastRate();
            zdcWestRate = evt->getZDCWestRate();
            auto it = runOf.find(std::make_tuple(fill, std::lround(zdcEastRate), std::lround(zdcWestRate), std::lround(zdcRate)));
            run = it == runOf.end() ? -999 : it->second;
            if (run == -999) noRun++;
            zbTree->Fill();
            bbcEast = (evt->getLastDSM1() >> 1) & 1;
            bbcWest = (evt->getLastDSM1() >> 2) & 1;

            nPrimVertices = evt->getNPrimVertices();
            nStoredVertices = evt->getNumberOfVertices();
            nPrimSum = 0;
            recoVz = -999;
            for (Int_t v = 0; v < nStoredVertices; v++){
                StUPCVertex *vtx = evt->getVertex(v);
                nPrimSum += vtx->getNPrimaryTracks();
                if (recoVz == -999 && vtx->getNPrimaryTracks() == 2) recoVz = vtx->getPosZ();
            }

            // True vertex: start vertex of a generated kaon (MC track with no parent).
            trueVz = -999;
            for (Int_t tmc = 0; tmc < evt->getNumberOfMCTracks(); tmc++)
            {
                StUPCMCTrack *mc_trk = evt->getMCTrack(tmc);
                if (mc_trk->getParentTrack()) continue;
                StUPCMCVertex *mc_vtx = evt->getMCVertex(mc_trk->getStartVertexIndex());
                if (!mc_vtx) continue;
                trueVz = mc_vtx->getPosZ();
                break;
            }

            eventTree->Fill();
        } // event loop end

        printf("%s: %lld events, %lld (%.2f%%) not in the good-run data (run = -999)\n", inputs[f], nEntries, noRun,
               100. * noRun / nEntries);
        friendFile->cd();
        zbTree->Write();
        friendFile->Close();
        inputFile->Close();
    } // file loop end

    // Input file names, index = fileIndex.
    TList inputNames;
    for (Int_t f = 0; f < nFiles; f++) inputNames.Add(new TObjString(inputs[f]));

    outputFile->cd();
    eventTree->Write();
    inputNames.Write("input_files", TObject::kSingleKey);
    outputFile->Close();
}
