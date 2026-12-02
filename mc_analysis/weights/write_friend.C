// Run from mc_analysis/weights/ after run_zdc_weight.C and vz_weight.C:   root -l -b -q write_friend.C
//
// Writes the run and the event weights of every MC event into a friend tree, one file per
// MC file, with the same file name:
//
//     friend/<MC file name>    tree "weights", one entry per event, in the order of mUPCTree
//         run         zero-bias run of the event (-999: not in the good-run data)
//         w_run_zdc   w_run_zdc(run, R)               from run_zdc_weight.root (0 if run = -999)
//         w_vz        w_vz(trueVz) of the sample set  from vz_weight.root
//         w           w_run_zdc * w_vz, the full event weight
//
// The events are read from the tuple ../mc_event_tuple.root (mc_skimmer.C): one entry per MC
// event, MC files in the order of the list "input_files" (fileIndex), events in file order.
// Each friend tree is checked to have as many entries as its MC file.
//
// Use in an analysis of the MC files:
//     TTree *upcTree = (TTree *)TFile::Open("../mc/osc_pT0to1_vz40_0.root")->Get("mUPCTree");
//     upcTree->AddFriend("weights", "../mc_analysis/weights/friend/osc_pT0to1_vz40_0.root");
//     Float_t w = 0;
//     upcTree->SetBranchAddress("w", &w);   // GetEntry(i) now also reads w of event i
// The weights are stored as Float_t (Int_t for run). SetBranchAddress takes the plain branch
// name ("w", "run"); the "weights.w" form only works in Draw and Scan.
#include "Rtypes.h" // defines R__LOAD_LIBRARY
// clang-format off
R__LOAD_LIBRARY(../lib/libUPCDst.so)
// clang-format on

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TList.h"
#include "TObjString.h"
#include "TString.h"
#include "TSystem.h"
#include <cstdio>

void write_friend(const char *mcFile = "../mc_event_tuple.root")
{
    // ---------------------------------------------------------------------------------
    // Weights
    // ---------------------------------------------------------------------------------
    TFile *runZdcFile = TFile::Open("run_zdc_weight.root");
    TH2D *runZdcWeight = (TH2D *)runZdcFile->Get("w_run_zdc");
    TFile *vzFile = TFile::Open("vz_weight.root");
    TH1D *vzWeight[2];
    vzWeight[0] = (TH1D *)vzFile->Get("w_vz_coherent");   // sample 0
    vzWeight[1] = (TH1D *)vzFile->Get("w_vz_incoherent"); // sample 1

    // ---------------------------------------------------------------------------------
    // Tuple
    // ---------------------------------------------------------------------------------
    TFile *tupleFile = TFile::Open(mcFile);
    TTree *eventTree = (TTree *)tupleFile->Get("event");
    TList *inputFiles = (TList *)tupleFile->Get("input_files");
    Int_t eventFileIndex = 0, eventSample = 0, eventRun = 0;
    Float_t eventRate = 0, eventTrueVz = 0;
    eventTree->SetBranchStatus("*", 0); // read only the branches used below
    eventTree->SetBranchStatus("fileIndex", 1);
    eventTree->SetBranchStatus("sample", 1);
    eventTree->SetBranchStatus("run", 1);
    eventTree->SetBranchStatus("zdcRate", 1);
    eventTree->SetBranchStatus("trueVz", 1);
    eventTree->SetBranchAddress("fileIndex", &eventFileIndex);
    eventTree->SetBranchAddress("sample", &eventSample);
    eventTree->SetBranchAddress("run", &eventRun);
    eventTree->SetBranchAddress("zdcRate", &eventRate);
    eventTree->SetBranchAddress("trueVz", &eventTrueVz);

    // ---------------------------------------------------------------------------------
    // Friend-tree variables
    // ---------------------------------------------------------------------------------
    Int_t run = 0;
    Float_t wRunZdc = 0, wVz = 0, w = 0;
    gSystem->mkdir("friend", true);
    TFile *friendFile = nullptr;
    TTree *friendTree = nullptr;
    TString mcFileName;      // the MC file the current friend tree belongs to (path from mc_analysis/)
    int currentFile = -1;    // fileIndex of the current friend tree
    double sumW = 0, nFile = 0;

    // ---------------------------------------------------------------------------------
    // Loop over all MC events; start a new friend file whenever the MC file changes
    // ---------------------------------------------------------------------------------
    Long64_t nMC = eventTree->GetEntries();
    for (Long64_t i = 0; i <= nMC; i++)
    {
        bool lastEvent = (i == nMC);
        if (!lastEvent) eventTree->GetEntry(i);

        // Close the friend file of the previous MC file and check its number of entries.
        if (friendTree && (lastEvent || eventFileIndex != currentFile))
        {
            friendFile->cd();
            friendTree->Write();
            Long64_t nFriend = friendTree->GetEntries();
            friendFile->Close();

            TFile *source = TFile::Open("../" + mcFileName); // this macro runs one folder below mc_analysis/
            Long64_t nSource = ((TTree *)source->Get("mUPCTree"))->GetEntries();
            source->Close();
            printf("friend/%-28s %9lld entries (MC file %9lld) %s   mean w = %.3f\n", gSystem->BaseName(mcFileName), nFriend,
                   nSource, nFriend == nSource ? "OK" : "MISMATCH", sumW / nFile);
            friendTree = nullptr;
        }
        if (lastEvent) break;

        // Open the friend file of a new MC file, with the same name.
        if (friendTree == nullptr)
        {
            currentFile = eventFileIndex;
            mcFileName = ((TObjString *)inputFiles->At(currentFile))->GetString();
            friendFile = new TFile(Form("friend/%s", gSystem->BaseName(mcFileName)), "RECREATE");
            friendTree = new TTree("weights", "MC event weights (mc_analysis/weights/write_friend.C)");
            friendTree->Branch("run", &run);
            friendTree->Branch("w_run_zdc", &wRunZdc);
            friendTree->Branch("w_vz", &wVz);
            friendTree->Branch("w", &w);
            sumW = 0;
            nFile = 0;
        }

        // Weights of this event.
        run = eventRun;
        if (run == -999)
            wRunZdc = 0;
        else
            wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, eventRate));
        wVz = vzWeight[eventSample]->Interpolate(eventTrueVz);
        w = wRunZdc * wVz;
        friendTree->Fill();
        sumW += w;
        nFile++;
    }
}
