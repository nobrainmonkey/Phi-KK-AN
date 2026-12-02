// Run from data_analysis/PID/incoherent/PIDElectron/ (after the PIDPoss.C of this folder, which makes the map):
// VERSION WITH ELECTRON REJECTION: the map and the friend tree of this folder only.
//     root -l -b -q PIDMCTree.C
//
// Writes a friend tree of the MC minitree with one branch:
//     pid_p = probability that this reconstructed kaon pair passes the PID cuts,
//             looked up in the map P(p1, p2) from PIDPoss.C. 0 if the pair is not reconstructed.
// The friend has the same number of entries, in the same order, as the minitree.

#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include <cmath>
#include <cstdio>

void PIDMCTree()
{
    // ---------------------------------------------------------------------------------
    // Inputs: the MC minitree and the P map
    // ---------------------------------------------------------------------------------
    TFile *mcFile = TFile::Open("../../../../mc_analysis/efficiencies/minitree/minitree.root");
    TTree *mcTree = (TTree *)mcFile->Get("mc");

    TFile *mapFile = TFile::Open("plots/donors_per_box.root");
    TH2D *pMap = (TH2D *)mapFile->Get("hTrackDrawP");

    // ---------------------------------------------------------------------------------
    // Branches of the minitree that are needed
    // ---------------------------------------------------------------------------------
    Int_t rcBoth;                      // 1 if both kaons are reconstructed
    Float_t kpPt, kpEta, kmPt, kmEta;  // reconstructed K+ and K-

    mcTree->SetBranchStatus("*", 0);
    for (const char *br : {"rc_both", "rc_kp_pt", "rc_kp_eta", "rc_km_pt", "rc_km_eta"})
        mcTree->SetBranchStatus(br, 1);

    mcTree->SetBranchAddress("rc_both", &rcBoth);
    mcTree->SetBranchAddress("rc_kp_pt", &kpPt);
    mcTree->SetBranchAddress("rc_kp_eta", &kpEta);
    mcTree->SetBranchAddress("rc_km_pt", &kmPt);
    mcTree->SetBranchAddress("rc_km_eta", &kmEta);

    // ---------------------------------------------------------------------------------
    // Output: create the file first, then the tree, so the tree belongs to that file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open("pid_friend.root", "RECREATE");
    TTree *friendTree = new TTree("pid", "PID pass probability, friend of mc");

    Float_t pidP = 0;
    friendTree->Branch("pid_p", &pidP, "pid_p/F");

    // ---------------------------------------------------------------------------------
    // Loop: exactly one Fill() per minitree entry. Never 'continue' before the Fill().
    // ---------------------------------------------------------------------------------
    // The map is empty below the first momentum box with enough donors: find that bin once
    int firstFilledBin = 1;
    while (pMap->GetBinContent(firstFilledBin, firstFilledBin) == 0) firstFilledBin++;
    printf("first filled bin of the map: %d (p = %.2f - %.2f GeV/c)\n", firstFilledBin,
           pMap->GetXaxis()->GetBinLowEdge(firstFilledBin), pMap->GetXaxis()->GetBinUpEdge(firstFilledBin));

    Long64_t nEntries = mcTree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        mcTree->GetEntry(i);

        pidP = 0;
        if (rcBoth == 1)
        {
            double kpP = kpPt * std::cosh(kpEta);
            double kmP = kmPt * std::cosh(kmEta);

            int kpBin = pMap->GetXaxis()->FindBin(kpP);
            int kmBin = pMap->GetYaxis()->FindBin(kmP);

            // if outside the filled part of the map, use the closest filled bin
            if (kpBin < firstFilledBin) kpBin = firstFilledBin;
            if (kpBin > pMap->GetNbinsX()) kpBin = pMap->GetNbinsX();
            if (kmBin < firstFilledBin) kmBin = firstFilledBin;
            if (kmBin > pMap->GetNbinsY()) kmBin = pMap->GetNbinsY();
            pidP = pMap->GetBinContent(kpBin, kmBin);
        }

        friendTree->Fill();
    }

    // ---------------------------------------------------------------------------------
    // Check and write
    // ---------------------------------------------------------------------------------
    printf("minitree entries: %lld, friend entries: %lld\n", nEntries, friendTree->GetEntries());

    outFile->cd();
    friendTree->Write();
    outFile->Close();
}
