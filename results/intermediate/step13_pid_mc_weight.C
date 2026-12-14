// Run from results/intermediate/:   root -l -b -q 'step13_pid_mc_weight.C("nominal")'
//
// STEP 13. PID weight of the MC: a friend tree of the MC minitree with one branch,
//     pid_p = probability that this reconstructed kaon pair passes the PID cuts,
//             looked up in the map P(p1, p2) of step 12 at the two reconstructed kaon momenta.
//             0 if the pair is not reconstructed.
// (Copy of data_analysis/PID/incoherent/PIDMCTree.C.)
//
// Reads
//   minitreeFile                                tree mc: rc_both, rc_kp_pt, rc_kp_eta, rc_km_pt, rc_km_eta (step 1)
//   output/<variation>/pid_map/pid_map.root     hTrackDrawP (step 12)
// Writes, in output/<variation>/pid_mc_weight/
//   pid_friend.root     tree pid, branch pid_p (Float_t): the same number of entries, in the same
//                       order, as the minitree. Use it with
//                           tree->AddFriend("pid", "output/<variation>/pid_mc_weight/pid_friend.root");
//   pid_mc_weight.txt   the number of entries and the mean pid_p
//
// Method: momentum p = pT cosh(eta) of the reconstructed K+ (x axis of the map) and K- (y axis).
// Below the first momentum box of the map with enough donors, and above 1 GeV/c, the closest
// filled box is used.
#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"

void step13_pid_mc_weight(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "pid_mc_weight");

    // ---------------------------------------------------------------------------------
    // Inputs: the MC minitree and the P map
    // ---------------------------------------------------------------------------------
    TFile *mcFile = TFile::Open(minitreeFile);
    TTree *mcTree = (TTree *)mcFile->Get("mc");

    TFile *mapFile = TFile::Open("output/" + variation + "/pid_map/pid_map.root");
    TH2D *pMap = (TH2D *)mapFile->Get("hTrackDrawP");

    // ---------------------------------------------------------------------------------
    // Branches of the minitree that are needed
    // ---------------------------------------------------------------------------------
    Int_t rcBoth;                     // 1 if both kaons are reconstructed
    Float_t kpPt, kpEta, kmPt, kmEta; // reconstructed K+ and K-

    mcTree->SetBranchStatus("*", 0); // read only the branches used below
    mcTree->SetBranchStatus("rc_both", 1);
    mcTree->SetBranchStatus("rc_kp_pt", 1);
    mcTree->SetBranchStatus("rc_kp_eta", 1);
    mcTree->SetBranchStatus("rc_km_pt", 1);
    mcTree->SetBranchStatus("rc_km_eta", 1);

    mcTree->SetBranchAddress("rc_both", &rcBoth);
    mcTree->SetBranchAddress("rc_kp_pt", &kpPt);
    mcTree->SetBranchAddress("rc_kp_eta", &kpEta);
    mcTree->SetBranchAddress("rc_km_pt", &kmPt);
    mcTree->SetBranchAddress("rc_km_eta", &kmEta);

    // ---------------------------------------------------------------------------------
    // Output: create the file first, then the tree, so the tree belongs to that file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open(outDir + "pid_friend.root", "RECREATE");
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

    Long64_t nReconstructed = 0; // entries with both kaons reconstructed, for the summary
    double sumPidP = 0;          // sum of their pid_p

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

            nReconstructed++;
            sumPidP += pidP;
        }

        friendTree->Fill();
    }

    // ---------------------------------------------------------------------------------
    // Check and write
    // ---------------------------------------------------------------------------------
    printf("minitree entries: %lld, friend entries: %lld\n", nEntries, friendTree->GetEntries());
    printf("entries with both kaons reconstructed: %lld, their mean pid_p = %.6f (no analysis cut)\n", nReconstructed, sumPidP / nReconstructed);

    FILE *summary = fopen(outDir + "pid_mc_weight.txt", "w");
    fprintf(summary, "# PID weight of the MC, %s, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "first filled bin of the map: %d (p = %.2f - %.2f GeV/c)\n", firstFilledBin, pMap->GetXaxis()->GetBinLowEdge(firstFilledBin),
            pMap->GetXaxis()->GetBinUpEdge(firstFilledBin));
    fprintf(summary, "minitree entries: %lld, friend entries: %lld\n", nEntries, friendTree->GetEntries());
    fprintf(summary, "entries with both kaons reconstructed: %lld, their mean pid_p = %.6f (no analysis cut)\n", nReconstructed, sumPidP / nReconstructed);
    fclose(summary);

    outFile->cd();
    friendTree->Write();
    outFile->Close();
}
