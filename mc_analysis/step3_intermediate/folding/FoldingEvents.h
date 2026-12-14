#pragma once
#include "../Intermediate.h"
#include "../CombinedPt.h"
#include "TTree.h"

// One MC selection for the full response and the independent A/B tests.
// The source entry (within each embedding file) defines the split.
template <class Fill>
void forEachPair(TTree *tree, const CombinedPt &combined, Fill fill)
{
    tree->AddFriend("pid", "../../../data_analysis/PID/incoherent/pid_friend.root"); // PID pass probability pid_p
    Float_t pidP = 1;

    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"entry", "sample", "w", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum",
                               "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit",
                               "bbc_east", "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    Long64_t sourceEntry;
    if (tree->SetBranchAddress("entry", &sourceEntry) < 0) throw std::runtime_error("Missing source entry");
    Int_t sample;
    Float_t eventWeight, mcPt, mcY, mcVz;
    Float_t rcPt, rcY, rcMass, vx, vy, vz;
    Int_t rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;

    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &eventWeight);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &sameVertex);
    tree->SetBranchAddress("rc_kp_vx", &vx);
    tree->SetBranchAddress("rc_kp_vy", &vy);
    tree->SetBranchAddress("rc_kp_vz", &vz);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &vertexTracks);
    tree->SetBranchAddress("n_prim_sum", &primaryTracks);
    tree->SetBranchAddress("n_prim_vertices", &vertices);
    tree->SetBranchAddress("n_stored_vertices", &storedVertices);
    tree->SetBranchAddress("rc_kp_nhits_fit", &hitsPlus);
    tree->SetBranchAddress("rc_km_nhits_fit", &hitsMinus);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchStatus("pid_p", 1);
    TTree *pid = tree->GetFriend("pid");
    if (!pid || pid->GetEntries() != tree->GetEntries() || tree->SetBranchAddress("pid_p", &pidP) < 0)
        throw std::runtime_error("Missing or incompatible PID friend");

    const Long64_t entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        tree->GetEntry(entry);
        if (sample != 1) continue; // incoherent sample only

        const double wModel[] = {eventWeight * combined.weight(mcPt), eventWeight};
        bool goodVertex = rcBoth == 1 && sameVertex == 1 && vertexTracks == 2 &&
                          primaryTracks == 2 && vertices == storedVertices &&
                          std::abs(vz + 5) <= 45 && std::hypot(vx, vy) <= 5;
        bool selected = goodVertex && Intermediate::passBbcVeto(bbcEast, bbcWest) && hitsPlus >= 21 && hitsMinus >= 21 &&
                        std::abs(rcY) < 0.5 && rcPt > 0.1 && rcPt <= 0.3 && rcMass > 1.00 && rcMass < 1.04;

        bool inVz = std::abs(mcVz + 5) <= 45;
        bool inTruthPt = inVz && std::abs(mcY) < 0.5 && mcPt >= 0. && mcPt <= 1.;
        bool inTruthY  = inVz && mcPt > 0.1 && mcPt <= 0.3;
        if (selected && !(pidP >= 0 && pidP <= 1)) throw std::runtime_error("Invalid PID probability");

        // Same (lo, hi] convention as the minitree reader, for both pT axes.
        double truthPt = std::nextafter(double(mcPt), 0.);
        double recoPt = std::nextafter(double(rcPt), 0.);
        fill(sourceEntry, selected, inTruthPt, truthPt, recoPt, wModel, pidP, inTruthY, mcY, rcY);
    }
    tree->ResetBranchAddresses();
}
