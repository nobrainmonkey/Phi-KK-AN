#pragma once
#include "cuts.h"
#include "inputs.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTree.h"

// One selection for steps 15-17, from incoherent step 17. The original pT
// goes into the weight, the shifted coordinates only into ROOT histograms.
struct McPair {
    double pt, truthPt, recoPt, mass, weight, pid;
    bool inside, beforeMass, selected;
};

template <class Fill>
void forEachMcPair(TString variation, Fill fill)
{
    TDirectory::TContext context;
    const int nHitsFitMin = cutNHitsMin + 1;
    TFile weights("output/" + variation + "/mc_event_weights/mc_event_weights.root");
    auto runZdcWeight = weights.Get<TH2D>("w_run_zdc");
    auto vzWeight = weights.Get<TH1D>("w_vz");
    TFile input(minitreeFile, "READ");
    TTree *tree = input.Get<TTree>("mc");
    if (!tree || !runZdcWeight || !vzWeight) throw std::runtime_error("Missing step 01 or 11 inputs");
    // PID pass probability of every reconstructed pair: a friend tree, same entries, same order.
    tree->AddFriend("pid", "output/" + variation + "/pid_mc_weight/pid_friend.root"); // PID pass probability pid_p
    Float_t pidP = 1;

    // Read only the minitree branches used by the pT analysis.
    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"run", "zdc_rate", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum",
                               "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit",
                               "bbc_east", "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    // Generated pair, the run and ZDC rate of the zero-bias event for the event weight,
    // the reconstructed pair, its vertex, the track quality and the BBC bits.
    Int_t run;
    Float_t zdcRate, mcPt, mcY, mcVz;
    Float_t rcPt, rcY, rcMass, vx, vy, vz;
    Int_t rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;

    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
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
    auto pid = tree->GetFriend("pid");
    if (!pid || pid->GetEntries() != tree->GetEntries() || tree->SetBranchAddress("pid_p", &pidP) < 0)
        throw std::runtime_error("Missing or incompatible step 13 PID friend");

    // ---------------------------------------------------------------------------------
    const Long64_t entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        tree->GetEntry(entry);

        // Event weight (step 11), looked up as in step 16.
        double wRunZdc = 0; // stays 0 if the zero-bias run is not in the good-run data
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double wVz = vzWeight->Interpolate(mcVz);
        double eventWeight = wRunZdc * wVz;
        if (eventWeight == 0) continue;

        // Apply the cuts of cuts.h to the reconstructed pair, as in step 16.
        bool passBoth = rcBoth == 1;                                            // both kaons have a reco track
        bool passSameVertex = sameVertex == 1;                                  // on one vertex
        bool passVertexMult = vertexTracks == 2;                                // that vertex has 2 primary tracks
        bool passNPrim = primaryTracks == 2 && vertices == storedVertices;      // exactly 2 primary tracks in the event
        bool passBbc = passBbcVeto(bbcEast != 0, bbcWest != 0);       // BBC veto of the zero-bias event (cutBbcVeto in cuts.h)
        if (!cutRequireNPrim2) passNPrim = true;                                // switched off in cuts.h
        bool passHits = hitsPlus >= nHitsFitMin && hitsMinus >= nHitsFitMin;    // track quality
        bool passVz = std::abs(vz - cutVzCentre) <= cutVzHalfWidth;             // reconstructed vertex z
        bool passVr = std::hypot(vx, vy) <= cutVrMax;                           // reconstructed vertex r
        bool passY = std::abs(rcY) < cutPairYMax;                               // pair rapidity
        bool passMass = rcMass > cutMassWindowLow && rcMass < cutMassWindowHigh; // phi mass window
        bool passPt = rcPt > cutPairPtMin && rcPt <= cutPairPtMax;               // intermediate pair pT
        bool goodVertex = passBoth && passSameVertex && passVertexMult && passNPrim && passVz && passVr;

        bool beforeMass = goodVertex && passBbc && passHits && passY && passPt;
        bool inside = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth && std::abs(mcY) < cutPairYMax;
        if (!beforeMass && !inside) continue;
        if (!(mcPt >= 0 && mcPt <= 1 && pidP >= 0 && pidP <= 1))
            throw std::runtime_error("Invalid generated pT or PID weight");

        fill(McPair{mcPt, std::nextafter(double(mcPt), 0.), std::nextafter(double(rcPt), 0.),
                    rcMass, eventWeight, pidP, inside, beforeMass, beforeMass && passMass});
    }
    tree->ResetBranchAddresses();
}
