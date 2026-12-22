// Run after step 11 from results/intermediate/:   root -l -b -q 'step09_nprim_factor.C("nominal")'
//
// STEP 9. Data / MC factor of the cut "exactly 2 primary tracks in the event" (N_prim == 2).
//
// The MC efficiency (step 16) already contains the N_prim == 2 cut. What the embedding does not
// describe well is the loss from extra primary tracks on OTHER vertices of the event: random
// activity that is not related to the phi from other crossings. That loss is
// measured with coherent rho0 -> pi+ pi-, assuming the random loss is independent of pair pT.
// As in the incoherent analysis, the data control tuple is preselected with BBC mode 1.
// Only the embedding follows cutBbcVeto (nominal mode 2). The efficiency is multiplied by
//
//     f_nprim = (1 - loss_data) / (1 - loss_embedding)
//
// Reads
//   inputRhoAllVertices      rho0 -> pi+ pi- pairs at a 2-track vertex, with the number of primary
//                            tracks of the whole event (trees uls_data, ls_data)
//   minitreeFile             MC minitree, tree "mc" (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root   w_run_zdc and w_vz (step 11)
// Writes
//   output/<variation>/nprim_factor/nprim_factor.root   TParameter<double>:
//       f_nprim          the factor
//       f_nprim_err      its uncertainty (assigned, see nPrimFactorError below)
//       loss_data        fraction of coherent rho pairs that fail N_prim == 2
//       loss_embedding   the same fraction for the embedded intermediate phi
//       mc_extra_primaries (TH1D)   weighted counts for 0, 1-4, >=5 extra tracks, with Sumw2
//   output/<variation>/nprim_factor/nprim_factor.txt    the counts and the numbers
//
// Method
//   loss_data (copied from plots/events/n_prim_cut/extra_vertex.C, the "[coh] f_loss" number):
//     coherent rho, pair at a 2-track vertex, at least one pion matched to the TOF (in time),
//     unlike-sign minus like-sign pairs.
//         loss_data = (pairs with event N_prim != 2) / (all pairs)
//   loss_embedding: start from reconstructed two-track pair vertices. Weight pass and fail
//   by w_run_zdc(run, rate) * w_vz(generated z). The maps are fixed for the counting error.
//   No PID or generated momentum weight enters this event-level comparison.
//     N_prim == 2 in the MC: n_prim_sum == 2 and no unstored vertex
//     (n_prim_vertices == n_stored_vertices; the UPCDst does not store vertices with > 4 tracks).
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include <stdexcept>
#include "TTree.h"
#include "TParameter.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"

void step09_nprim_factor(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "nprim_factor");

    // Selection of the rho control sample (as in extra_vertex.C; these are not phi cuts).
    const double rhoMassMin = 0.6, rhoMassMax = 0.95; // GeV/c^2
    const double rhoYMax = 1.0;                       // |pair y| < rhoYMax
    const double rhoPtMax = 0.1;                      // GeV/c, coherent rho: pair pT <= rhoPtMax
    const double nSigmaPionMax = 3;                   // |nSigmaPion| < nSigmaPionMax, both tracks
    const int nTofMatchedMin = 1;                     // at least one pion matched to the TOF (in time)

    // Uncertainty assigned to the factor (1.5%, as used so far in the analysis).
    const double nPrimFactorError = 0.015;

    // =================================================================================
    // Part 1. Data: coherent rho, loss from extra primaries at other vertices
    // =================================================================================
    TFile *rhoFile = TFile::Open(inputRhoAllVertices, "READ");
    if (!rhoFile || rhoFile->IsZombie()) throw std::runtime_error("Cannot open the all-vertex rho tuple");
    const char *signName[2] = {"uls", "ls"}; // sign 0, 1
    double nPassSign[2] = {0, 0};            // pairs with event N_prim == 2
    double nFailSign[2] = {0, 0};            // pairs with event N_prim != 2

    // ---------------------------------------------------------------------------------
    // Loop over the two trees: unlike-sign (uls_data), like-sign (ls_data)
    // ---------------------------------------------------------------------------------
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign]; // branch prefix: "uls" or "ls"
        TTree *tree = (TTree *)rhoFile->Get(p + "_data");
        if (!tree) throw std::runtime_error("Missing rho control tree");

        // The branch names say "phi" and "kaon": the tree has the format of the phi tuple.
        Double_t pt = 0, y = 0, mass = 0, vx = 0, vy = 0, vz = 0, nSigmaPion1 = 0, nSigmaPion2 = 0;
        UShort_t bbcEast = 0, bbcWest = 0, nHits1 = 0, nHits2 = 0;
        UInt_t nPrimary = 0;
        Int_t nTofMatched = 0;
        tree->SetBranchStatus("*", 0);
        tree->SetBranchStatus(p + "_phi_pt", 1);
        tree->SetBranchStatus(p + "_phi_rapidity", 1);
        tree->SetBranchStatus(p + "_phi_mass", 1);
        tree->SetBranchStatus(p + "_phi_vx", 1);
        tree->SetBranchStatus(p + "_phi_vy", 1);
        tree->SetBranchStatus(p + "_phi_vz", 1);
        tree->SetBranchStatus(p + "_kaon1_nsigma_pion", 1);
        tree->SetBranchStatus(p + "_kaon2_nsigma_pion", 1);
        tree->SetBranchStatus(p + "_kaon1_nhits", 1);
        tree->SetBranchStatus(p + "_kaon2_nhits", 1);
        tree->SetBranchStatus(p + "_pair_BBC_Veto_East", 1);
        tree->SetBranchStatus(p + "_pair_BBC_Veto_West", 1);
        tree->SetBranchStatus(p + "_pair_event_n_primary_tracks", 1);
        tree->SetBranchStatus(p + "_pair_n_tof_matched", 1);
        tree->SetBranchAddress(p + "_phi_pt", &pt);
        tree->SetBranchAddress(p + "_phi_rapidity", &y);
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_vx", &vx);
        tree->SetBranchAddress(p + "_phi_vy", &vy);
        tree->SetBranchAddress(p + "_phi_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_nsigma_pion", &nSigmaPion1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_pion", &nSigmaPion2);
        tree->SetBranchAddress(p + "_kaon1_nhits", &nHits1);
        tree->SetBranchAddress(p + "_kaon2_nhits", &nHits2);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_n_tof_matched", &nTofMatched);

        // -----------------------------------------------------------------------------
        // Loop over the pairs
        // -----------------------------------------------------------------------------
        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);

            // Event and track cuts of the analysis, rho selection, coherent pair pT.
            if (bbcEast != 0 || bbcWest != 0) continue;                                           // data always mode 1
            if (std::hypot(vx, vy) > cutVrMax) continue;                                          // vertex r
            if (nHits1 < cutNHitsMin || nHits2 < cutNHitsMin) continue;                           // track quality
            if (std::abs(nSigmaPion1) >= nSigmaPionMax || std::abs(nSigmaPion2) >= nSigmaPionMax) continue; // pions
            if (mass <= rhoMassMin || mass >= rhoMassMax || std::abs(y) >= rhoYMax) continue;     // rho
            if (pt > rhoPtMax) continue;                                                          // coherent rho
            if (std::abs(vz - cutVzCentre) > cutVzHalfWidth) continue;                            // vertex z
            if (nTofMatched < nTofMatchedMin) continue;                                           // in time

            // The pair vertex has 2 primary tracks: extra primaries are at other vertices.
            int extra = (int)nPrimary - 2;
            if (extra == 0) nPassSign[sign]++;
            else nFailSign[sign]++;
        }
    }

    // Unlike-sign minus like-sign.
    double nPassData = nPassSign[0] - nPassSign[1];
    double nFailData = nFailSign[0] - nFailSign[1];
    if (nPassData <= 0 || nFailData < 0) throw std::runtime_error("Invalid rho counts after LS subtraction");
    double lossData = nFailData / (nPassData + nFailData);
    // Statistical error: binomial, with the like-sign subtraction neglected (LS is < 1% of ULS).
    double lossDataStat = std::sqrt(lossData * (1 - lossData) / (nPassData + nFailData));

    // =================================================================================
    // Part 2. Embedding: intermediate phi at a 2-track vertex, the same loss
    // =================================================================================
    TFile *mcFile = TFile::Open(minitreeFile, "READ");
    if (!mcFile || mcFile->IsZombie()) throw std::runtime_error("Cannot open the intermediate minitree");
    TTree *mc = (TTree *)mcFile->Get("mc");
    if (!mc) throw std::runtime_error("Missing mc tree");

    TFile weights("output/" + variation + "/mc_event_weights/mc_event_weights.root", "READ");
    auto runZdcWeight = weights.Get<TH2D>("w_run_zdc");
    auto vzWeight = weights.Get<TH1D>("w_vz");
    if (!runZdcWeight || !vzWeight) throw std::runtime_error("Missing MC event weights: run step 11 first");
    Int_t run;
    Float_t zdcRate, mcVz;
    Int_t sample, bbcEastMc, bbcWestMc;
    Int_t nPrimVertices, nStoredVertices, nPrimSum;
    Int_t rcBoth, rcSameVertex;
    Int_t rcChargePlus, rcChargeMinus, rcNHitsFitPlus, rcNHitsFitMinus;
    Int_t rcVtxNPrim;
    Float_t rcVx, rcVy, rcVz, rcPairPt, rcPairY;
    mc->SetBranchStatus("*", 0);
    mc->SetBranchStatus("run", 1);
    mc->SetBranchStatus("zdc_rate", 1);
    mc->SetBranchStatus("mc_vz", 1);
    if (mc->SetBranchAddress("run", &run) < 0 || mc->SetBranchAddress("zdc_rate", &zdcRate) < 0 ||
        mc->SetBranchAddress("mc_vz", &mcVz) < 0) throw std::runtime_error("Missing step 01 weight inputs");
    mc->SetBranchStatus("sample", 1);
    mc->SetBranchStatus("bbc_east", 1);
    mc->SetBranchStatus("bbc_west", 1);
    mc->SetBranchStatus("n_prim_vertices", 1);
    mc->SetBranchStatus("n_stored_vertices", 1);
    mc->SetBranchStatus("n_prim_sum", 1);
    mc->SetBranchStatus("rc_both", 1);
    mc->SetBranchStatus("rc_same_vertex", 1);
    mc->SetBranchStatus("rc_kp_charge", 1);
    mc->SetBranchStatus("rc_km_charge", 1);
    mc->SetBranchStatus("rc_kp_nhits_fit", 1);
    mc->SetBranchStatus("rc_km_nhits_fit", 1);
    mc->SetBranchStatus("rc_kp_vtx_nprim", 1);
    mc->SetBranchStatus("rc_kp_vx", 1);
    mc->SetBranchStatus("rc_kp_vy", 1);
    mc->SetBranchStatus("rc_kp_vz", 1);
    mc->SetBranchStatus("rc_pt", 1);
    mc->SetBranchStatus("rc_y", 1);
    mc->SetBranchAddress("sample", &sample);
    mc->SetBranchAddress("bbc_east", &bbcEastMc);
    mc->SetBranchAddress("bbc_west", &bbcWestMc);
    mc->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    mc->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    mc->SetBranchAddress("n_prim_sum", &nPrimSum);
    mc->SetBranchAddress("rc_both", &rcBoth);
    mc->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    mc->SetBranchAddress("rc_kp_charge", &rcChargePlus);
    mc->SetBranchAddress("rc_km_charge", &rcChargeMinus);
    mc->SetBranchAddress("rc_kp_nhits_fit", &rcNHitsFitPlus);
    mc->SetBranchAddress("rc_km_nhits_fit", &rcNHitsFitMinus);
    mc->SetBranchAddress("rc_kp_vtx_nprim", &rcVtxNPrim); // the two kaons are on the same vertex
    mc->SetBranchAddress("rc_kp_vx", &rcVx);
    mc->SetBranchAddress("rc_kp_vy", &rcVy);
    mc->SetBranchAddress("rc_kp_vz", &rcVz);
    mc->SetBranchAddress("rc_pt", &rcPairPt);
    mc->SetBranchAddress("rc_y", &rcPairY);

    double allWeight = 0, passWeight = 0, failWeight = 0;
    double passW2 = 0, failW2 = 0;
    TH1D extraTracks("mc_extra_primaries", ";Extra primary tracks;Weighted pairs", 3, 0, 3);
    extraTracks.SetDirectory(nullptr);
    extraTracks.Sumw2();
    extraTracks.GetXaxis()->SetBinLabel(1, "0");
    extraTracks.GetXaxis()->SetBinLabel(2, "1-4");
    extraTracks.GetXaxis()->SetBinLabel(3, "5+");

    // ---------------------------------------------------------------------------------
    // Loop over the generated phi
    // ---------------------------------------------------------------------------------
    for (Long64_t i = 0; i < mc->GetEntries(); i++)
    {
        mc->GetEntry(i);
        if (sample != mcSample) continue;

        // The analysis cuts on the reconstructed pair, without N_prim == 2 and without PID.
        if (!passBbcVeto(bbcEastMc != 0, bbcWestMc != 0)) continue;                        // BBC veto of the zero-bias event
        if (rcBoth != 1 || rcSameVertex != 1) continue;                                    // both kaons, one vertex
        if (rcChargePlus * rcChargeMinus >= 0) continue;                                   // unlike sign
        if (rcNHitsFitPlus < cutNHitsMin + 1 || rcNHitsFitMinus < cutNHitsMin + 1) continue; // data nhits >= cutNHitsMin
        if (rcVtxNPrim == -999) continue;                                                  // the vertex is not stored
        if (std::abs(rcVz - cutVzCentre) > cutVzHalfWidth) continue;                       // vertex z
        if (std::hypot(rcVx, rcVy) > cutVrMax) continue;                                   // vertex r
        if (std::abs(rcPairY) >= cutPairYMax) continue;                                    // pair rapidity
        if (rcPairPt <= cutPairPtMin || rcPairPt > cutPairPtMax) continue;                 // intermediate (0.10, 0.30]
        if (run == -999) continue;
        const double wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        const double w = wRunZdc * vzWeight->Interpolate(mcVz);
        if (!std::isfinite(w) || w < 0) throw std::runtime_error("Invalid MC event weight");
        if (w == 0) continue;
        allWeight += w;

        // Match the starting point in data: exactly two tracks on the pair vertex.
        if (rcVtxNPrim != 2) continue;
        const bool unstoredVertex = nPrimVertices != nStoredVertices;
        const bool pass = nPrimSum == 2 && !unstoredVertex;
        // A missing vertex has at least five tracks in this UPCDst production.
        extraTracks.Fill(pass ? 0.5 : (unstoredVertex || nPrimSum > 6 ? 2.5 : 1.5), w);
        if (pass) {
            passWeight += w;
            passW2 += w * w;
        } else {
            failWeight += w;
            failW2 += w * w;
        }
    }

    const double pairWeight = passWeight + failWeight;
    if (!(passWeight > 0)) throw std::runtime_error("No passing weighted MC pairs");
    const double lossEmbedding = failWeight / pairWeight;
    // Independent weighted pass/fail sums, propagated through fail / (pass + fail).
    const double lossEmbeddingStat = std::hypot(lossEmbedding * std::sqrt(passW2),
                                               (1 - lossEmbedding) * std::sqrt(failW2)) / pairWeight;

    // =================================================================================
    // Part 3. The factor
    // =================================================================================
    double fNPrim = (1 - lossData) / (1 - lossEmbedding);

    printf("\nData, coherent rho (BBC mode 1, ULS - LS): pass %.0f, fail %.0f\n", nPassData, nFailData);
    printf("    ULS pass %.0f fail %.0f, LS pass %.0f fail %.0f\n", nPassSign[0], nFailSign[0], nPassSign[1], nFailSign[1]);
    printf("    loss_data      = %.6f +- %.6f (stat)\n", lossData, lossDataStat);
    printf("Weighted embedding, intermediate phi (BBC mode %d): %.0f pairs at a 2-4 track vertex, %.0f at a 2-track vertex\n", cutBbcVeto, allWeight, pairWeight);
    printf("    pass %.0f, fail %.0f\n", passWeight, failWeight);
    printf("    loss_embedding = %.6f +- %.6f (stat)\n", lossEmbedding, lossEmbeddingStat);
    printf("    eps(N_prim == 2) in the embedding, all pairs = %.6f (already in the MC efficiency)\n", passWeight / allWeight);
    printf("f_nprim = (1 - loss_data) / (1 - loss_embedding) = %.6f / %.6f = %.6f +- %.3f\n", 1 - lossData, 1 - lossEmbedding,
           fNPrim, nPrimFactorError);

    // ---------------------------------------------------------------------------------
    // Output file and summary
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "nprim_factor.root", "RECREATE");
    TParameter<double> parFactor("f_nprim", fNPrim);
    TParameter<double> parFactorErr("f_nprim_err", nPrimFactorError);
    TParameter<double> parLossData("loss_data", lossData);
    TParameter<double> parLossEmbedding("loss_embedding", lossEmbedding);
    parFactor.Write();
    parFactorErr.Write();
    parLossData.Write();
    parLossEmbedding.Write();
    extraTracks.Write();
    outFile->Close();

    FILE *summary = fopen(outDir + "nprim_factor.txt", "w");
    fprintf(summary, "# %s N_prim == 2 data/MC factor, variation %s\n", sampleName, variation.Data());
    fprintf(summary, "# data: coherent rho, %s, preselected with BBC mode 1 (either side)\n", inputRhoAllVertices);
    fprintf(summary, "#   BBC veto, vr <= %g cm, |vz - (%g)| <= %g cm, nhits >= %d, |nSigmaPion| < %g, %g < M < %g GeV/c^2,\n", cutVrMax,
            cutVzCentre, cutVzHalfWidth, cutNHitsMin, nSigmaPionMax, rhoMassMin, rhoMassMax);
    fprintf(summary, "#   |y| < %g, pair pT <= %g GeV/c, >= %d TOF-matched pion, ULS - LS\n", rhoYMax, rhoPtMax, nTofMatchedMin);
    fprintf(summary, "# embedding: intermediate phi, %s, weight = w_run_zdc(run,rate) * w_vz(mc_vz), BBC mode %d\n", minitreeFile, cutBbcVeto);
    fprintf(summary, "#   BBC veto, both kaons on one vertex, unlike sign, nhits_fit >= %d, |vz - (%g)| <= %g cm, vr <= %g cm,\n",
            cutNHitsMin + 1, cutVzCentre, cutVzHalfWidth, cutVrMax);
    fprintf(summary, "#   |y| < %g, %g < pair pT <= %g GeV/c, pair vertex with exactly 2 primary tracks\n", cutPairYMax, cutPairPtMin, cutPairPtMax);
    fprintf(summary, "data_uls_pass          %.0f\n", nPassSign[0]);
    fprintf(summary, "data_uls_fail          %.0f\n", nFailSign[0]);
    fprintf(summary, "data_ls_pass           %.0f\n", nPassSign[1]);
    fprintf(summary, "data_ls_fail           %.0f\n", nFailSign[1]);
    fprintf(summary, "data_pass              %.0f\n", nPassData);
    fprintf(summary, "data_fail              %.0f\n", nFailData);
    fprintf(summary, "loss_data              %.6f +- %.6f (stat)\n", lossData, lossDataStat);
    fprintf(summary, "# MC entries below are sums of event weights. Statistical errors use fixed maps.\n");
    fprintf(summary, "mc_pairs_vertex_2to4   %.6f\n", allWeight);
    fprintf(summary, "mc_pairs_vertex_2      %.6f\n", pairWeight);
    fprintf(summary, "mc_pass                %.6f\n", passWeight);
    fprintf(summary, "mc_fail                %.6f\n", failWeight);
    fprintf(summary, "loss_embedding         %.6f +- %.6f (stat)\n", lossEmbedding, lossEmbeddingStat);
    fprintf(summary, "mc_eps_nprim_all_pairs %.6f\n", passWeight / allWeight);
    fprintf(summary, "f_nprim                %.6f = %.6f / %.6f\n", fNPrim, 1 - lossData, 1 - lossEmbedding);
    fprintf(summary, "f_nprim_err            %.3f (assigned)\n", nPrimFactorError);
    fclose(summary);
}
