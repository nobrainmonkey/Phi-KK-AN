// Run from plots/events/n_prim_cut:  root -l -b -q nprim_embed.C
// phi embedding: loss from the event N_prim == 2 cut, split by where the extra primaries sit
// (pair vertex / other vertex) and what made them (the embedded phi: MC-matched track; or the
// zero-bias event: unmatched track, or a > 4-track vertex, which the UPCDst does not store).
// Coherent: pT 0-0.15 samples, reco pT < 0.1. Incoherent: pT 0-1 samples, reco 0.3 < pT < 0.9.
#include "Rtypes.h"
// clang-format off
R__ADD_INCLUDE_PATH(../../../mc/upcdst/include)
R__LOAD_LIBRARY(../../../mc_analysis/lib/libUPCDst.so)
// clang-format on
#include "TFile.h"
#include "TTree.h"
#include "TLorentzVector.h"
#include "StUPCEvent.h"
#include "StUPCTrack.h"
#include "StUPCVertex.h"
#include "StUPCMCTrack.h"
#include <cmath>
#include <cstdio>
#include <map>

StUPCTrack *bestRecoTrack(const StUPCMCTrack *mc)
{
    StUPCTrack *best = nullptr;
    for (Int_t k = 0; k < mc->getNumberOfRecoTracks(); ++k)
    {
        StUPCTrack *rc = mc->getRecoTrack(k);
        if (!rc) continue;
        if (!best || rc->getQaTruth() > best->getQaTruth() ||
            (rc->getQaTruth() == best->getQaTruth() && rc->getNhitsFit() > best->getNhitsFit()))
            best = rc;
    }
    return best;
}

// Counters for one selection. Pair vertex has 2-4 primaries (stored); "own2" = exactly 2.
struct Count
{
    double all = 0, own2 = 0, pass = 0;
    double otherZB = 0, otherPhi = 0;   // own == 2, fails: extras at other vertices; any MC-matched -> phi
    double sameZB = 0, samePhi = 0;     // own 3-4: extra at the pair vertex; MC-matched -> phi
    double rateOwn2[4] = {}, rateZB[4] = {}; // own == 2 and zero-bias other-vertex fails, per ZDC rate bin
    std::map<int, double> fillOwn2, fillZB;   // the same per fill
};

void run(const char **files, int nFiles, int sel, Count &c, Long64_t maxPerFile)
{
    const double kaonMass = 0.493677;
    const double rateEdges[5] = {1.5, 2.5, 3.0, 3.5, 4.5}; // kHz
    for (int f = 0; f < nFiles; f++)
    {
        TFile *in = TFile::Open(files[f]);
        TTree *tree = (TTree *)in->Get("mUPCTree");
        StUPCEvent *evt = nullptr;
        tree->SetBranchAddress("mUPCEvent", &evt);
        Long64_t n = tree->GetEntries();
        if (maxPerFile > 0 && maxPerFile < n) n = maxPerFile;
        printf("%s: %lld events\n", files[f], n);
        for (Long64_t e = 0; e < n; e++)
        {
            tree->GetEntry(e);
            if ((evt->getLastDSM1() >> 1) & 3) continue; // BBC veto from the zero-bias event
            if (evt->getNumberOfMCTracks() < 2) continue;
            StUPCTrack *k1 = bestRecoTrack(evt->getMCTrack(0)); // MC tracks 0, 1: phi daughters
            StUPCTrack *k2 = bestRecoTrack(evt->getMCTrack(1));
            if (!k1 || !k2 || k1->getVertexId() != k2->getVertexId()) continue;
            if (k1->getCharge() * k2->getCharge() >= 0) continue;
            if (k1->getNhitsFit() < 21 || k2->getNhitsFit() < 21) continue; // data nhits >= 20
            StUPCVertex *own = nullptr;
            int nStored = evt->getNumberOfVertices(), sum = 0;
            for (int v = 0; v < nStored; v++)
            {
                StUPCVertex *vtx = evt->getVertex(v);
                sum += vtx->getNPrimaryTracks();
                if (vtx->getId() == k1->getVertexId()) own = vtx;
            }
            if (!own) continue;
            if (std::abs(own->getPosZ() + 5) > 45 || std::hypot(own->getPosX(), own->getPosY()) > 5) continue;
            TLorentzVector p1, p2;
            k1->getLorentzVector(p1, kaonMass);
            k2->getLorentzVector(p2, kaonMass);
            TLorentzVector pair = p1 + p2;
            if (std::abs(pair.Rapidity()) >= 0.5) continue;
            if (sel == 0 && pair.Pt() >= 0.1) continue;
            if (sel == 1 && !(pair.Pt() > 0.3 && pair.Pt() < 0.9)) continue;

            int nOwn = own->getNPrimaryTracks();
            bool unstored = (int)evt->getNPrimVertices() != nStored;
            bool phiSame = false, phiOther = false;
            for (int t = 0; t < evt->getNumberOfTracks(); t++)
            {
                StUPCTrack *trk = evt->getTrack(t);
                if (trk == k1 || trk == k2 || !trk->getMCTrack()) continue;
                if (trk->getVertexId() == own->getId()) phiSame = true;
                else phiOther = true;
            }
            double rate = evt->getZDCCoincRate() / 1000;
            int rb = -1;
            for (int k = 0; k < 4; k++)
                if (rate >= rateEdges[k] && rate < rateEdges[k + 1]) rb = k;

            c.all++;
            if (nOwn > 2)
            {
                if (phiSame) c.samePhi++;
                else c.sameZB++;
                continue;
            }
            c.own2++;
            if (rb >= 0) c.rateOwn2[rb]++;
            c.fillOwn2[evt->getFillNumber()]++;
            if (sum == 2 && !unstored) { c.pass++; continue; }
            if (phiOther) c.otherPhi++;
            else
            {
                c.otherZB++;
                if (rb >= 0) c.rateZB[rb]++;
                c.fillZB[evt->getFillNumber()]++;
            }
        }
        in->Close();
    }
}

void nprim_embed(Long64_t maxPerFile = -1)
{
    const char *coh[10] = {"../../../mc/rcf_pT0to0p15_vz18p6_0.root", "../../../mc/rcf_pT0to0p15_vz18p6_1.root",
                           "../../../mc/osc_pT0to0p15_vz18p6_0.root", "../../../mc/osc_pT0to0p15_vz18p6_1.root",
                           "../../../mc/osc_pT0to0p15_vz18p6_2.root", "../../../mc/osc_pT0to0p15_vz40_0.root",
                           "../../../mc/osc_pT0to0p15_vz40_1.root", "../../../mc/osc_pT0to0p15_vz40_2.root",
                           "../../../mc/osc_pT0to0p15_vz40_3.root", "../../../mc/osc_pT0to0p15_vz40_4.root"};
    const char *inc[5] = {"../../../mc/rcf_pT0to1_vz18p6_0.root", "../../../mc/rcf_pT0to1_vz18p6_1.root",
                          "../../../mc/osc_pT0to1_vz18p6_0.root", "../../../mc/osc_pT0to1_vz18p6_1.root",
                          "../../../mc/osc_pT0to1_vz18p6_2.root"};
    Count c[2];
    run(coh, 10, 0, c[0], maxPerFile);
    run(inc, 5, 1, c[1], maxPerFile);

    const char *name[2] = {"coherent (reco pT < 0.1)", "incoherent (reco 0.3 < pT < 0.9)"};
    for (int s = 0; s < 2; s++)
    {
        printf("\n=== %s: %.0f pairs at a 2-4 track vertex, %.0f at a 2-track vertex\n", name[s], c[s].all, c[s].own2);
        printf("pair vertex == 2 (as the rho file): f_loss %.4f = zero-bias %.4f + phi-made %.4f\n",
               (c[s].otherZB + c[s].otherPhi) / c[s].own2, c[s].otherZB / c[s].own2, c[s].otherPhi / c[s].own2);
        printf("pair vertex 3-4 (of all): zero-bias %.4f, phi-made %.4f\n", c[s].sameZB / c[s].all, c[s].samePhi / c[s].all);
        printf("eps(N_prim == 2) = pass / all = %.4f\n", c[s].pass / c[s].all);
        printf("zero-bias other-vertex loss vs ZDC rate (1.5-2.5, 2.5-3.0, 3.0-3.5, 3.5-4.5 kHz):");
        for (int k = 0; k < 4; k++) printf(" %.4f", c[s].rateZB[k] / c[s].rateOwn2[k]);
        printf("\nzero-bias other-vertex loss per fill:");
        for (auto &fl : c[s].fillOwn2) printf(" %d: %.4f (%.0f)", fl.first, c[s].fillZB[fl.first] / fl.second, fl.second);
        printf("\n");
    }
}
