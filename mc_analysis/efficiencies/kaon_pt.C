// Run from mc_analysis/efficiencies/ after ../weights/write_friend.C:
//     root -l -b -q 'kaon_pt.C(0)'     coherent MC   (generated pair pT 0-0.15)  -> kaon_pt_coherent.root/.pdf
//     root -l -b -q 'kaon_pt.C(1)'     incoherent MC (generated pair pT 0-1)     -> kaon_pt_incoherent.root/.pdf
//
// Kaon pT and pair pT of the embedded phi -> K+ K-, every entry filled with the event weight
//     w = w_run_zdc(run, R) * w_vz(generated vz)       from ../weights/friend/<MC file name>
//
// Histograms:
//   mc_kaon_pt     generated pT of every generated kaon                      (2 entries per event)
//   mcrc_kaon_pt   generated pT of the generated kaons that have a reco track
//   rc_kaon_pt     reconstructed pT of those reco tracks
//   mc_pair_pt     generated pT of the K+K- pair                             (1 entry per event)
//   mcrc_pair_pt   generated pair pT of the events where BOTH kaons have a reco track
//   rc_pair_pt     reconstructed pair pT of those two reco tracks
//
// "has a reco track" = the generated kaon is matched to a reconstructed track
// (StUPCMCTrack::getRecoTrack). NO analysis cuts are applied: no vertex, hit, PID or
// multiplicity requirement, and the two reco tracks need not share a vertex.
// mcrc / mc is therefore the plain track (or pair) matching efficiency.
#include "Rtypes.h" // defines R__ADD_INCLUDE_PATH / R__LOAD_LIBRARY
// clang-format off
R__ADD_INCLUDE_PATH(../../mc/upcdst/include)
R__LOAD_LIBRARY(../lib/libUPCDst.so)
// clang-format on

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TLorentzVector.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TString.h"
#include <cstdio>

#include "StUPCEvent.h"
#include "StUPCTrack.h"
#include "StUPCMCTrack.h"

void kaon_pt(int sample = 0, Long64_t maxEventsPerFile = -1)
{
    const double kaonMass = 0.493677; // GeV/c^2

    // ---------------------------------------------------------------------------------
    // MC files of the sample: 0 = coherent (pT 0-0.15), 1 = incoherent (pT 0-1)
    // ---------------------------------------------------------------------------------
    const int nFiles = 10;
    const char *coherentFiles[nFiles] = {
        "rcf_pT0to0p15_vz18p6_0.root", "rcf_pT0to0p15_vz18p6_1.root",
        "osc_pT0to0p15_vz18p6_0.root", "osc_pT0to0p15_vz18p6_1.root", "osc_pT0to0p15_vz18p6_2.root",
        "osc_pT0to0p15_vz40_0.root", "osc_pT0to0p15_vz40_1.root", "osc_pT0to0p15_vz40_2.root",
        "osc_pT0to0p15_vz40_3.root", "osc_pT0to0p15_vz40_4.root"};
    const char *incoherentFiles[nFiles] = {
        "rcf_pT0to1_vz18p6_0.root", "rcf_pT0to1_vz18p6_1.root",
        "osc_pT0to1_vz18p6_0.root", "osc_pT0to1_vz18p6_1.root", "osc_pT0to1_vz18p6_2.root",
        "osc_pT0to1_vz40_0.root", "osc_pT0to1_vz40_1.root", "osc_pT0to1_vz40_2.root",
        "osc_pT0to1_vz40_3.root", "osc_pT0to1_vz40_4.root"};
    const char *sampleName = sample == 0 ? "coherent" : "incoherent";

    // ---------------------------------------------------------------------------------
    // Histograms (Sumw2: errors from the sum of w^2)
    // ---------------------------------------------------------------------------------
    double kaonPtMax = sample == 0 ? 0.30 : 0.80; // GeV/c
    double pairPtMax = sample == 0 ? 0.15 : 1.00; // GeV/c
    gROOT->cd();
    TH1D *mcKaonPt = new TH1D("mc_kaon_pt", ";kaon p_{T} [GeV/c];weighted kaons", 60, 0, kaonPtMax);
    TH1D *mcrcKaonPt = new TH1D("mcrc_kaon_pt", ";kaon p_{T} [GeV/c];weighted kaons", 60, 0, kaonPtMax);
    TH1D *rcKaonPt = new TH1D("rc_kaon_pt", ";kaon p_{T} [GeV/c];weighted kaons", 60, 0, kaonPtMax);
    TH1D *mcPairPt = new TH1D("mc_pair_pt", ";pair p_{T} [GeV/c];weighted pairs", 50, 0, pairPtMax);
    TH1D *mcrcPairPt = new TH1D("mcrc_pair_pt", ";pair p_{T} [GeV/c];weighted pairs", 50, 0, pairPtMax);
    TH1D *rcPairPt = new TH1D("rc_pair_pt", ";pair p_{T} [GeV/c];weighted pairs", 50, 0, pairPtMax);
    mcKaonPt->Sumw2();
    mcrcKaonPt->Sumw2();
    rcKaonPt->Sumw2();
    mcPairPt->Sumw2();
    mcrcPairPt->Sumw2();
    rcPairPt->Sumw2();

    // ---------------------------------------------------------------------------------
    // Loop over the MC files
    // ---------------------------------------------------------------------------------
    for (int f = 0; f < nFiles; f++)
    {
        const char *fileName = sample == 0 ? coherentFiles[f] : incoherentFiles[f];

        TFile *mcFile = TFile::Open(Form("../../mc/%s", fileName));
        TTree *upcTree = (TTree *)mcFile->Get("mUPCTree");
        upcTree->AddFriend("weights", Form("../weights/friend/%s", fileName)); // same file name

        StUPCEvent *event = nullptr;
        Float_t w = 0; // event weight from the friend tree
        upcTree->SetBranchAddress("mUPCEvent", &event);
        upcTree->SetBranchAddress("w", &w);

        Long64_t nEvents = upcTree->GetEntries();
        if (maxEventsPerFile > 0 && maxEventsPerFile < nEvents) nEvents = maxEventsPerFile;
        printf("%s: %lld events\n", fileName, nEvents);

        // -----------------------------------------------------------------------------
        // Loop over the events
        // -----------------------------------------------------------------------------
        for (Long64_t i = 0; i < nEvents; i++)
        {
            upcTree->GetEntry(i); // reads the event and its weight w
            if (w == 0) continue; // not in the good-run data

            // The two generated kaons: MC tracks without a parent.
            StUPCMCTrack *mcKaon[2] = {nullptr, nullptr};
            int nGenerated = 0;
            for (int t = 0; t < event->getNumberOfMCTracks(); t++)
            {
                StUPCMCTrack *mcTrack = event->getMCTrack(t);
                if (mcTrack->getParentTrack()) continue; // a secondary
                if (nGenerated < 2) mcKaon[nGenerated] = mcTrack;
                nGenerated++;
            }
            if (nGenerated != 2) continue;

            // Generated kaons and pair.
            TLorentzVector mcVector[2];
            for (int k = 0; k < 2; k++)
            {
                mcVector[k].SetPtEtaPhiM(mcKaon[k]->getPt(), mcKaon[k]->getEta(), mcKaon[k]->getPhi(), kaonMass);
                mcKaonPt->Fill(mcKaon[k]->getPt(), w);
            }
            TLorentzVector mcPair = mcVector[0] + mcVector[1];
            mcPairPt->Fill(mcPair.Pt(), w);

            // Reconstructed track of each generated kaon (null if the kaon was not reconstructed).
            StUPCTrack *rcKaon[2] = {nullptr, nullptr};
            TLorentzVector rcVector[2];
            for (int k = 0; k < 2; k++)
            {
                rcKaon[k] = mcKaon[k]->getRecoTrack();
                if (!rcKaon[k]) continue;
                rcKaon[k]->getLorentzVector(rcVector[k], kaonMass);
                mcrcKaonPt->Fill(mcKaon[k]->getPt(), w); // generated pT of a reconstructed kaon
                rcKaonPt->Fill(rcKaon[k]->getPt(), w);   // its reconstructed pT
            }

            // Pair: both kaons reconstructed.
            if (rcKaon[0] && rcKaon[1])
            {
                TLorentzVector rcPair = rcVector[0] + rcVector[1];
                mcrcPairPt->Fill(mcPair.Pt(), w); // generated pair pT
                rcPairPt->Fill(rcPair.Pt(), w);   // reconstructed pair pT
            }
        }
        mcFile->Close();
    }

    printf("%s, weighted: kaons MC %.0f, MCRC %.0f (%.1f%%); pairs MC %.0f, MCRC %.0f (%.1f%%)\n", sampleName, mcKaonPt->Integral(),
           mcrcKaonPt->Integral(), 100 * mcrcKaonPt->Integral() / mcKaonPt->Integral(), mcPairPt->Integral(), mcrcPairPt->Integral(),
           100 * mcrcPairPt->Integral() / mcPairPt->Integral());

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *out = new TFile(Form("kaon_pt_%s.root", sampleName), "RECREATE");
    mcKaonPt->Write();
    mcrcKaonPt->Write();
    rcKaonPt->Write();
    mcPairPt->Write();
    mcrcPairPt->Write();
    rcPairPt->Write();
    out->Close();

    // ---------------------------------------------------------------------------------
    // Plot: kaon pT (left) and pair pT (right); MC, MCRC and RC overlaid, log y
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 600);
    canvas->Divide(2, 1);
    TH1D *mcHist[2] = {mcKaonPt, mcPairPt};
    TH1D *mcrcHist[2] = {mcrcKaonPt, mcrcPairPt};
    TH1D *rcHist[2] = {rcKaonPt, rcPairPt};
    const char *what[2] = {"kaons", "pairs (both kaons reconstructed)"};
    for (int pad = 0; pad < 2; pad++)
    {
        canvas->cd(pad + 1);
        gPad->SetTopMargin(0.14);
        mcHist[pad]->SetLineColor(kBlack);
        mcrcHist[pad]->SetLineColor(kBlue);
        rcHist[pad]->SetLineColor(kRed);
        rcHist[pad]->SetMarkerColor(kRed);
        rcHist[pad]->SetMarkerStyle(20);
        rcHist[pad]->SetMarkerSize(0.5);
        mcHist[pad]->SetMinimum(0.5 * mcrcHist[pad]->GetMinimum(0));
        mcHist[pad]->SetMaximum(20 * mcHist[pad]->GetMaximum());
        mcHist[pad]->Draw("HIST");
        mcrcHist[pad]->Draw("HIST SAME");
        rcHist[pad]->Draw("E SAME");
        TLegend *legend = new TLegend(0.14, 0.72, 0.75, 0.87);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->AddEntry(mcHist[pad], "MC: generated", "l");
        legend->AddEntry(mcrcHist[pad], "MCRC: generated p_{T}, reconstructed", "l");
        legend->AddEntry(rcHist[pad], "RC: reconstructed p_{T}", "lp");
        legend->Draw();
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.035);
        text.DrawLatex(0.10, 0.95, Form("%s MC, %s", sampleName, what[pad]));
        text.DrawLatex(0.10, 0.905, "event weight w_{run,zdc} #times w_{vz}; no analysis cuts");
    }
    canvas->Print(Form("kaon_pt_%s.pdf", sampleName));
}
