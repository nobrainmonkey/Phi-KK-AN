// Check (read-only): incoherent embedding, nominal selection (without the PID weight) and event x pT weights;
// pair efficiency of even and odd source entries per MC file. Reads only; prints.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include <cmath>
#include <cstdio>
void incoherent_half_parity()
{
    TFile *f = TFile::Open("../../../results/incoherent/output/mc_minitree/minitree.root");
    TTree *t = (TTree *)f->Get("mc");
    TFile *wf = TFile::Open("../../../results/incoherent/output/nominal/mc_event_weights/mc_event_weights.root");
    TH2D *wRZ = (TH2D *)wf->Get("w_run_zdc");
    TH1D *wVz = (TH1D *)wf->Get("w_vz");
    const double B = 3.39493;
    Int_t run, bbcE, bbcW, nPV, nSV, nPS, rcBoth, rcSame, vtxNP, nhP, nhM, fileIndex;
    Long64_t entry;
    Float_t zdc, mcVz, mcPt, mcY, vx, vy, vz, rcMass, rcPt, rcY;
    t->SetBranchStatus("*", 0);
    const char *br[] = {"entry", "file_index", "run", "zdc_rate", "mc_vz", "mc_pt", "mc_y", "bbc_east", "bbc_west", "n_prim_vertices", "n_stored_vertices", "n_prim_sum", "rc_both", "rc_same_vertex",
                        "rc_kp_vtx_nprim", "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_mass", "rc_pt", "rc_y"};
    for (auto b : br) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("entry", &entry); t->SetBranchAddress("file_index", &fileIndex);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("zdc_rate", &zdc); t->SetBranchAddress("mc_vz", &mcVz); t->SetBranchAddress("mc_pt", &mcPt);
    t->SetBranchAddress("mc_y", &mcY); t->SetBranchAddress("bbc_east", &bbcE); t->SetBranchAddress("bbc_west", &bbcW);
    t->SetBranchAddress("n_prim_vertices", &nPV); t->SetBranchAddress("n_stored_vertices", &nSV); t->SetBranchAddress("n_prim_sum", &nPS);
    t->SetBranchAddress("rc_both", &rcBoth); t->SetBranchAddress("rc_same_vertex", &rcSame); t->SetBranchAddress("rc_kp_vtx_nprim", &vtxNP);
    t->SetBranchAddress("rc_kp_nhits_fit", &nhP); t->SetBranchAddress("rc_km_nhits_fit", &nhM);
    t->SetBranchAddress("rc_kp_vx", &vx); t->SetBranchAddress("rc_kp_vy", &vy); t->SetBranchAddress("rc_kp_vz", &vz);
    t->SetBranchAddress("rc_mass", &rcMass); t->SetBranchAddress("rc_pt", &rcPt); t->SetBranchAddress("rc_y", &rcY);
    double gen[10][2] = {{0}}, sel[10][2] = {{0}}, sel2[10][2] = {{0}}, gen2[10][2] = {{0}};
    double ugen[10][2] = {{0}}, usel[10][2] = {{0}};
    Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; i++)
    {
        t->GetEntry(i);
        if (std::abs(mcVz + 5) > 45 || std::abs(mcY) >= 0.5 || mcPt <= 0.3 || mcPt >= 0.9) continue;
        bool pass = rcBoth == 1 && rcSame == 1 && vtxNP == 2 && nPS == 2 && nPV == nSV && !(bbcE != 0 && bbcW != 0) && nhP >= 21 && nhM >= 21 &&
                    std::abs(vz + 5) <= 45 && std::hypot(vx, vy) <= 5 && std::abs(rcY) < 0.5 && rcMass > 1.00 && rcMass < 1.04 && rcPt > 0.3 && rcPt < 0.9;
        int h = entry % 2;
        ugen[fileIndex][h] += 1; if (pass) usel[fileIndex][h] += 1;
        if (run == -999) continue;
        double w = wRZ->GetBinContent(wRZ->FindBin(run, zdc)) * wVz->Interpolate(mcVz) * mcPt * std::exp(-B * mcPt * mcPt);
        if (w == 0) continue;
        gen[fileIndex][h] += w; gen2[fileIndex][h] += w * w;
        if (pass) { sel[fileIndex][h] += w; sel2[fileIndex][h] += w * w; }
    }
    double G[2] = {0}, S[2] = {0}, Gr[2] = {0}, Sr[2] = {0};
    printf("file  unweighted eff even/odd   odd/even-1 [%%]   weighted eff even/odd   odd/even-1 [%%]   weighted share of the generated\n");
    double Gtot = 0; for (int k = 0; k < 10; k++) Gtot += gen[k][0] + gen[k][1];
    for (int k = 0; k < 10; k++)
    {
        double ue = usel[k][0] / ugen[k][0], uo = usel[k][1] / ugen[k][1], we = sel[k][0] / gen[k][0], wo = sel[k][1] / gen[k][1];
        printf("%d   %.4f %.4f   %+6.2f    %.4f %.4f   %+6.2f   %.3f\n", k, ue, uo, 100 * (uo / ue - 1), we, wo, 100 * (wo / we - 1), (gen[k][0] + gen[k][1]) / Gtot);
        for (int h = 0; h < 2; h++) { G[h] += gen[k][h]; S[h] += sel[k][h]; if (k < 2) { Gr[h] += gen[k][h]; Sr[h] += sel[k][h]; } }
    }
    printf("all files, weighted: even %.5f odd %.5f, odd/even - 1 = %+.2f%%\n", S[0] / G[0], S[1] / G[1], 100 * (S[1] / G[1] / (S[0] / G[0]) - 1));
    printf("RCF files, weighted: even %.5f odd %.5f, odd/even - 1 = %+.2f%%\n", Sr[0] / Gr[0], Sr[1] / Gr[1], 100 * (Sr[1] / Gr[1] / (Sr[0] / Gr[0]) - 1));
}
