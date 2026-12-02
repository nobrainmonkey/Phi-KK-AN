// Check (read-only): coherent embedding, nominal selection and weights of results/coherent step 14.
// (1) efficiency in GENERATED |y| bins 0.25-0.5 at y<0 and y>0, split by generated vertex z;
// (2) efficiency against the generated pT of the softer kaon, in slices of pair pT.
// Reads only; prints.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>
#include <algorithm>
void coherent_eff_asymmetry_fine()
{
    TFile *f = TFile::Open("../../../results/coherent/output/mc_minitree/minitree.root");
    TTree *t = (TTree *)f->Get("mc");
    TFile *wf = TFile::Open("../../../results/coherent/output/nominal/mc_event_weights/mc_event_weights.root");
    TH2D *wRZ = (TH2D *)wf->Get("w_run_zdc");
    TH1D *wVz = (TH1D *)wf->Get("w_vz");
    TFile *sf = TFile::Open("../../../results/coherent/output/nominal/pt_shape_rho/pt_shape_rho.root");
    double B = ((TParameter<double> *)sf->Get("rho_b"))->GetVal(), C = ((TParameter<double> *)sf->Get("rho_c"))->GetVal(), S = ((TParameter<double> *)sf->Get("rho_s"))->GetVal();
    printf("b %.2f c %.4f s %.5f\n", B, C, S);
    Int_t run, bbcE, bbcW, nPV, nSV, nPS, rcBoth, rcSame, vtxNP, nhP, nhM;
    Float_t zdc, mcVz, mcPt, mcY, kpPt, kmPt, kpEta, kmEta, vx, vy, vz, rcMass, rcPt, rcY;
    t->SetBranchStatus("*", 0);
    const char *br[] = {"run", "zdc_rate", "mc_vz", "mc_pt", "mc_y", "bbc_east", "bbc_west", "n_prim_vertices", "n_stored_vertices", "n_prim_sum", "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim",
                        "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_mass", "rc_pt", "rc_y", "mc_kp_pt", "mc_km_pt", "mc_kp_eta", "mc_km_eta"};
    for (auto b : br) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("run", &run); t->SetBranchAddress("zdc_rate", &zdc); t->SetBranchAddress("mc_vz", &mcVz); t->SetBranchAddress("mc_pt", &mcPt);
    t->SetBranchAddress("mc_y", &mcY); t->SetBranchAddress("bbc_east", &bbcE); t->SetBranchAddress("bbc_west", &bbcW);
    t->SetBranchAddress("n_prim_vertices", &nPV); t->SetBranchAddress("n_stored_vertices", &nSV); t->SetBranchAddress("n_prim_sum", &nPS);
    t->SetBranchAddress("rc_both", &rcBoth); t->SetBranchAddress("rc_same_vertex", &rcSame); t->SetBranchAddress("rc_kp_vtx_nprim", &vtxNP);
    t->SetBranchAddress("rc_kp_nhits_fit", &nhP); t->SetBranchAddress("rc_km_nhits_fit", &nhM);
    t->SetBranchAddress("rc_kp_vx", &vx); t->SetBranchAddress("rc_kp_vy", &vy); t->SetBranchAddress("rc_kp_vz", &vz);
    t->SetBranchAddress("rc_mass", &rcMass); t->SetBranchAddress("rc_pt", &rcPt); t->SetBranchAddress("rc_y", &rcY);
    t->SetBranchAddress("mc_kp_pt", &kpPt); t->SetBranchAddress("mc_km_pt", &kmPt); t->SetBranchAddress("mc_kp_eta", &kpEta); t->SetBranchAddress("mc_km_eta", &kmEta);
    // (1) generated-y bins x vertex classes
    const int nz = 8; double zlo[nz] = {-40, -25, -15, -5, 0, 5, 15, 25}, zhi[nz] = {-25, -15, -5, 0, 5, 15, 25, 40};
    double gen[3][nz + 1] = {{0}}, sel[3][nz + 1] = {{0}};
    // (2) softer kaon pT bins x pair pT slices
    const int nk = 8; double kEdge[nk + 1] = {0, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.20, 0.30};
    const int np = 4; double pEdge[np + 1] = {0, 0.03, 0.05, 0.065, 0.10};
    double genK[np][nk] = {{0}}, selK[np][nk] = {{0}}, genP[np] = {0}, selP[np] = {0}, sumMinPt[np] = {0}, sumW[np] = {0};
    Long64_t n = t->GetEntries();
    for (Long64_t i = 0; i < n; i++)
    {
        t->GetEntry(i);
        if (run == -999) continue;
        double w = wRZ->GetBinContent(wRZ->FindBin(run, zdc)) * wVz->Interpolate(mcVz);
        if (w == 0) continue;
        double dip = 1 - C * std::exp(-mcPt * mcPt / (2 * S * S));
        w *= mcPt * std::exp(-B * mcPt * mcPt) * dip;
        if (std::abs(mcVz + 5) > 45) continue;
        bool pass = rcBoth == 1 && rcSame == 1 && vtxNP == 2 && nPS == 2 && nPV == nSV && bbcE == 0 && bbcW == 0 && nhP >= 21 && nhM >= 21 &&
                    std::abs(vz + 5) <= 45 && std::hypot(vx, vy) <= 5 && std::abs(rcY) < 0.5 && rcMass > 1.00 && rcMass < 1.04 && rcPt <= 0.1;
        // (1)
        if (mcPt <= 0.1)
        {
            int yb = mcY < -0.25 && mcY > -0.5 ? 0 : (std::abs(mcY) < 0.25 ? 1 : (mcY > 0.25 && mcY < 0.5 ? 2 : -1));
            if (yb >= 0)
            {
                gen[yb][nz] += w; if (pass) sel[yb][nz] += w;
                for (int k = 0; k < nz; k++) if (mcVz >= zlo[k] && mcVz < zhi[k]) { gen[yb][k] += w; if (pass) sel[yb][k] += w; }
            }
        }
        // (2)
        if (std::abs(mcY) < 0.5)
        {
            double kmin = std::min(kpPt, kmPt);
            for (int p = 0; p < np; p++)
                if (mcPt >= pEdge[p] && mcPt < pEdge[p + 1])
                {
                    genP[p] += w; sumMinPt[p] += w * kmin; sumW[p] += w; if (pass) selP[p] += w;
                    for (int k = 0; k < nk; k++) if (kmin >= kEdge[k] && kmin < kEdge[k + 1]) { genK[p][k] += w; if (pass) selK[p][k] += w; }
                }
        }
    }
    printf("(1) efficiency [%%] in generated y bins (-0.5,-0.25), (|y|<0.25), (0.25,0.5), by generated vz; last = all\n");
    for (int k = 0; k <= nz; k++)
    {
        if (k < nz) printf("vz %+4.0f to %+4.0f:", zlo[k], zhi[k]); else printf("all          :");
        for (int yb = 0; yb < 3; yb++) printf("  %.3f", 100 * sel[yb][k] / gen[yb][k]);
        printf("   ratio (+)/(-) = %.3f\n", sel[2][k] / gen[2][k] / (sel[0][k] / gen[0][k]));
    }
    printf("(2) pair pT slices: efficiency [%%], mean generated pT of the softer kaon [MeV/c]; then efficiency [%%] in bins of the softer kaon pT\n");
    printf("kaon pT bins:"); for (int k = 0; k < nk; k++) printf(" %.2f-%.2f", kEdge[k], kEdge[k + 1]); printf("\n");
    for (int p = 0; p < np; p++)
    {
        printf("pair pT %.3f-%.3f: eff %.3f, <min kaon pT> %.1f |", pEdge[p], pEdge[p + 1], 100 * selP[p] / genP[p], 1000 * sumMinPt[p] / sumW[p]);
        for (int k = 0; k < nk; k++) printf(" %6.3f(%4.1f%%)", genK[p][k] > 0 ? 100 * selK[p][k] / genK[p][k] : -1, 100 * genK[p][k] / genP[p]);
        printf("\n");
    }
}
