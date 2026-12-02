// Run from mc_analysis/step2_incoherent/:
//     root -l -b -q read_minitree.C                                                  phi slope b=3.4299 -> read_minitree_ptweight.root
//     root -l -b -q 'read_minitree.C(true, 4.2621089939, "read_minitree_rho.root")'  rho slope b=4.2621 -> read_minitree_rho.root
//     root -l -b -q 'read_minitree.C(false)'                                         flat in pT         -> read_minitree.root
//
// Reads the incoherent MC minitree (sample 1, generated pair pT 0-1 GeV/c) and outputs
// histograms for both:
//   1. Bin-by-bin efficiency correction (measured grid: 7 pT bins x 5 y bins)
//   2. Unfolding (truth grid: 9 pT bins x 7 y bins + response matrices)
//
// pT weight: the MC is generated flat in pair pT. With applyPtWeight = true every generated phi
// gets the weight
//     w * pT * exp(-b * pT^2)        pT = GENERATED pair pT
// with b = 3.43 (GeV/c)^-2 fitted to the incoherent phi data pT spectrum.
// Rapidity weight: 1 (flat, nominal).
//
// PID efficiency (applyPid = true, the default): every RECONSTRUCTED pair is also weighted with
//     pid_p = probability that the pair passes chi2_KK <= 10 and chi2_pipi >= 15,
// from TOF-identified kaons at the two reconstructed kaon momenta. pid_p is read from the friend
// tree ../../data_analysis/PID/incoherent/pid_friend.root (made by PIDPoss.C and PIDMCTree.C there).
// The generated histograms do not get it, so rc/mc and mcrc/mc contain the PID efficiency.
// The reconstructed histograms without pid_p are kept as rc*NoPidHist, and
//     effPid*Hist = rc (with pid_p) / rc (without)
// is the PID efficiency alone. With applyPid = false the macro is what it was before:
//     root -l -b -q 'read_minitree.C(true, 3.4298629752, "", false)'

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include <cmath>
#include <cstdio>

void read_minitree(bool applyPtWeight = true, double ptShapeB = 3.4298629752, const char *outFileName = "", bool applyPid = true)
{
    TH1::SetDefaultSumw2(kTRUE);

    // ---------------------------------------------------------------------------------
    // Cuts (incoherent data selection, see data_analysis/README.md)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04; // GeV/c^2
    const double pairPtMin = 0.3, pairPtMax = 0.9; // GeV/c, incoherent

    // ---------------------------------------------------------------------------------
    // Analysis bins (reconstructed), and truth bins with extra outer bins for unfolding
    // ---------------------------------------------------------------------------------
    const int nPtBins = 7;
    double ptEdges[nPtBins + 1] = {0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900};
    const int nYBins = 5;
    double yEdges[nYBins + 1] = {-0.50, -0.30, -0.10, 0.10, 0.30, 0.50};

    const int nPtTruthBins = 9;
    double ptTruthEdges[nPtTruthBins + 1] = {0.200, 0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900, 1.000};
    const int nYTruthBins = 7;
    double yTruthEdges[nYTruthBins + 1] = {-0.55, -0.50, -0.30, -0.10, 0.10, 0.30, 0.50, 0.55};

    // ---------------------------------------------------------------------------------
    // Generated pT shape: pT * exp(-b * pT^2) (nominal phi b = 3.43; rho b = 4.24)
    // ---------------------------------------------------------------------------------
    double ptShapeMean = 0;
    for (int step = 0; step < 2000; step++)
    {
        double pt = 1.0 * (step + 0.5) / 2000;
        ptShapeMean += pt * std::exp(-ptShapeB * pt * pt) / 2000;
    }

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../efficiencies/minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");
    // PID pass probability of every reconstructed pair: a friend tree, same entries, same order
    if (applyPid) tree->AddFriend("pid", "../../data_analysis/PID/incoherent/pid_friend.root");

    Int_t sample = 0;
    Float_t w;
    Float_t mcVz, mcPt, mcY;
    Int_t bbcEast, bbcWest;
    Int_t nPrimVertices, nStoredVertices, nPrimSum;
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;
    Int_t kpNHitsFit, kmNHitsFit;
    Float_t kpVx, kpVy, kpVz;
    Float_t rcMass, rcPt, rcY;
    Float_t pidP = 1; // stays 1 if applyPid is false

    tree->SetBranchStatus("*", 0);
    for (const char *br : {"sample", "w", "mc_vz", "mc_pt", "mc_y",
                           "bbc_east", "bbc_west", "n_prim_vertices", "n_stored_vertices", "n_prim_sum",
                           "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim",
                           "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz",
                           "rc_mass", "rc_pt", "rc_y"})
        tree->SetBranchStatus(br, 1);

    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("bbc_east", &bbcEast);
    tree->SetBranchAddress("bbc_west", &bbcWest);
    tree->SetBranchAddress("n_prim_vertices", &nPrimVertices);
    tree->SetBranchAddress("n_stored_vertices", &nStoredVertices);
    tree->SetBranchAddress("n_prim_sum", &nPrimSum);
    tree->SetBranchAddress("rc_both", &rcBoth);
    tree->SetBranchAddress("rc_same_vertex", &rcSameVertex);
    tree->SetBranchAddress("rc_kp_vtx_nprim", &kpVtxNPrim);
    tree->SetBranchAddress("rc_kp_nhits_fit", &kpNHitsFit);
    tree->SetBranchAddress("rc_km_nhits_fit", &kmNHitsFit);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    if (applyPid)
    {
        tree->SetBranchStatus("pid_p", 1);
        tree->SetBranchAddress("pid_p", &pidP); // plain name, as for "w"
    }

    // ---------------------------------------------------------------------------------
    // Histograms
    // ---------------------------------------------------------------------------------
    // A. Truth-binned histograms (9 pT bins x 7 y bins)
    TH1D *mcPtHist   = new TH1D("mcPtHist", "Generated pT (Truth Grid); pT [GeV/c]; Weighted Events", nPtTruthBins, ptTruthEdges);
    TH1D *mcYHist    = new TH1D("mcYHist", "Generated y (Truth Grid); y; Weighted Events", nYTruthBins, yTruthEdges);
    TH2D *mcPtYHist  = new TH2D("mcPtYHist", "Generated pT vs y (Truth Grid); pT [GeV/c]; y", nPtTruthBins, ptTruthEdges, nYTruthBins, yTruthEdges);

    TH1D *mcrcPtHist  = new TH1D("mcrcPtHist", "Selected Events at Truth pT; mc pT [GeV/c]; Weighted Events", nPtTruthBins, ptTruthEdges);
    TH1D *mcrcYHist   = new TH1D("mcrcYHist", "Selected Events at Truth y; mc y; Weighted Events", nYTruthBins, yTruthEdges);
    TH2D *mcrcPtYHist = new TH2D("mcrcPtYHist", "Selected Events at Truth pT vs y; mc pT [GeV/c]; mc y", nPtTruthBins, ptTruthEdges, nYTruthBins, yTruthEdges);

    // B. Measured-grid histograms (7 pT bins x 5 y bins) -> for bin-by-bin efficiency
    TH1D *mcPtMeasHist  = new TH1D("mcPtMeasHist", "Generated pT (Measured Grid); pT [GeV/c]; Weighted Events", nPtBins, ptEdges);
    TH1D *mcYMeasHist   = new TH1D("mcYMeasHist", "Generated y (Measured Grid); y; Weighted Events", nYBins, yEdges);
    TH2D *mcPtYMeasHist = new TH2D("mcPtYMeasHist", "Generated pT vs y (Measured Grid); pT [GeV/c]; y", nPtBins, ptEdges, nYBins, yEdges);

    TH1D *rcPtHist   = new TH1D("rcPtHist", "Reconstructed pT (Measured Grid); rc pT [GeV/c]; Weighted Events", nPtBins, ptEdges);
    TH1D *rcYHist    = new TH1D("rcYHist", "Reconstructed y (Measured Grid); rc y; Weighted Events", nYBins, yEdges);
    TH2D *rcPtYHist  = new TH2D("rcPtYHist", "Reconstructed pT vs y (Measured Grid); rc pT [GeV/c]; rc y", nPtBins, ptEdges, nYBins, yEdges);

    // The same reconstructed histograms WITHOUT pid_p, to get the PID efficiency alone
    TH1D *rcPtNoPidHist   = new TH1D("rcPtNoPidHist", "Reconstructed pT, no PID weight; rc pT [GeV/c]; Weighted Events", nPtBins, ptEdges);
    TH1D *rcYNoPidHist    = new TH1D("rcYNoPidHist", "Reconstructed y, no PID weight; rc y; Weighted Events", nYBins, yEdges);
    TH2D *rcPtYNoPidHist  = new TH2D("rcPtYNoPidHist", "Reconstructed pT vs y, no PID weight; rc pT [GeV/c]; rc y", nPtBins, ptEdges, nYBins, yEdges);

    // C. Response matrices
    TH2D *respPtHist = new TH2D("respPtHist", "Response Matrix pT; rc pT [GeV/c]; mc pT [GeV/c]",
                                nPtBins, ptEdges, nPtTruthBins, ptTruthEdges);
    TH2D *respYHist  = new TH2D("respYHist", "Response Matrix y; rc y; mc y",
                                nYBins, yEdges, nYTruthBins, yTruthEdges);

    double sumGenerated = 0;
    double sumSelected = 0;      // with pid_p
    double sumSelectedNoPid = 0; // without pid_p

    // ---------------------------------------------------------------------------------
    // Loop over generated phi (sample == 1: incoherent)
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != 1) continue; // incoherent sample only

        double ptWeight = 1;
        if (applyPtWeight)
        {
            ptWeight = mcPt * std::exp(-ptShapeB * mcPt * mcPt) / ptShapeMean;
        }
        double weight = w * ptWeight;

        bool inDenominator = std::abs(mcVz - vzCentre) <= vzHalfWidth;
        if (inDenominator)
        {
            sumGenerated += weight;

            bool mcInY  = std::abs(mcY) < pairYMax;
            bool mcInPt = mcPt > pairPtMin && mcPt < pairPtMax;

            if (mcInY) mcPtHist->Fill(mcPt, weight);
            if (mcInPt) mcYHist->Fill(mcY, weight);
            mcPtYHist->Fill(mcPt, mcY, weight);

            if (mcInY) mcPtMeasHist->Fill(mcPt, weight);
            if (mcInPt) mcYMeasHist->Fill(mcY, weight);
            mcPtYMeasHist->Fill(mcPt, mcY, weight);
        }

        // Reconstructed cuts
        bool passBoth       = rcBoth == 1;
        bool passSameVertex = rcSameVertex == 1;
        bool passVertexMult = kpVtxNPrim == 2;
        bool passNPrim      = nPrimSum == 2 && nPrimVertices == nStoredVertices;
        bool passBbc        = bbcEast == 0 && bbcWest == 0;
        bool passHits       = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;
        bool passVz         = std::abs(kpVz - vzCentre) <= vzHalfWidth;
        bool passVr         = std::hypot(kpVx, kpVy) <= vrMax;
        bool passY          = std::abs(rcY) < pairYMax;
        bool passMass       = rcMass > massLow && rcMass < massHigh;
        bool passPt         = rcPt > pairPtMin && rcPt < pairPtMax;

        if (!passBoth) continue;
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        // Reconstructed weight: the event and pT weight times the PID pass probability.
        // Only the reconstructed (numerator) side gets pid_p.
        double weightRc = weight * pidP;

        sumSelected += weightRc;
        sumSelectedNoPid += weight;

        rcPtHist->Fill(rcPt, weightRc);
        rcYHist->Fill(rcY, weightRc);
        rcPtYHist->Fill(rcPt, rcY, weightRc);

        rcPtNoPidHist->Fill(rcPt, weight);
        rcYNoPidHist->Fill(rcY, weight);
        rcPtYNoPidHist->Fill(rcPt, rcY, weight);

        mcrcPtHist->Fill(mcPt, weightRc);
        mcrcYHist->Fill(mcY, weightRc);
        mcrcPtYHist->Fill(mcPt, mcY, weightRc);

        respPtHist->Fill(rcPt, mcPt, weightRc);
        respYHist->Fill(rcY, mcY, weightRc);
    }

    if (applyPtWeight) printf("incoherent MC, pT weight with b = %.2f (GeV/c)^-2; sums of weights\n", ptShapeB);
    else printf("incoherent MC, no pT weight; sums of weights\n");
    printf("  generated, |vz + 5| <= 45: %.1f\n", sumGenerated);
    printf("  selected:                  %.1f\n", sumSelected);
    printf("  selected / generated:      %.5f\n", sumSelected / sumGenerated);
    if (applyPid) printf("  PID weight pid_p applied to the reconstructed pairs; PID efficiency alone: %.4f\n", sumSelected / sumSelectedNoPid);
    else printf("  no PID weight\n");

    // ---------------------------------------------------------------------------------
    // Efficiency histograms: rc/mc (bin-by-bin) and mcrc/mc (truth efficiency)
    // ---------------------------------------------------------------------------------
    TH1D *effBinByBinPtHist = (TH1D *)rcPtHist->Clone("effBinByBinPtHist");
    effBinByBinPtHist->SetTitle("Bin-by-Bin Efficiency pT; pT [GeV/c]; Efficiency");
    effBinByBinPtHist->Divide(rcPtHist, mcPtMeasHist, 1, 1, "B");

    TH1D *effBinByBinYHist = (TH1D *)rcYHist->Clone("effBinByBinYHist");
    effBinByBinYHist->SetTitle("Bin-by-Bin Efficiency y; y; Efficiency");
    effBinByBinYHist->Divide(rcYHist, mcYMeasHist, 1, 1, "B");

    TH2D *effBinByBinPtYHist = (TH2D *)rcPtYHist->Clone("effBinByBinPtYHist");
    effBinByBinPtYHist->SetTitle("Bin-by-Bin Efficiency pT vs y; pT [GeV/c]; y");
    effBinByBinPtYHist->Divide(rcPtYHist, mcPtYMeasHist, 1, 1, "B");

    TH1D *effUnfoldPtHist = (TH1D *)mcrcPtHist->Clone("effUnfoldPtHist");
    effUnfoldPtHist->SetTitle("Unfolding Truth Efficiency pT; mc pT [GeV/c]; Efficiency");
    effUnfoldPtHist->Divide(mcrcPtHist, mcPtHist, 1, 1, "B");

    TH1D *effUnfoldYHist = (TH1D *)mcrcYHist->Clone("effUnfoldYHist");
    effUnfoldYHist->SetTitle("Unfolding Truth Efficiency y; mc y; Efficiency");
    effUnfoldYHist->Divide(mcrcYHist, mcYHist, 1, 1, "B");

    TH2D *effUnfoldPtYHist = (TH2D *)mcrcPtYHist->Clone("effUnfoldPtYHist");
    effUnfoldPtYHist->SetTitle("Unfolding Truth Efficiency pT vs y; mc pT [GeV/c]; mc y");
    effUnfoldPtYHist->Divide(mcrcPtYHist, mcPtYHist, 1, 1, "B");

    // PID efficiency alone: reconstructed with pid_p / reconstructed without (1 if applyPid is false)
    TH1D *effPidPtHist = (TH1D *)rcPtHist->Clone("effPidPtHist");
    effPidPtHist->SetTitle("PID Efficiency pT; rc pT [GeV/c]; PID Efficiency");
    effPidPtHist->Divide(rcPtHist, rcPtNoPidHist, 1, 1, "B");

    TH1D *effPidYHist = (TH1D *)rcYHist->Clone("effPidYHist");
    effPidYHist->SetTitle("PID Efficiency y; rc y; PID Efficiency");
    effPidYHist->Divide(rcYHist, rcYNoPidHist, 1, 1, "B");

    TH2D *effPidPtYHist = (TH2D *)rcPtYHist->Clone("effPidPtYHist");
    effPidPtYHist->SetTitle("PID Efficiency pT vs y; rc pT [GeV/c]; rc y");
    effPidPtYHist->Divide(rcPtYHist, rcPtYNoPidHist, 1, 1, "B");

    printf("\nPID efficiency alone, pair pT bins:");
    for (int b = 1; b <= nPtBins; b++) printf(" %.4f", effPidPtHist->GetBinContent(b));
    printf("\nPID efficiency alone, pair y bins: ");
    for (int b = 1; b <= nYBins; b++) printf(" %.4f", effPidYHist->GetBinContent(b));
    printf("\n");

    printf("\npair pT [GeV/c]     rc / mc                mcrc / mc\n");
    for (int b = 1; b <= nPtTruthBins; b++)
    {
        printf("%.3f - %.3f   ", ptTruthEdges[b - 1], ptTruthEdges[b]);
        if (b >= 2 && b <= nPtBins + 1) printf("%.5f +- %.5f   ", effBinByBinPtHist->GetBinContent(b - 1), effBinByBinPtHist->GetBinError(b - 1));
        else printf("        (not measured) ");
        printf("%.5f +- %.5f\n", effUnfoldPtHist->GetBinContent(b), effUnfoldPtHist->GetBinError(b));
    }
    printf("\npair y              rc / mc                mcrc / mc\n");
    for (int b = 1; b <= nYTruthBins; b++)
    {
        printf("%5.2f to %5.2f   ", yTruthEdges[b - 1], yTruthEdges[b]);
        if (b >= 2 && b <= nYBins + 1) printf("%.5f +- %.5f   ", effBinByBinYHist->GetBinContent(b - 1), effBinByBinYHist->GetBinError(b - 1));
        else printf("        (not measured) ");
        printf("%.5f +- %.5f\n", effUnfoldYHist->GetBinContent(b), effUnfoldYHist->GetBinError(b));
    }

    // ---------------------------------------------------------------------------------
    // Write output file
    // ---------------------------------------------------------------------------------
    const char *finalOut = (outFileName && outFileName[0] != '\0')
                               ? outFileName
                               : (applyPtWeight ? "read_minitree_ptweight.root" : "read_minitree.root");
    TFile *outFile = TFile::Open(finalOut, "RECREATE");
    outFile->cd();

    mcPtHist->Write();
    mcYHist->Write();
    mcPtYHist->Write();
    mcrcPtHist->Write();
    mcrcYHist->Write();
    mcrcPtYHist->Write();
    effUnfoldPtHist->Write();
    effUnfoldYHist->Write();
    effUnfoldPtYHist->Write();

    mcPtMeasHist->Write();
    mcYMeasHist->Write();
    mcPtYMeasHist->Write();
    rcPtHist->Write();
    rcYHist->Write();
    rcPtYHist->Write();
    effBinByBinPtHist->Write();
    effBinByBinYHist->Write();
    effBinByBinPtYHist->Write();

    respPtHist->Write();
    respYHist->Write();

    rcPtNoPidHist->Write();
    rcYNoPidHist->Write();
    rcPtYNoPidHist->Write();
    effPidPtHist->Write();
    effPidYHist->Write();
    effPidPtYHist->Write();

    outFile->Close();
}
