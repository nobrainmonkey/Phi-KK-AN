// Run from mc_analysis/step1_coherent/:
//     root -l -b -q read_minitree.C             with the pT weight    -> read_minitree_ptweight.root
//     root -l -b -q 'read_minitree.C(false)'    without (flat in pT)  -> read_minitree.root
//
// Reads the coherent MC minitree (sample 0, generated pair pT 0-0.15) and outputs
// histograms for both:
//   1. Bin-by-bin efficiency correction (measured grid: 4 pT bins x 3 y bins)
//   2. Unfolding (truth grid: 5 pT bins x 5 y bins + response matrices)
//
// pT weight: the MC is generated flat in pair pT. With applyPtWeight = true every generated phi
// gets the weight
//     w * pT * exp(-b * pT^2) * [1 - c * exp(-pT^2 / (2 s^2))]        pT = GENERATED pair pT
// with b, c, s measured with coherent rho in the same data (b_rho_fit.C); the three numbers are
// written below as ptShapeB, ptShapeC, ptShapeS.
// Rapidity weight: 1. The MC is generated flat in pair rapidity and flat is the nominal shape,
// so yWeight is 1; a different rapidity shape goes into yWeight as a function of GENERATED y.
// The same weight w * ptWeight * yWeight is used in every histogram, generated and selected.

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include <cmath>
#include <cstdio>

void read_minitree(bool applyPtWeight = true)
{
    // Enable weighted error propagation (Sumw2) automatically for all histograms
    TH1::SetDefaultSumw2(kTRUE);

    // ---------------------------------------------------------------------------------
    // Cuts (the data selection, see data_analysis/README.md)
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04; // GeV/c^2
    const double pairPtMax = 0.1;                 // GeV/c, coherent

    // ---------------------------------------------------------------------------------
    // Analysis bins (reconstructed), and truth bins with extra outer bins for unfolding
    // ---------------------------------------------------------------------------------
    const int nPtBins = 4;
    double ptEdges[nPtBins + 1] = {0, 0.03, 0.05, 0.065, 0.10}; // GeV/c
    const int nYBins = 3;
    double yEdges[nYBins + 1] = {-0.5, -0.25, 0.25, 0.5};

    const int nPtTruthBins = 5;
    double ptTruthEdges[nPtTruthBins + 1] = {0, 0.03, 0.05, 0.065, 0.10, 0.15}; // generated up to 0.15
    const int nYTruthBins = 5;
    double yTruthEdges[nYTruthBins + 1] = {-0.55, -0.5, -0.25, 0.25, 0.5, 0.55}; // generated up to |y| = 0.55

    // ---------------------------------------------------------------------------------
    // Generated pT shape: pT * exp(-b pT^2) * [1 - c * exp(-pT^2 / (2 s^2))]
    // The three numbers are the result of the coherent rho fit, b_rho_fit.C
    // ---------------------------------------------------------------------------------
    const double ptShapeB = 410.6;   // slope b [(GeV/c)^-2]
    const double ptShapeC = 0.914;   // depth c of the dip at very low pT
    const double ptShapeS = 0.02053; // width s of the dip [GeV/c]

    // ptShapeMean: the average of the shape over 0 - 0.15 GeV/c, the range the MC is generated in.
    // It comes from the formula only, not from the MC events: the formula is evaluated at 1500
    // evenly spaced pT values and averaged. The pT weight is divided by it, which brings the
    // weights close to 1, so that the sums of weights are still numbers of generated phi.
    // It is one constant for all events and cancels in every efficiency.
    double ptShapeMean = 0;
    for (int step = 0; step < 1500; step++)
    {
        double pt = 0.15 * (step + 0.5) / 1500;
        double dip = 1 - ptShapeC * std::exp(-pt * pt / (2 * ptShapeS * ptShapeS));
        ptShapeMean += pt * std::exp(-ptShapeB * pt * pt) * dip / 1500;
    }

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open("../efficiencies/minitree/minitree.root");
    TTree *tree = (TTree *)file->Get("mc");

    Int_t sample = 0;                                   // 0 coherent, 1 incoherent
    Float_t w;                                          // event weight
    Float_t mcVz, mcPt, mcY, mcMass, mcCosTheta;        // generated
    Int_t bbcEast, bbcWest;                             // BBC veto bits
    Int_t nPrimVertices, nStoredVertices, nPrimSum;     // event multiplicity
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;             // reconstructed pair and its vertex
    Int_t kpNHitsFit, kmNHitsFit;                       // reconstructed kaons
    Float_t kpVx, kpVy, kpVz;                           // reconstructed vertex [cm]
    Float_t rcMass, rcPt, rcY;                          // reconstructed pair

    tree->SetBranchStatus("*", 0);
    tree->SetBranchStatus("sample", 1);
    tree->SetBranchStatus("w", 1);
    tree->SetBranchStatus("mc_vz", 1);
    tree->SetBranchStatus("mc_pt", 1);
    tree->SetBranchStatus("mc_y", 1);
    tree->SetBranchStatus("mc_mass", 1);
    tree->SetBranchStatus("mc_costheta", 1);
    tree->SetBranchStatus("bbc_east", 1);
    tree->SetBranchStatus("bbc_west", 1);
    tree->SetBranchStatus("n_prim_vertices", 1);
    tree->SetBranchStatus("n_stored_vertices", 1);
    tree->SetBranchStatus("n_prim_sum", 1);
    tree->SetBranchStatus("rc_both", 1);
    tree->SetBranchStatus("rc_same_vertex", 1);
    tree->SetBranchStatus("rc_kp_vtx_nprim", 1);
    tree->SetBranchStatus("rc_kp_nhits_fit", 1);
    tree->SetBranchStatus("rc_km_nhits_fit", 1);
    tree->SetBranchStatus("rc_kp_vx", 1);
    tree->SetBranchStatus("rc_kp_vy", 1);
    tree->SetBranchStatus("rc_kp_vz", 1);
    tree->SetBranchStatus("rc_mass", 1);
    tree->SetBranchStatus("rc_pt", 1);
    tree->SetBranchStatus("rc_y", 1);

    tree->SetBranchAddress("sample", &sample);
    tree->SetBranchAddress("w", &w);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_mass", &mcMass);
    tree->SetBranchAddress("mc_costheta", &mcCosTheta);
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

    // ---------------------------------------------------------------------------------
    // Histograms
    // ---------------------------------------------------------------------------------
    // A. Truth-binned histograms (5 pT bins x 5 y bins) -> for unfolding & truth efficiency
    TH1D *mcPtHist   = new TH1D("mcPtHist", "Generated pT (Truth Grid); pT [GeV/c]; Weighted Events", nPtTruthBins, ptTruthEdges);
    TH1D *mcYHist    = new TH1D("mcYHist", "Generated y (Truth Grid); y; Weighted Events", nYTruthBins, yTruthEdges);
    TH2D *mcPtYHist  = new TH2D("mcPtYHist", "Generated pT vs y (Truth Grid); pT [GeV/c]; y", nPtTruthBins, ptTruthEdges, nYTruthBins, yTruthEdges);

    TH1D *mcrcPtHist  = new TH1D("mcrcPtHist", "Selected Events at Truth pT; mc pT [GeV/c]; Weighted Events", nPtTruthBins, ptTruthEdges);
    TH1D *mcrcYHist   = new TH1D("mcrcYHist", "Selected Events at Truth y; mc y; Weighted Events", nYTruthBins, yTruthEdges);
    TH2D *mcrcPtYHist = new TH2D("mcrcPtYHist", "Selected Events at Truth pT vs y; mc pT [GeV/c]; mc y", nPtTruthBins, ptTruthEdges, nYTruthBins, yTruthEdges);

    // B. Measured-grid histograms (4 pT bins x 3 y bins) -> for bin-by-bin efficiency
    TH1D *mcPtMeasHist  = new TH1D("mcPtMeasHist", "Generated pT (Measured Grid); pT [GeV/c]; Weighted Events", nPtBins, ptEdges);
    TH1D *mcYMeasHist   = new TH1D("mcYMeasHist", "Generated y (Measured Grid); y; Weighted Events", nYBins, yEdges);
    TH2D *mcPtYMeasHist = new TH2D("mcPtYMeasHist", "Generated pT vs y (Measured Grid); pT [GeV/c]; y", nPtBins, ptEdges, nYBins, yEdges);

    TH1D *rcPtHist   = new TH1D("rcPtHist", "Reconstructed pT (Measured Grid); rc pT [GeV/c]; Weighted Events", nPtBins, ptEdges);
    TH1D *rcYHist    = new TH1D("rcYHist", "Reconstructed y (Measured Grid); rc y; Weighted Events", nYBins, yEdges);
    TH2D *rcPtYHist  = new TH2D("rcPtYHist", "Reconstructed pT vs y (Measured Grid); rc pT [GeV/c]; rc y", nPtBins, ptEdges, nYBins, yEdges);

    // C. Response matrices (X = Reconstructed [Measured Grid], Y = Generated [Truth Grid])
    TH2D *respPtHist = new TH2D("respPtHist", "Response Matrix pT; rc pT [GeV/c]; mc pT [GeV/c]",
                                nPtBins, ptEdges, nPtTruthBins, ptTruthEdges);
    TH2D *respYHist  = new TH2D("respYHist", "Response Matrix y; rc y; mc y",
                                nYBins, yEdges, nYTruthBins, yTruthEdges);

    // Flattened 2D response matrix:
    //   X bin = iy_rc * nPtBins + ix_rc          (0 .. 11, where ix_rc in 0..3, iy_rc in 0..2)
    //   Y bin = jy_mc * nPtTruthBins + jx_mc     (0 .. 24, where jx_mc in 0..4, jy_mc in 0..4)
    const int nFlatRcBins = nPtBins * nYBins;
    const int nFlatMcBins = nPtTruthBins * nYTruthBins;
    TH2D *respPtYHist = new TH2D("respPtYHist", "Flattened 2D Response Matrix; Reco (pT, y) Bin; Truth (pT, y) Bin",
                                 nFlatRcBins, 0, nFlatRcBins, nFlatMcBins, 0, nFlatMcBins);

    double sumGenerated = 0; // weighted generated pairs (denominator)
    double sumSelected = 0;  // weighted selected pairs (numerator)

    // ---------------------------------------------------------------------------------
    // Loop over the generated phi
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != 0) continue; // coherent sample only

        // -----------------------------------------------------------------------------
        // Weight of this generated phi: event weight times the pT weight times the rapidity weight
        // -----------------------------------------------------------------------------
        // The MC is flat in pT, real phi are not: ptWeight is how common this generated pT is
        // in reality. Dividing by ptShapeMean only brings the weights close to 1.
        double ptWeight = 1;
        if (applyPtWeight)
        {
            double dip = 1 - ptShapeC * std::exp(-mcPt * mcPt / (2 * ptShapeS * ptShapeS));
            ptWeight = mcPt * std::exp(-ptShapeB * mcPt * mcPt) * dip / ptShapeMean;
        }
        double yWeight = 1; // flat in rapidity, as generated (nominal)
        double weight = w * ptWeight * yWeight;

        // -----------------------------------------------------------------------------
        // Generated pair: efficiency denominator
        // -----------------------------------------------------------------------------
        bool inDenominator = std::abs(mcVz - vzCentre) <= vzHalfWidth; // generated |vz + 5| <= 45 cm
        if (inDenominator)
        {
            sumGenerated += weight;

            // A 1-D histogram in one variable only counts pairs generated inside the measured
            // range of the other variable, as the selected pairs are (|y| < 0.5, pT <= 0.1).
            bool mcInY = std::abs(mcY) < pairYMax; // generated inside the measured rapidity range
            bool mcInPt = mcPt <= pairPtMax;       // generated inside the measured pT range

            // Truth grid (5x5)
            if (mcInY) mcPtHist->Fill(mcPt, weight);
            if (mcInPt) mcYHist->Fill(mcY, weight);
            mcPtYHist->Fill(mcPt, mcY, weight);

            // Measured grid (4x3; in 2-D, events outside [0, 0.1] or [-0.5, 0.5] go to under/overflow)
            if (mcInY) mcPtMeasHist->Fill(mcPt, weight);
            if (mcInPt) mcYMeasHist->Fill(mcY, weight);
            mcPtYMeasHist->Fill(mcPt, mcY, weight);
        }

        // -----------------------------------------------------------------------------
        // Reconstructed pair: the data cuts
        // -----------------------------------------------------------------------------
        bool passBoth = rcBoth == 1;                                            // both kaons have a reco track
        bool passSameVertex = rcSameVertex == 1;                                // on one vertex
        bool passVertexMult = kpVtxNPrim == 2;                                  // that vertex has 2 primary tracks
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;     // exactly 2 primary tracks in the event
        bool passBbc = bbcEast == 0 && bbcWest == 0;                            // BBC veto
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin; // track quality
        bool passVz = std::abs(kpVz - vzCentre) <= vzHalfWidth;                 // reconstructed |vz + 5| <= 45 cm
        bool passVr = std::hypot(kpVx, kpVy) <= vrMax;                          // reconstructed vr <= 5 cm
        bool passY = std::abs(rcY) < pairYMax;                                  // pair rapidity
        bool passMass = rcMass > massLow && rcMass < massHigh;                  // phi mass window
        bool passPt = rcPt <= pairPtMax;                                        // coherent pair pT

        if (!passBoth) continue; // nothing reconstructed: the rc_ values are -999
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        sumSelected += weight;

        // Reconstructed quantities on measured grid (4x3)
        rcPtHist->Fill(rcPt, weight);
        rcYHist->Fill(rcY, weight);
        rcPtYHist->Fill(rcPt, rcY, weight);

        // Generated quantities of selected events on truth grid (5x5)
        mcrcPtHist->Fill(mcPt, weight);
        mcrcYHist->Fill(mcY, weight);
        mcrcPtYHist->Fill(mcPt, mcY, weight);

        // 1D Response matrices (reco vs truth)
        respPtHist->Fill(rcPt, mcPt, weight);
        respYHist->Fill(rcY, mcY, weight);

        // Flattened 2D Response matrix (reco (pT, y) vs truth (pT, y))
        int ixRc = rcPtYHist->GetXaxis()->FindBin(rcPt) - 1;
        int iyRc = rcPtYHist->GetYaxis()->FindBin(rcY) - 1;
        int jxMc = mcPtYHist->GetXaxis()->FindBin(mcPt) - 1;
        int jyMc = mcPtYHist->GetYaxis()->FindBin(mcY) - 1;

        if (ixRc >= 0 && ixRc < nPtBins && iyRc >= 0 && iyRc < nYBins &&
            jxMc >= 0 && jxMc < nPtTruthBins && jyMc >= 0 && jyMc < nYTruthBins)
        {
            int flatRcBin = iyRc * nPtBins + ixRc;
            int flatMcBin = jyMc * nPtTruthBins + jxMc;
            respPtYHist->Fill(flatRcBin, flatMcBin, weight);
        }
    }

    if (applyPtWeight) printf("coherent MC, pT weight with b = %.1f, c = %.3f, s = %.2f MeV/c; sums of weights\n", ptShapeB, ptShapeC, 1000 * ptShapeS);
    else printf("coherent MC, no pT weight; sums of weights\n");
    printf("  generated, |vz + 5| <= 45: %.1f\n", sumGenerated);
    printf("  selected:                  %.1f\n", sumSelected);
    printf("  selected / generated:      %.5f\n", sumSelected / sumGenerated);

    // ---------------------------------------------------------------------------------
    // Efficiency histograms for both methods
    // ---------------------------------------------------------------------------------
    // 1. rc / mc: bin-by-bin correction factor (4x3 measured grid).
    //    Selected pairs binned in RECONSTRUCTED pT, y over generated pairs binned in generated pT, y.
    //    It contains the efficiency and the net migration; a data bin is divided by it directly.
    TH1D *effBinByBinPtHist = (TH1D *)rcPtHist->Clone("effBinByBinPtHist");
    effBinByBinPtHist->SetTitle("Bin-by-Bin Efficiency pT; pT [GeV/c]; Efficiency");
    effBinByBinPtHist->Divide(rcPtHist, mcPtMeasHist, 1, 1, "B");

    TH1D *effBinByBinYHist = (TH1D *)rcYHist->Clone("effBinByBinYHist");
    effBinByBinYHist->SetTitle("Bin-by-Bin Efficiency y; y; Efficiency");
    effBinByBinYHist->Divide(rcYHist, mcYMeasHist, 1, 1, "B");

    TH2D *effBinByBinPtYHist = (TH2D *)rcPtYHist->Clone("effBinByBinPtYHist");
    effBinByBinPtYHist->SetTitle("Bin-by-Bin Efficiency pT vs y; pT [GeV/c]; y");
    effBinByBinPtYHist->Divide(rcPtYHist, mcPtYMeasHist, 1, 1, "B");

    // 2. mcrc / mc: true efficiency (5x5 truth grid).
    //    Selected pairs binned in GENERATED pT, y over generated pairs. Used after unfolding the migration.
    TH1D *effUnfoldPtHist = (TH1D *)mcrcPtHist->Clone("effUnfoldPtHist");
    effUnfoldPtHist->SetTitle("Unfolding Truth Efficiency pT; mc pT [GeV/c]; Efficiency");
    effUnfoldPtHist->Divide(mcrcPtHist, mcPtHist, 1, 1, "B");

    TH1D *effUnfoldYHist = (TH1D *)mcrcYHist->Clone("effUnfoldYHist");
    effUnfoldYHist->SetTitle("Unfolding Truth Efficiency y; mc y; Efficiency");
    effUnfoldYHist->Divide(mcrcYHist, mcYHist, 1, 1, "B");

    TH2D *effUnfoldPtYHist = (TH2D *)mcrcPtYHist->Clone("effUnfoldPtYHist");
    effUnfoldPtYHist->SetTitle("Unfolding Truth Efficiency pT vs y; mc pT [GeV/c]; mc y");
    effUnfoldPtYHist->Divide(mcrcPtYHist, mcPtYHist, 1, 1, "B");

    // ---------------------------------------------------------------------------------
    // Print both: rc/mc (bin-by-bin correction factor) and mcrc/mc (true efficiency)
    // ---------------------------------------------------------------------------------
    printf("\npair pT [GeV/c]     rc / mc                mcrc / mc\n");
    for (int b = 1; b <= nPtTruthBins; b++)
    {
        printf("%.3f - %.3f   ", ptTruthEdges[b - 1], ptTruthEdges[b]);
        if (b <= nPtBins) printf("%.5f +- %.5f   ", effBinByBinPtHist->GetBinContent(b), effBinByBinPtHist->GetBinError(b));
        else printf("        (not measured) ");
        printf("%.5f +- %.5f\n", effUnfoldPtHist->GetBinContent(b), effUnfoldPtHist->GetBinError(b));
    }
    printf("\npair y              rc / mc                mcrc / mc\n");
    for (int b = 1; b <= nYTruthBins; b++)
    {
        printf("%5.2f to %5.2f   ", yTruthEdges[b - 1], yTruthEdges[b]);
        // truth bins 2-4 are the measured bins 1-3
        if (b >= 2 && b <= nYBins + 1) printf("%.5f +- %.5f   ", effBinByBinYHist->GetBinContent(b - 1), effBinByBinYHist->GetBinError(b - 1));
        else printf("        (not measured) ");
        printf("%.5f +- %.5f\n", effUnfoldYHist->GetBinContent(b), effUnfoldYHist->GetBinError(b));
    }
    printf("\n2-D, rows = pair y, columns = pair pT:   rc / mc\n");
    for (int iy = 1; iy <= nYBins; iy++)
    {
        printf("%5.2f to %5.2f   ", yEdges[iy - 1], yEdges[iy]);
        for (int ix = 1; ix <= nPtBins; ix++) printf("%.5f  ", effBinByBinPtYHist->GetBinContent(ix, iy));
        printf("\n");
    }
    printf("\n2-D, rows = pair y, columns = pair pT:   mcrc / mc\n");
    for (int iy = 1; iy <= nYTruthBins; iy++)
    {
        printf("%5.2f to %5.2f   ", yTruthEdges[iy - 1], yTruthEdges[iy]);
        for (int ix = 1; ix <= nPtTruthBins; ix++) printf("%.5f  ", effUnfoldPtYHist->GetBinContent(ix, iy));
        printf("\n");
    }

    // ---------------------------------------------------------------------------------
    // Write all histograms to output file
    // ---------------------------------------------------------------------------------
    TFile *outFile = TFile::Open(applyPtWeight ? "read_minitree_ptweight.root" : "read_minitree.root", "RECREATE");
    outFile->cd();

    // Truth-binned (5x5)
    mcPtHist->Write();
    mcYHist->Write();
    mcPtYHist->Write();
    mcrcPtHist->Write();
    mcrcYHist->Write();
    mcrcPtYHist->Write();
    effUnfoldPtHist->Write();
    effUnfoldYHist->Write();
    effUnfoldPtYHist->Write();

    // Measured-binned (4x3)
    mcPtMeasHist->Write();
    mcYMeasHist->Write();
    mcPtYMeasHist->Write();
    rcPtHist->Write();
    rcYHist->Write();
    rcPtYHist->Write();
    effBinByBinPtHist->Write();
    effBinByBinYHist->Write();
    effBinByBinPtYHist->Write();

    // Response matrices
    respPtHist->Write();
    respYHist->Write();
    respPtYHist->Write();

    outFile->Close();
}