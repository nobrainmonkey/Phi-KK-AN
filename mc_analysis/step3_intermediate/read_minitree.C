#include "Intermediate.h"
// Run from mc_analysis/step3_intermediate/:
//     root -l -b -q 'read_minitree.C("combined")' -> read_minitree_combined.root
//     root -l -b -q 'read_minitree.C("combined", "equal_pt2")'
//     root -l -b -q 'read_minitree.C("best_b", "nominal")'  after the two-bin scan
//     root -l -b -q 'read_minitree.C("flat", "equal_pt2")'
//     root -l -b -q 'read_minitree.C(false)'  flat in generated pT -> read_minitree.root
//     root -l -b -q 'read_minitree.C(true)' flat in generated pT^2 -> read_minitree_ptweight.root
// Nominal split at 0.20 GeV/c. The equal-pT-squared check splits at sqrt(0.05) GeV/c:
//     root -l -b -q 'read_minitree.C(false, 0, "", true, "equal_pt2")'
//     root -l -b -q 'read_minitree.C(true,  0, "", true, "equal_pt2")'
// These two files have the same names under equal_pt2/. Weight and binning are independent.
//
// Reads sample 1 of the shared minitree (generated pair pT 0-1 GeV/c) and outputs
// histograms for both:
//   1. Bin-by-bin efficiency correction (measured grid: 2 pT bins x 1 y bin)
//   2. Raw migration counts (truth grid: 4 pT bins x 3 y bins + response matrices)
// As in step2_incoherent, selected fills include feed-in. The response counts
// here are diagnostics. The folding step handles truth acceptance and normalization.
//
// "combined" uses the coherent + incoherent joint fit in CombinedPt.h at generated pair pT.
// The older boolean call is retained for the flat and exponential checks. With true every generated phi
// gets the weight
//     w * pT * exp(-b * pT^2)        pT = GENERATED pair pT
// normalized to unit mean over the generated range. b = 0 gives flat pT^2.
// All runs keep the minitree event weight w and flat rapidity.
//
// PID efficiency (applyPid = true, the default): every RECONSTRUCTED pair is also weighted with
//     pid_p = probability that the pair passes chi2_KK <= 10 and chi2_pipi >= 15,
// from TOF-identified kaons at the two reconstructed kaon momenta. pid_p is read from the friend
// tree ../../data_analysis/PID/incoherent/pid_friend.root (made by PIDPoss.C and PIDMCTree.C there).
// The generated histograms do not get it, so rc/mc and mcrc/mc contain the PID efficiency.
// The reconstructed histograms without pid_p are kept as rc*NoPidHist, and
//     effPid*Hist = rc (with pid_p) / rc (without)
// is the PID efficiency alone. To check without the PID weight:
//     root -l -b -q 'read_minitree.C(false, 0, "read_minitree_no_pid.root", false)'

#include "CombinedPt.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TString.h"
#include "TSystem.h"
#include <cmath>
#include <cstdio>
#include <stdexcept>

void fillIntermediate(TString model, double ptShapeB, const char *outFileName, bool applyPid, TString variation)
{
    if (model != "combined" && model != "best_b" && model != "flat" && model != "exponential")
        throw std::invalid_argument("Choose combined, best_b, flat or exponential");
    if (variation != "nominal" && variation != "equal_pt2")
        throw std::invalid_argument("Choose nominal or equal_pt2");
    TH1::SetDefaultSumw2(kTRUE);

    // ---------------------------------------------------------------------------------
    // Intermediate data selection, BBC veto mode 2.
    // ---------------------------------------------------------------------------------
    const double vzCentre = -5, vzHalfWidth = 45; // cm
    const double vrMax = 5;                       // cm
    const int nHitsFitMin = 21;                   // data nhits >= 20 is nHitsFit >= 21
    const double pairYMax = 0.5;
    const double massLow = 1.00, massHigh = 1.04; // GeV/c^2
    const double pairPtMin = 0.1, pairPtMax = 0.3; // GeV/c, lower edge excluded, upper included

    // ---------------------------------------------------------------------------------
    // Analysis bins (reconstructed), and truth bins with extra outer bins for unfolding
    // ---------------------------------------------------------------------------------
    const int nPtBins = 2;
    const double splitPt = Intermediate::splitPt(variation);
    const double ptEdges[nPtBins + 1] = {pairPtMin, splitPt, pairPtMax};
    const int nYBins = 1;
    const double yEdges[nYBins + 1] = {-pairYMax, pairYMax};

    const int nPtTruthBins = 4;
    const double ptTruthEdges[nPtTruthBins + 1] = {0., pairPtMin, ptEdges[1], pairPtMax, 1.};
    const int nYTruthBins = 3;
    const double yTruthEdges[nYTruthBins + 1] = {-0.55, -pairYMax, pairYMax, 0.55};

    // ROOT bins are [lo, hi). Move exact pT edges to the bin on their left
    // so both the measured and truth histograms implement (lo, hi].
    auto ptForFill = [](double pt) { return std::nextafter(pt, 0.); };

    // ---------------------------------------------------------------------------------
    // Optional generated pT shape: pT * exp(-b * pT^2)
    // ---------------------------------------------------------------------------------
    CombinedPt combined;
    const bool useCombined = model == "combined" || model == "best_b", useSlope = model == "exponential";
    const TString scan = variation == "equal_pt2" ? "equal_pt2/b_pt_weight_scan_analysis_bins.root" : "b_pt_weight_scan_analysis_bins.root";
    if (useCombined) combined.load(model=="best_b" ? scan : TString(""), splitPt);
    double ptShapeMean = 0;
    for (int step = 0; useSlope && step < 2000; step++)
    {
        double pt = 1.0 * (step + 0.5) / 2000;
        ptShapeMean += pt * std::exp(-ptShapeB * pt * pt) / 2000;
    }

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile file("../efficiencies/minitree/minitree.root");
    TTree *tree = file.Get<TTree>("mc");
    if (!tree) throw std::runtime_error("Missing tree mc in the shared minitree");
    // PID pass probability of every reconstructed pair: a friend tree, same entries, same order
    TTree *pid = nullptr;
    if (applyPid)
    {
        tree->AddFriend("pid", "../../data_analysis/PID/incoherent/pid_friend.root");
        pid = tree->GetFriend("pid");
        if (!pid || !pid->GetBranch("pid_p") || pid->GetEntries() != tree->GetEntries())
            throw std::runtime_error("Missing or incompatible PID friend tree");
    }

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
        if (tree->SetBranchAddress("pid_p", &pidP) < 0) throw std::runtime_error("Cannot read pid_p");
    }

    // ---------------------------------------------------------------------------------
    // Histograms
    // ---------------------------------------------------------------------------------
    // A. Truth-binned histograms (4 pT bins x 3 y bins)
    TH1D *mcPtHist   = new TH1D("mcPtHist", "Generated pT (Truth Grid); pT [GeV/c]; Weighted Events", nPtTruthBins, ptTruthEdges);
    TH1D *mcYHist    = new TH1D("mcYHist", "Generated y (Truth Grid); y; Weighted Events", nYTruthBins, yTruthEdges);
    TH2D *mcPtYHist  = new TH2D("mcPtYHist", "Generated pT vs y (Truth Grid); pT [GeV/c]; y", nPtTruthBins, ptTruthEdges, nYTruthBins, yTruthEdges);

    TH1D *mcrcPtHist  = new TH1D("mcrcPtHist", "Selected Events at Truth pT; mc pT [GeV/c]; Weighted Events", nPtTruthBins, ptTruthEdges);
    TH1D *mcrcYHist   = new TH1D("mcrcYHist", "Selected Events at Truth y; mc y; Weighted Events", nYTruthBins, yTruthEdges);
    TH2D *mcrcPtYHist = new TH2D("mcrcPtYHist", "Selected Events at Truth pT vs y; mc pT [GeV/c]; mc y", nPtTruthBins, ptTruthEdges, nYTruthBins, yTruthEdges);

    // B. Measured-grid histograms (2 pT bins x 1 y bin) -> for bin-by-bin efficiency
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
    // Loop over generated phi (sample == 1: full generated pT range)
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (sample != 1) continue;

        double ptWeight = 1;
        if (useCombined) ptWeight = combined.weight(mcPt);
        else if (useSlope)
        {
            ptWeight = mcPt * std::exp(-ptShapeB * mcPt * mcPt) / ptShapeMean;
        }
        double weight = w * ptWeight;
        double truthPt = ptForFill(mcPt);

        bool inDenominator = std::abs(mcVz - vzCentre) <= vzHalfWidth;
        if (inDenominator)
        {
            bool mcInY  = std::abs(mcY) < pairYMax;
            bool mcInPt = mcPt > pairPtMin && mcPt <= pairPtMax;
            if (mcInY && mcInPt) sumGenerated += weight;

            if (mcInY) mcPtHist->Fill(truthPt, weight);
            if (mcInPt) mcYHist->Fill(mcY, weight);
            mcPtYHist->Fill(truthPt, mcY, weight);

            if (mcInY) mcPtMeasHist->Fill(truthPt, weight);
            if (mcInPt) mcYMeasHist->Fill(mcY, weight);
            mcPtYMeasHist->Fill(truthPt, mcY, weight);
        }

        // Reconstructed cuts
        bool passBoth       = rcBoth == 1;
        bool passSameVertex = rcSameVertex == 1;
        bool passVertexMult = kpVtxNPrim == 2;
        bool passNPrim      = nPrimSum == 2 && nPrimVertices == nStoredVertices;
        bool passBbc        = Intermediate::passBbcVeto(bbcEast, bbcWest);
        bool passHits       = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;
        bool passVz         = std::abs(kpVz - vzCentre) <= vzHalfWidth;
        bool passVr         = std::hypot(kpVx, kpVy) <= vrMax;
        bool passY          = std::abs(rcY) < pairYMax;
        bool passMass       = rcMass > massLow && rcMass < massHigh;
        bool passPt         = rcPt > pairPtMin && rcPt <= pairPtMax;

        if (!passBoth) continue;
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (!passY || !passMass || !passPt) continue;

        // Reconstructed weight: the event and pT weight times the PID pass probability.
        // Only the reconstructed (numerator) side gets pid_p.
        if (!(pidP >= 0 && pidP <= 1)) throw std::runtime_error("Invalid PID weight");
        double weightRc = weight * pidP;
        double recoPt = ptForFill(rcPt);

        sumSelected += weightRc;
        sumSelectedNoPid += weight;

        rcPtHist->Fill(recoPt, weightRc);
        rcYHist->Fill(rcY, weightRc);
        rcPtYHist->Fill(recoPt, rcY, weightRc);

        rcPtNoPidHist->Fill(recoPt, weight);
        rcYNoPidHist->Fill(rcY, weight);
        rcPtYNoPidHist->Fill(recoPt, rcY, weight);

        mcrcPtHist->Fill(truthPt, weightRc);
        mcrcYHist->Fill(mcY, weightRc);
        mcrcPtYHist->Fill(truthPt, mcY, weightRc);

        respPtHist->Fill(recoPt, truthPt, weightRc);
        respYHist->Fill(rcY, mcY, weightRc);
    }

    if (useCombined) printf("intermediate MC, combined coherent + incoherent pair pT weight; sums of weights\n");
    else if (useSlope) printf("intermediate MC, pT weight with b = %.2f (GeV/c)^-2; sums of weights\n", ptShapeB);
    else printf("intermediate MC, no pT weight; sums of weights\n");
    printf("  generated in pT, y and vz: %.1f\n", sumGenerated);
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
    TString finalOut = model == "best_b" ? "read_minitree_best_b.root" :
                       useCombined ? "read_minitree_combined.root" :
                       useSlope ? "read_minitree_ptweight.root" : "read_minitree.root";
    if (outFileName && outFileName[0] != '\0') finalOut = outFileName;
    else if (variation == "equal_pt2")
    {
        if (gSystem->AccessPathName(variation) && gSystem->mkdir(variation, true) != 0)
            throw std::runtime_error("Cannot create equal_pt2 directory");
        finalOut = variation + "/" + finalOut;
    }
    TFile *outFile = TFile::Open(finalOut, "RECREATE");
    if (!outFile || outFile->IsZombie()) throw std::runtime_error("Cannot write MC histograms");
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

void read_minitree(const char *model = "combined", TString variation = "nominal")
{
    fillIntermediate(model, 0, "", true, variation);
}

void read_minitree(bool applyPtWeight, double ptShapeB = 0, const char *outFileName = "",
                   bool applyPid = true, TString variation = "nominal")
{
    fillIntermediate(applyPtWeight ? "exponential" : "flat", ptShapeB, outFileName, applyPid, variation);
}
