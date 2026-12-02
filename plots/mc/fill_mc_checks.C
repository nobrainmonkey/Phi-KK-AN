// Run from plots/mc/:
//     root -l -b -q 'fill_mc_checks.C("coherent")'
//     root -l -b -q 'fill_mc_checks.C("incoherent")'
//
// FILLS the histograms of four checks of the embedding that the note text names and that the results
// chain does not save. One loop over the MC minitree of the sample; draw_mc_checks.C draws them.
//
// 1. Event weights that were tried. Every weighting is derived here from the data and MC distributions
//    in (run, ZDC coincidence rate) that step 11 of the chain saves:
//        0 "none"        no run or rate weight
//        1 "rate"        w(R)        = data(R) / MC(R)
//        2 "fill_rate"   w(fill, R)  = data(fill, R) / MC(fill, R)
//        3 "run"         w(run)      = data(run) / MC(run)
//        4 "run_rate"    w(run, R)   = data(run, R) / MC(run, R): the weight of the analysis (w_run_zdc of step 11)
//    For each one: the weighted MC against the data in rate, fill, run, and in the ZDC East and West
//    singles rates (which no weight is defined in), with the misplaced fraction (1/2) sum |MC - data| of
//    the normalized distributions; and the efficiency of simple selections.
//    All weightings also carry the vertex weight w_vz and the generated-pT weight, so that only the
//    run and rate weighting differs. Events whose zero-bias run is not in the good-run data are left out.
// 2. Decay angle. cos(theta) of the K+ against the beam axis in the pair rest frame, as generated, in
//    two halves of the pT range and of |y| (must follow 3/4 (1 - cos^2 theta) everywhere), and the
//    efficiency of the selection against |cos(theta)|.
// 3. Vertex r. V_r of the selected pairs without the V_r requirement, and the fraction with
//    3 < V_r <= 5 cm; the same fraction in data from the yields of the chain runs "nominal" and "vr3".
// 4. Hits. The smaller N_hits of the two kaons for pairs selected without the hit requirement, in the
//    embedding and in data (the chain run "nhits15", pairs in the mass window, pileup weighted).
//
// The cuts and weights are those of the NOMINAL run of results/<sample>/ (written out again here, as
// in fill_mc_histograms.C, because the two cuts.h cannot be included in one macro).
//
// Reads (all read-only)
//   ../../results/<sample>/output/mc_minitree/minitree.root                         tree mc
//   ../../results/<sample>/output/nominal/mc_event_weights/mc_event_weights.root    w_run_zdc, data_run_rate, mc_run_rate, w_vz
//   ../../results/<sample>/output/nominal/data_skim/skim.root                       zdc_rate_table
//   ../../results/coherent/output/nominal/pt_shape_rho/pt_shape_rho.root            rho_b, rho_c, rho_s
//   ../../results/incoherent/output/nominal/pt_shape/pt_shape.root                  best_b
//   ../../results/incoherent/output/nominal/pid_mc_weight/pid_friend.root           tree pid, pid_p
//   ../../results/<sample>/output/{nominal,vr3}/yield_2d/yield_2d.root              proj_pt_sub
//   ../../results/<sample>/output/nhits15/data_skim/skim.root                       tree uls
// Writes
//   mc_checks_<sample>.root, mc_checks_<sample>.txt
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>

void fill_mc_checks(TString sample = "coherent")
{
    TH1::SetDefaultSumw2(kTRUE);
    bool isCoherent = sample == "coherent";
    TString chain = "../../results/" + sample + "/output/";

    // nominal cuts of results/<sample>/cuts.h
    const double cutVzCentre = -5, cutVzHalfWidth = 45; // cm
    const double cutVrMax = 5;                          // cm
    const int cutNHitsMin = 20;                         // data definition; the MC hit count includes the vertex
    const double cutPairYMax = 0.5;
    const double cutPairPtMin = isCoherent ? -1 : 0.3; // GeV/c
    const double cutPairPtMax = isCoherent ? 0.1 : 0.9;
    const double cutMassWindowLow = 1.00, cutMassWindowHigh = 1.04; // GeV/c^2
    const int cutBbcVeto = isCoherent ? 1 : 2;                      // 1 either side, 2 both sides
    const double generatedPtMax = isCoherent ? 0.15 : 1.0;

    // ---------------------------------------------------------------------------------
    // Weights of the chain
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open(chain + "nominal/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH2D *dataRunRate = (TH2D *)weightFile->Get("data_run_rate"); // x = run number, y = rate [Hz], normalized
    TH2D *mcRunRate = (TH2D *)weightFile->Get("mc_run_rate");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");
    double ptShapeB = 0, ptShapeC = 0, ptShapeS = 1;
    if (isCoherent)
    {
        TFile *shapeFile = TFile::Open(chain + "nominal/pt_shape_rho/pt_shape_rho.root");
        ptShapeB = ((TParameter<double> *)shapeFile->Get("rho_b"))->GetVal();
        ptShapeC = ((TParameter<double> *)shapeFile->Get("rho_c"))->GetVal();
        ptShapeS = ((TParameter<double> *)shapeFile->Get("rho_s"))->GetVal();
    }
    else
    {
        TFile *shapeFile = TFile::Open(chain + "nominal/pt_shape/pt_shape.root");
        ptShapeB = ((TParameter<double> *)shapeFile->Get("best_b"))->GetVal();
    }
    double ptShapeMean = 0;
    for (int step = 0; step < 2000; step++)
    {
        double pt = generatedPtMax * (step + 0.5) / 2000;
        ptShapeMean += pt * std::exp(-ptShapeB * pt * pt) * (1 - ptShapeC * std::exp(-pt * pt / (2 * ptShapeS * ptShapeS))) / 2000;
    }

    // ---------------------------------------------------------------------------------
    // Data: the scaler table of all good-run zdcmb events
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open(chain + "nominal/data_skim/skim.root");
    TTree *table = (TTree *)dataFile->Get("zdc_rate_table");
    Int_t tableRun = 0, tableFill = 0;
    Double_t tableRate = 0, tableEast = 0, tableWest = 0;
    ULong64_t tableEvents = 0;
    table->SetBranchAddress("run_number", &tableRun);
    table->SetBranchAddress("fill_number", &tableFill);
    table->SetBranchAddress("zdc_coincidence_rate", &tableRate);
    table->SetBranchAddress("zdc_east_rate", &tableEast);
    table->SetBranchAddress("zdc_west_rate", &tableWest);
    table->SetBranchAddress("n_events", &tableEvents);
    std::map<int, int> fillOfRun, runIndex, fillIndex; // run -> fill, run -> 0..nRuns-1, fill -> 0..nFills-1
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        fillOfRun[tableRun] = tableFill;
    }
    for (std::map<int, int>::iterator it = fillOfRun.begin(); it != fillOfRun.end(); ++it)
    {
        int nextRun = runIndex.size();
        runIndex[it->first] = nextRun;
        if (fillIndex.count(it->second) == 0)
        {
            int nextFill = fillIndex.size();
            fillIndex[it->second] = nextFill;
        }
    }
    const int nRuns = runIndex.size(), nFills = fillIndex.size();

    // ---------------------------------------------------------------------------------
    // The alternative weights, from the (run, rate) distributions of step 11
    // ---------------------------------------------------------------------------------
    const int nRateBins = dataRunRate->GetNbinsY();
    const double rateMin = dataRunRate->GetYaxis()->GetXmin(), rateMax = dataRunRate->GetYaxis()->GetXmax();
    gROOT->cd();
    TH1D *dataOfRate = new TH1D("data_of_rate", "", nRateBins, rateMin, rateMax), *mcOfRate = new TH1D("mc_of_rate", "", nRateBins, rateMin, rateMax);
    TH1D *dataOfRun = new TH1D("data_of_run", "", nRuns, 0, nRuns), *mcOfRun = new TH1D("mc_of_run", "", nRuns, 0, nRuns);
    TH2D *dataOfFillRate = new TH2D("data_of_fill_rate", "", nFills, 0, nFills, nRateBins, rateMin, rateMax);
    TH2D *mcOfFillRate = new TH2D("mc_of_fill_rate", "", nFills, 0, nFills, nRateBins, rateMin, rateMax);
    for (int ix = 1; ix <= dataRunRate->GetNbinsX(); ix++)
    {
        int runNumber = int(std::floor(dataRunRate->GetXaxis()->GetBinCenter(ix) + 0.5));
        if (runIndex.count(runNumber) == 0) continue; // not a run of the data
        int iRun = runIndex[runNumber], iFill = fillIndex[fillOfRun[runNumber]];
        for (int iy = 1; iy <= nRateBins; iy++)
        {
            double data = dataRunRate->GetBinContent(ix, iy), mc = mcRunRate->GetBinContent(ix, iy);
            dataOfRate->AddBinContent(iy, data);
            mcOfRate->AddBinContent(iy, mc);
            dataOfRun->AddBinContent(iRun + 1, data);
            mcOfRun->AddBinContent(iRun + 1, mc);
            dataOfFillRate->SetBinContent(iFill + 1, iy, dataOfFillRate->GetBinContent(iFill + 1, iy) + data);
            mcOfFillRate->SetBinContent(iFill + 1, iy, mcOfFillRate->GetBinContent(iFill + 1, iy) + mc);
        }
    }

    const int nWeightings = 5;
    const char *weightingName[nWeightings] = {"none", "rate", "fill_rate", "run", "run_rate"};

    // histograms of the closure: data, and MC for every weighting, in five variables
    const int nVariables = 5;
    const char *variableName[nVariables] = {"rate", "fill", "run", "east", "west"};
    const int nBinsOf[nVariables] = {nRateBins, nFills, nRuns, 48, 48};
    const double lowOf[nVariables] = {rateMin, 0, 0, 26000, 26000}, highOf[nVariables] = {rateMax, double(nFills), double(nRuns), 62000, 50000};
    TH1D *dataHist[nVariables], *mcHist[nWeightings][nVariables];
    for (int v = 0; v < nVariables; v++)
    {
        dataHist[v] = new TH1D(Form("data_%s", variableName[v]), "", nBinsOf[v], lowOf[v], highOf[v]);
        for (int k = 0; k < nWeightings; k++) mcHist[k][v] = new TH1D(Form("mc_%s_%s", variableName[v], weightingName[k]), "", nBinsOf[v], lowOf[v], highOf[v]);
    }
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        double n = tableEvents;
        dataHist[0]->Fill(tableRate, n);
        dataHist[1]->Fill(fillIndex[tableFill] + 0.5, n);
        dataHist[2]->Fill(runIndex[tableRun] + 0.5, n);
        dataHist[3]->Fill(tableEast, n);
        dataHist[4]->Fill(tableWest, n);
    }

    // simple selections: sums of weights [weighting][selection]
    //   0 generated in the fiducial region   1 both kaons reconstructed on one vertex with 2 primary tracks
    //   2 ... and N_prim = 2 in the event      3 ... and the BBC veto of the zero-bias event      4 full selection
    const int nSelections = 5;
    const char *selectionName[nSelections] = {"generated", "two-track vertex", "+ N_prim = 2", "+ BBC veto", "full selection"};
    double sums[nWeightings][nSelections];
    for (int k = 0; k < nWeightings; k++)
        for (int n = 0; n < nSelections; n++) sums[k][n] = 0;

    // decay angle
    TH1D *cosThetaAll = new TH1D("costheta_all", "", 20, -1, 1);
    TH1D *cosThetaPt[2], *cosThetaY[2];
    for (int k = 0; k < 2; k++)
    {
        cosThetaPt[k] = new TH1D(Form("costheta_pt%d", k), "", 20, -1, 1); // lower and upper half of the measured pT range
        cosThetaY[k] = new TH1D(Form("costheta_y%d", k), "", 20, -1, 1);   // |y| < 0.25 and |y| >= 0.25
    }
    TH1D *absCosGenerated = new TH1D("abscos_generated", "", 10, 0, 1), *absCosSelected = new TH1D("abscos_selected", "", 10, 0, 1);
    // vertex r of the selected pairs without the V_r requirement; smaller N_hits without the hit requirement
    TH1D *mcVr = new TH1D("mc_vr", "", 40, 0, 10);
    TH1D *mcMinHits = new TH1D("mc_min_hits", "", 36, 9.5, 45.5);
    TH1D *dataMinHits = new TH1D("data_min_hits", "", 36, 9.5, 45.5);

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *input = TFile::Open(chain + "mc_minitree/minitree.root");
    TTree *tree = (TTree *)input->Get("mc");
    Float_t pidP = 1;
    if (!isCoherent) tree->AddFriend("pid", chain + "nominal/pid_mc_weight/pid_friend.root");
    tree->SetBranchStatus("*", 0);
    const int nBranches = 26;
    const char *branches[nBranches] = {"run", "fill", "zdc_rate", "zdc_east_rate", "zdc_west_rate", "mc_pt", "mc_y", "mc_vz", "mc_costheta", "rc_pt", "rc_y", "rc_mass", "rc_both",
                                       "rc_same_vertex", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum", "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit",
                                       "rc_km_nhits_fit", "bbc_east", "bbc_west", "sample"};
    for (int k = 0; k < nBranches; k++) tree->SetBranchStatus(branches[k], 1);
    Int_t run, fill, rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices, hitsPlus, hitsMinus, bbcEast, bbcWest;
    Float_t zdcRate, zdcEast, zdcWest, mcPt, mcY, mcVz, mcCosTheta, rcPt, rcY, rcMass, vx, vy, vz;
    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("fill", &fill);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("zdc_east_rate", &zdcEast);
    tree->SetBranchAddress("zdc_west_rate", &zdcWest);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_costheta", &mcCosTheta);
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
    if (!isCoherent)
    {
        tree->SetBranchStatus("pid_p", 1);
        tree->SetBranchAddress("pid_p", &pidP);
    }

    const Long64_t nEntries = tree->GetEntries();
    for (Long64_t entry = 0; entry < nEntries; entry++)
    {
        tree->GetEntry(entry);
        if (run == -999 || runIndex.count(run) == 0) continue; // zero-bias run not in the good-run data
        int iRun = runIndex[run], iFill = fillIndex[fillOfRun[run]];
        int rateBin = dataOfRate->FindBin(zdcRate);
        if (rateBin < 1 || rateBin > nRateBins) continue;

        // the five run and rate weights
        double weighting[nWeightings] = {1, 0, 0, 0, 0};
        if (mcOfRate->GetBinContent(rateBin) > 0) weighting[1] = dataOfRate->GetBinContent(rateBin) / mcOfRate->GetBinContent(rateBin);
        if (mcOfFillRate->GetBinContent(iFill + 1, rateBin) > 0) weighting[2] = dataOfFillRate->GetBinContent(iFill + 1, rateBin) / mcOfFillRate->GetBinContent(iFill + 1, rateBin);
        if (mcOfRun->GetBinContent(iRun + 1) > 0) weighting[3] = dataOfRun->GetBinContent(iRun + 1) / mcOfRun->GetBinContent(iRun + 1);
        weighting[4] = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));

        // vertex weight and generated-pT weight, common to all weightings
        double pt = mcPt;
        double common = vzWeight->Interpolate(mcVz) * pt * std::exp(-ptShapeB * pt * pt) * (1 - ptShapeC * std::exp(-pt * pt / (2 * ptShapeS * ptShapeS))) / ptShapeMean;

        // closure histograms: all events
        const double valueOf[nVariables] = {zdcRate, iFill + 0.5, iRun + 0.5, zdcEast, zdcWest};
        for (int k = 0; k < nWeightings; k++)
            for (int v = 0; v < nVariables; v++) mcHist[k][v]->Fill(valueOf[v], weighting[k] * vzWeight->Interpolate(mcVz));

        // fiducial region of the generated pair
        bool fiducial = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth && std::abs(mcY) < cutPairYMax;
        if (isCoherent) fiducial = fiducial && mcPt <= cutPairPtMax;
        else fiducial = fiducial && mcPt > cutPairPtMin && mcPt < cutPairPtMax;
        if (!fiducial) continue;

        // selections
        bool passBbc = cutBbcVeto == 1 ? (bbcEast == 0 && bbcWest == 0) : !(bbcEast != 0 && bbcWest != 0);
        bool twoTrackVertex = rcBoth == 1 && sameVertex == 1 && vertexTracks == 2;
        bool passNPrim = primaryTracks == 2 && vertices == storedVertices;
        bool passPt = isCoherent ? rcPt <= cutPairPtMax : (rcPt > cutPairPtMin && rcPt < cutPairPtMax);
        bool passHits = hitsPlus >= cutNHitsMin + 1 && hitsMinus >= cutNHitsMin + 1;
        bool passVr = std::hypot(vx, vy) <= cutVrMax;
        bool allButVrAndHits = twoTrackVertex && passNPrim && passBbc && std::abs(vz - cutVzCentre) <= cutVzHalfWidth && std::abs(rcY) < cutPairYMax && passPt &&
                               rcMass > cutMassWindowLow && rcMass < cutMassWindowHigh;
        bool selected = allButVrAndHits && passVr && passHits;
        double passWeight = isCoherent ? 1.0 : double(pidP);
        for (int k = 0; k < nWeightings; k++)
        {
            double w = weighting[k] * common;
            sums[k][0] += w;
            if (twoTrackVertex) sums[k][1] += w;
            if (twoTrackVertex && passNPrim) sums[k][2] += w;
            if (twoTrackVertex && passNPrim && passBbc) sums[k][3] += w;
            if (selected) sums[k][4] += w * passWeight;
        }

        // decay angle (no weight: the generated angle does not depend on the event)
        cosThetaAll->Fill(mcCosTheta);
        double ptMiddle = isCoherent ? 0.05 : 0.6;
        cosThetaPt[mcPt < ptMiddle ? 0 : 1]->Fill(mcCosTheta);
        cosThetaY[std::abs(mcY) < 0.25 ? 0 : 1]->Fill(mcCosTheta);
        double nominalWeight = weighting[4] * common;
        absCosGenerated->Fill(std::abs(mcCosTheta), nominalWeight);
        if (selected) absCosSelected->Fill(std::abs(mcCosTheta), nominalWeight * passWeight);

        // vertex r without its requirement; smaller N_hits without the hit requirement
        if (allButVrAndHits && passHits) mcVr->Fill(std::hypot(vx, vy), nominalWeight * passWeight);
        if (allButVrAndHits && passVr) mcMinHits->Fill(std::min(hitsPlus, hitsMinus) - 1, nominalWeight * passWeight); // -1: the MC count includes the vertex
    }

    // ---------------------------------------------------------------------------------
    // Data for check 4: pairs of the chain run "nhits15" in the mass window, pileup weighted
    // ---------------------------------------------------------------------------------
    TFile *hitsFile = TFile::Open(chain + "nhits15/data_skim/skim.root");
    TTree *uls = (TTree *)hitsFile->Get("uls");
    Double_t w = 0;
    Int_t inWindow = 0, hits1 = 0, hits2 = 0;
    uls->SetBranchAddress("w", &w);
    uls->SetBranchAddress("in_window", &inWindow);
    uls->SetBranchAddress("kaon1_nhits", &hits1);
    uls->SetBranchAddress("kaon2_nhits", &hits2);
    for (Long64_t entry = 0; entry < uls->GetEntries(); entry++)
    {
        uls->GetEntry(entry);
        if (inWindow) dataMinHits->Fill(std::min(hits1, hits2), w);
    }

    // ---------------------------------------------------------------------------------
    // Numbers
    // ---------------------------------------------------------------------------------
    FILE *out = fopen("mc_checks_" + sample + ".txt", "w");
    fprintf(out, "# Checks of the embedding, %s\n\n", sample.Data());
    fprintf(out, "1. misplaced fraction (1/2) sum |MC - data| of the normalized distributions [%%]\n%-12s", "weighting");
    for (int v = 0; v < nVariables; v++) fprintf(out, " %8s", variableName[v]);
    fprintf(out, "\n");
    gROOT->cd();
    TH2D *misplaced = new TH2D("misplaced", "", nVariables, 0, nVariables, nWeightings, 0, nWeightings);
    for (int k = 0; k < nWeightings; k++)
    {
        fprintf(out, "%-12s", weightingName[k]);
        for (int v = 0; v < nVariables; v++)
        {
            double sum = 0, dataTotal = dataHist[v]->Integral(0, nBinsOf[v] + 1), mcTotal = mcHist[k][v]->Integral(0, nBinsOf[v] + 1);
            for (int b = 0; b <= nBinsOf[v] + 1; b++) sum += std::abs(mcHist[k][v]->GetBinContent(b) / mcTotal - dataHist[v]->GetBinContent(b) / dataTotal);
            misplaced->SetBinContent(v + 1, k + 1, 50 * sum);
            fprintf(out, " %8.2f", 50 * sum);
        }
        fprintf(out, "\n");
    }
    fprintf(out, "\n   efficiency of simple selections [%%] for pairs generated in the fiducial region, and its change to the analysis weight\n%-12s", "weighting");
    for (int n = 1; n < nSelections; n++) fprintf(out, " %22s", selectionName[n]);
    fprintf(out, "\n");
    TH2D *simpleEfficiency = new TH2D("simple_efficiency", "", nSelections - 1, 0, nSelections - 1, nWeightings, 0, nWeightings);
    for (int k = 0; k < nWeightings; k++)
    {
        fprintf(out, "%-12s", weightingName[k]);
        for (int n = 1; n < nSelections; n++)
        {
            double efficiency = sums[k][n] / sums[k][0], nominal = sums[4][n] / sums[4][0];
            simpleEfficiency->SetBinContent(n, k + 1, efficiency);
            fprintf(out, "   %9.4f (%+5.2f%%)", 100 * efficiency, 100 * (efficiency / nominal - 1));
        }
        fprintf(out, "\n");
    }

    // 3. vertex r
    double mcInside5 = mcVr->Integral(1, mcVr->FindBin(4.999)), mcInside3 = mcVr->Integral(1, mcVr->FindBin(2.999));
    double mcLost = 1 - mcInside3 / mcInside5;
    TFile *nominalYield = TFile::Open(chain + "nominal/yield_2d/yield_2d.root");
    TFile *vr3Yield = TFile::Open(chain + "vr3/yield_2d/yield_2d.root");
    TH1D *projNominal = (TH1D *)nominalYield->Get("proj_pt_sub"), *projVr3 = (TH1D *)vr3Yield->Get("proj_pt_sub");
    double yieldNominal = 0, yieldVr3 = 0, varianceNominal = 0, varianceVr3 = 0;
    for (int b = 1; b <= projNominal->GetNbinsX(); b++)
    {
        yieldNominal += projNominal->GetBinContent(b);
        yieldVr3 += projVr3->GetBinContent(b);
        varianceNominal += std::pow(projNominal->GetBinError(b), 2);
        varianceVr3 += std::pow(projVr3->GetBinError(b), 2);
    }
    double dataLost = 1 - yieldVr3 / yieldNominal;
    // the pairs with V_r <= 3 are a subset: the error of the lost yield is about sqrt(|difference of the variances|)
    double dataLostError = std::sqrt(std::abs(varianceNominal - varianceVr3)) / yieldNominal;
    fprintf(out, "\n3. vertex r: fraction of the selected pairs with 3 < V_r <= 5 cm\n   embedding %.4f;  data %.4f +- %.4f (sideband yield %.2f with V_r <= 5 cm, %.2f with V_r <= 3 cm)\n", mcLost, dataLost, dataLostError,
            yieldNominal, yieldVr3);

    // 4. hits
    double mcBelow = mcMinHits->Integral(mcMinHits->FindBin(15), mcMinHits->FindBin(19)), mcAbove = mcMinHits->Integral(mcMinHits->FindBin(15), mcMinHits->GetNbinsX() + 1);
    double mcBelowAll = mcMinHits->Integral(0, mcMinHits->FindBin(19)), mcAll = mcMinHits->Integral(0, mcMinHits->GetNbinsX() + 1);
    double dataBelow = dataMinHits->Integral(dataMinHits->FindBin(15), dataMinHits->FindBin(19)), dataAbove = dataMinHits->Integral(dataMinHits->FindBin(15), dataMinHits->GetNbinsX() + 1);
    fprintf(out, "\n4. hits: fraction of the pairs with the smaller N_hits between 15 and 19, among those with at least 15\n   embedding %.4f;  data %.4f (%.2f of %.2f weighted pairs in the mass window)\n", mcBelow / mcAbove,
            dataBelow / dataAbove, dataBelow, dataAbove);
    fprintf(out, "   embedding, fraction below 20 among all selected pairs: %.4f\n", mcBelowAll / mcAll);

    // 2. decay angle: chi2 against 3/4 (1 - cos^2) of the normalized histograms
    fprintf(out, "\n2. decay angle: chi2 of the generated cos(theta) against 3/4 (1 - cos^2 theta), 20 bins\n");
    TH1D *angleHist[5] = {cosThetaAll, cosThetaPt[0], cosThetaPt[1], cosThetaY[0], cosThetaY[1]};
    const char *angleName[5] = {"all", "lower pT half", "upper pT half", "|y| < 0.25", "|y| >= 0.25"};
    for (int k = 0; k < 5; k++)
    {
        double total = angleHist[k]->Integral(), chi2 = 0;
        for (int b = 1; b <= 20; b++)
        {
            double low = angleHist[k]->GetXaxis()->GetBinLowEdge(b), high = angleHist[k]->GetXaxis()->GetBinUpEdge(b);
            double expected = total * 0.75 * ((high - high * high * high / 3) - (low - low * low * low / 3));
            chi2 += std::pow(angleHist[k]->GetBinContent(b) - expected, 2) / expected;
        }
        fprintf(out, "   %-15s %.0f pairs, chi2/ndf = %.1f/19\n", angleName[k], total, chi2);
    }
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile("mc_checks_" + sample + ".root", "RECREATE");
    for (int v = 0; v < nVariables; v++)
    {
        dataHist[v]->Write();
        for (int k = 0; k < nWeightings; k++) mcHist[k][v]->Write();
    }
    misplaced->Write();
    simpleEfficiency->Write();
    cosThetaAll->Write();
    for (int k = 0; k < 2; k++)
    {
        cosThetaPt[k]->Write();
        cosThetaY[k]->Write();
    }
    absCosGenerated->Write();
    absCosSelected->Write();
    mcVr->Write();
    mcMinHits->Write();
    dataMinHits->Write();
    TParameter<double>("vr_lost_mc", mcLost).Write();
    TParameter<double>("vr_lost_data", dataLost).Write();
    TParameter<double>("vr_lost_data_err", dataLostError).Write();
    outFile->Close();
    printf("wrote mc_checks_%s.root and .txt\n", sample.Data());
}
