// Run from results/incoherent/, after the nominal chain:   root -l -b -q 'check_unfolding_closure.C("nominal")'
//
// CHECK of the unfolding (step 18), incoherent sample. It changes nothing in the result. For the
// incoherent sample the bin-by-bin correction is nominal, because there is almost no migration
// between the bins; this check shows that, and that the unfolding gives the same answer.
//
//   3A. Same-slope closure. The MC is split in two independent halves by the parity of the source
//       entry. Half A (even) gives the response matrix and the prior, half B (odd) plays the data.
//       B is unfolded with A; the result is compared with the generated spectrum of B.
//       Both halves have the nominal generated pT shape (slope best_b of step 15).
//           closure = unfolded / generated - 1                     for 1 to 10 iterations
//   3B. Reweighted stress test. The same, but B is generated with ANOTHER slope while A keeps the
//       nominal one. Three alternatives:
//           "low", "high"   the bounds of the slope fitted to the phi data (b_low, b_high of step 15):
//                           the realistic test
//           "rho"           the slope of the incoherent rho (rho_b of step 14): a DELIBERATE SABOTAGE.
//                           The rho slope is known to be wrong for the phi (for incoherent production
//                           the slope depends on the meson), so this test is expected NOT to close in
//                           rapidity: a y bin integrates over pT, and no unfolding in y can repair a
//                           wrong pT spectrum. It only shows how the method reacts to a wrong input.
//   3C. Prior check on the real data. The data yields are unfolded with the full-statistics
//       response and prior of the nominal slope and of each alternative:
//           T_alternative / T_nominal - 1                          for 1 to 10 iterations
//
// The pileup-weighted, sideband-subtracted data yields are those of step 5 (proj_pt_sub,
// proj_y_sub). R, the sideband ratio, is not varied here: these checks are about the unfolding.
// Selected MC pairs carry the PID pass probability pid_p (step 13), as in steps 16 and 17.
//
// Also written, for the note:
//   - the diagonal fractions of the migration (of the selected pairs generated in a bin, the
//     fraction reconstructed in the same bin) and the purities (of the pairs reconstructed in a
//     bin, the fraction generated in the same bin);
//   - the relative statistical error of every bin for the three corrections of step 19
//     (1-D bin by bin, 2-D bin by bin, unfolding with 3 iterations).
//
// Reads
//   minitreeFile                                                 tree mc, with the branch "entry" (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz (step 11)
//   output/<variation>/pid_mc_weight/pid_friend.root             tree pid, pid_p (step 13)
//   output/<variation>/pt_shape/pt_shape.root                    best_b, b_low, b_high (step 15)
//   output/<variation>/pt_shape_rho/pt_shape_rho.root            rho_b (step 14; for the sabotage only)
//   output/<variation>/yield_2d/yield_2d.root                    proj_pt_sub, proj_y_sub (step 5)
//   output/<variation>/response/response.root                    hResponseNorm (step 17; only to check this macro against it)
//   output/<variation>/cross_section/cross_section.root          corrected_<x>_sideband_<correction> (step 19)
// Writes, in output/<variation>/unfolding_checks/
//   unfolding_closure.root
//       closure_<x>_iter<k>            3A, in percent, per analysis bin (<x> = pt, y; k = 1..10);
//                                      error = statistics of half B (half A adds about the same)
//       stress_<model>_<x>_iter<k>     3B, in percent (<model> = low, high, rho)
//       prior_<model>_<x>_iter<k>      3C, in percent
//       stability_<x>, purity_<x>      diagonal fractions
//       relerr_<correction>_<x>        relative statistical error of every bin, in percent
//       split_<x>/...                  the histograms of the two halves, input of check_unfolding_toys.C
//   unfolding_closure.txt              every number
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TDirectory.h"
#include "TROOT.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include "step18_unfolding.C" // unfoldWithJacobian, exactly as it is run on the data; brings cuts.h and inputs.h

void check_unfolding_closure(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "unfolding_checks");
    TString base = "output/" + variation + "/";

    const int nHitsFitMin = cutNHitsMin + 1; // the MC hit count includes the vertex
    const double generatedPtMax = 1.0;       // GeV/c, the MC is flat in pair pT up to here
    const double ptTruthMin = 0.2;           // GeV/c, lower edge of the outer truth bin below the measured range
    const double yTruthMargin = 0.05;        // width of the outer truth bin on each side in rapidity
    const int nIterMax = 10;

    // ---------------------------------------------------------------------------------
    // Weights and generated shapes, as in step 16
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open(base + "mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");
    TFile *shapeFile = TFile::Open(base + "pt_shape/pt_shape.root");
    const double phiB = ((TParameter<double> *)shapeFile->Get("best_b"))->GetVal();
    const double lowB = ((TParameter<double> *)shapeFile->Get("b_low"))->GetVal();
    const double highB = ((TParameter<double> *)shapeFile->Get("b_high"))->GetVal();
    TFile *rhoFile = TFile::Open(base + "pt_shape_rho/pt_shape_rho.root");
    const double rhoB = ((TParameter<double> *)rhoFile->Get("rho_b"))->GetVal(); // used for the sabotage test only

    // The generated shapes pT exp(-b pT^2): model 0 = nominal (phi slope); 1, 2 = its bounds; 3 = rho slope (sabotage).
    const int nModels = 4;
    const double slopes[nModels] = {phiB, lowB, highB, rhoB};
    const char *modelName[nModels] = {"phi", "low", "high", "rho"};
    double meanShape[nModels];
    for (int m = 0; m < nModels; m++)
    {
        meanShape[m] = 0;
        for (int k = 0; k < 2000; k++)
        {
            double pt = generatedPtMax * (k + 0.5) / 2000;
            meanShape[m] += pt * std::exp(-slopes[m] * pt * pt) / 2000;
        }
    }

    // ---------------------------------------------------------------------------------
    // Bins: reco = analysis bins; truth = the same plus the outer bins (as in step 16)
    // ---------------------------------------------------------------------------------
    const int nProj = 2; // 0 pair pT, 1 pair rapidity
    const char *projName[nProj] = {"pt", "y"};
    const int nReco[nProj] = {nPtBins, nYBins};
    const int nTruth[nProj] = {nPtBins + 2, nYBins + 2};
    const int fidStart[nProj] = {2, 2}; // first truth bin that is an analysis bin
    double ptTruthEdges[nPtBins + 3], yTruthEdges[nYBins + 3];
    ptTruthEdges[0] = ptTruthMin;
    for (int e = 0; e <= nPtBins; e++) ptTruthEdges[e + 1] = ptEdges[e];
    ptTruthEdges[nPtBins + 2] = generatedPtMax;
    yTruthEdges[0] = yEdges[0] - yTruthMargin;
    for (int e = 0; e <= nYBins; e++) yTruthEdges[e + 1] = yEdges[e];
    yTruthEdges[nYBins + 2] = yEdges[nYBins] + yTruthMargin;
    const double *recoEdges[nProj] = {ptEdges, yEdges};
    const double *truthEdges[nProj] = {ptTruthEdges, yTruthEdges};

    // ---------------------------------------------------------------------------------
    // Histograms. "Full" = all entries (for 3C); "A" = even entries; "B" = odd entries.
    //   gen     generated pairs inside the truth acceptance, truth bins
    //   rec     selected pairs generated inside the truth acceptance, reco bins
    //   counts  the same against (reco, truth): the raw response
    //   feed    selected pairs generated outside the truth acceptance, reco bins
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *genFull[nModels][nProj], *recFull[nModels][nProj], *feedFull[nModels][nProj];
    TH2D *countsFull[nModels][nProj];
    TH1D *genA[nProj], *feedA[nProj];
    TH2D *countsA[nProj];
    TH1D *genB[nModels][nProj], *recB[nModels][nProj], *feedB[nModels][nProj];
    for (int p = 0; p < nProj; p++)
    {
        genA[p] = new TH1D(Form("hGenA_%s", projName[p]), "", nTruth[p], truthEdges[p]);
        feedA[p] = new TH1D(Form("hFeedA_%s", projName[p]), "", nReco[p], recoEdges[p]);
        countsA[p] = new TH2D(Form("hCountsA_%s", projName[p]), "", nReco[p], recoEdges[p], nTruth[p], truthEdges[p]);
        genA[p]->Sumw2();
        feedA[p]->Sumw2();
        countsA[p]->Sumw2();
        for (int m = 0; m < nModels; m++)
        {
            TString tag = Form("_%s_%s", modelName[m], projName[p]);
            genFull[m][p] = new TH1D("hGenFull" + tag, "", nTruth[p], truthEdges[p]);
            recFull[m][p] = new TH1D("hRecFull" + tag, "", nReco[p], recoEdges[p]);
            feedFull[m][p] = new TH1D("hFeedFull" + tag, "", nReco[p], recoEdges[p]);
            countsFull[m][p] = new TH2D("hCountsFull" + tag, "", nReco[p], recoEdges[p], nTruth[p], truthEdges[p]);
            genB[m][p] = new TH1D("hGenB" + tag, "", nTruth[p], truthEdges[p]);
            recB[m][p] = new TH1D("hRecB" + tag, "", nReco[p], recoEdges[p]);
            feedB[m][p] = new TH1D("hFeedB" + tag, "", nReco[p], recoEdges[p]);
            genFull[m][p]->Sumw2();
            recFull[m][p]->Sumw2();
            feedFull[m][p]->Sumw2();
            countsFull[m][p]->Sumw2();
            genB[m][p]->Sumw2();
            recB[m][p]->Sumw2();
            feedB[m][p]->Sumw2();
        }
    }

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *input = TFile::Open(minitreeFile);
    TTree *tree = (TTree *)input->Get("mc");
    tree->AddFriend("pid", base + "pid_mc_weight/pid_friend.root"); // PID pass probability of every reconstructed pair
    tree->SetBranchStatus("*", 0);
    const int nBranches = 22;
    const char *branches[nBranches] = {"entry", "run", "zdc_rate", "mc_pt", "mc_y", "mc_vz", "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                                       "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum", "n_prim_vertices", "n_stored_vertices",
                                       "rc_kp_nhits_fit", "rc_km_nhits_fit", "bbc_east", "bbc_west"};
    for (int k = 0; k < nBranches; k++) tree->SetBranchStatus(branches[k], 1);
    Long64_t sourceEntry;
    Int_t run, rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices, hitsPlus, hitsMinus, bbcEast, bbcWest;
    Float_t zdcRate, mcPt, mcY, mcVz, rcPt, rcY, rcMass, vx, vy, vz;
    tree->SetBranchAddress("entry", &sourceEntry);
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
    Float_t pidP = 1;
    tree->SetBranchStatus("pid_p", 1);
    tree->SetBranchAddress("pid_p", &pidP);

    const Long64_t nEntries = tree->GetEntries();
    for (Long64_t entry = 0; entry < nEntries; entry++)
    {
        tree->GetEntry(entry);

        // event weight (step 11)
        double wRunZdc = 0;
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double eventWeight = wRunZdc * vzWeight->Interpolate(mcVz);
        if (eventWeight == 0) continue;

        // weight of the generated pair for each generated shape
        double pt = mcPt;
        double weight[nModels];
        for (int m = 0; m < nModels; m++)
            weight[m] = eventWeight * pt * std::exp(-slopes[m] * pt * pt) / meanShape[m];

        // selection of the reconstructed pair, as in steps 16 and 17
        bool passNPrim = primaryTracks == 2 && vertices == storedVertices;
        if (!cutRequireNPrim2) passNPrim = true;
        bool selected = rcBoth == 1 && sameVertex == 1 && vertexTracks == 2 && passNPrim && passBbcVeto(bbcEast != 0, bbcWest != 0) &&
                        hitsPlus >= nHitsFitMin && hitsMinus >= nHitsFitMin && std::abs(vz - cutVzCentre) <= cutVzHalfWidth &&
                        std::hypot(vx, vy) <= cutVrMax && std::abs(rcY) < cutPairYMax && rcPt > cutPairPtMin && rcPt < cutPairPtMax && rcMass > cutMassWindowLow &&
                        rcMass < cutMassWindowHigh;

        // truth acceptance and values of the two projections
        bool inVz = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth;
        bool insideTruth[nProj] = {inVz && std::abs(mcY) < cutPairYMax && mcPt >= ptTruthMin && mcPt <= generatedPtMax,
                                   inVz && mcPt > cutPairPtMin && mcPt < cutPairPtMax};
        double truthValue[nProj], recoValue[nProj] = {rcPt, rcY};
        truthValue[0] = mcPt;
        if (mcPt >= float(generatedPtMax)) truthValue[0] = std::nextafter(generatedPtMax, 0.);
        truthValue[1] = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[nYBins + 2], 0.));

        bool halfA = sourceEntry % 2 == 0;
        for (int p = 0; p < nProj; p++)
        {
            for (int m = 0; m < nModels; m++)
            {
                double passWeight = weight[m] * pidP; // a selected pair counts with its PID pass probability
                if (!insideTruth[p])
                {
                    if (!selected) continue;
                    feedFull[m][p]->Fill(recoValue[p], passWeight);
                    if (!halfA) feedB[m][p]->Fill(recoValue[p], passWeight);
                    if (halfA && m == 0) feedA[p]->Fill(recoValue[p], passWeight);
                    continue;
                }
                genFull[m][p]->Fill(truthValue[p], weight[m]);
                if (!halfA) genB[m][p]->Fill(truthValue[p], weight[m]);
                if (halfA && m == 0) genA[p]->Fill(truthValue[p], weight[m]);
                if (!selected) continue;
                recFull[m][p]->Fill(recoValue[p], passWeight);
                countsFull[m][p]->Fill(recoValue[p], truthValue[p], passWeight);
                if (!halfA) recB[m][p]->Fill(recoValue[p], passWeight);
                if (halfA && m == 0) countsA[p]->Fill(recoValue[p], truthValue[p], passWeight);
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Normalized responses: cell / generated pairs of the truth bin
    // ---------------------------------------------------------------------------------
    TH2D *responseA[nProj], *responseFull[nModels][nProj];
    for (int p = 0; p < nProj; p++)
    {
        responseA[p] = (TH2D *)countsA[p]->Clone(Form("hResponseA_%s", projName[p]));
        responseA[p]->Reset();
        for (int j = 1; j <= nTruth[p]; j++)
            for (int i = 1; i <= nReco[p]; i++) responseA[p]->SetBinContent(i, j, countsA[p]->GetBinContent(i, j) / genA[p]->GetBinContent(j));
        for (int m = 0; m < nModels; m++)
        {
            responseFull[m][p] = (TH2D *)countsFull[m][p]->Clone(Form("hResponseFull_%s_%s", modelName[m], projName[p]));
            responseFull[m][p]->Reset();
            for (int j = 1; j <= nTruth[p]; j++)
                for (int i = 1; i <= nReco[p]; i++)
                    responseFull[m][p]->SetBinContent(i, j, countsFull[m][p]->GetBinContent(i, j) / genFull[m][p]->GetBinContent(j));
        }
    }

    FILE *summary = fopen(outDir + "unfolding_closure.txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Checks of the unfolding, %s, variation %s\n", sampleName, variation.Data());
        fprintf(out, "# generated shape pT exp(-b pT^2); selected pairs weighted with pid_p\n");
        fprintf(out, "# nominal (phi): b = %.3f; bounds of the phi slope: low b = %.3f, high b = %.3f; rho slope (DELIBERATE SABOTAGE): b = %.3f (GeV/c)^-2\n", phiB, lowB, highB, rhoB);
        fprintf(out, "# half A = even source entries (response, prior), half B = odd source entries (fake data). R is not varied.\n");
    }

    // Check of this macro: its full-statistics nominal response against the one of step 16
    TFile *responseFile = TFile::Open(base + "response/response.root");
    double largestDifference = 0;
    for (int p = 0; p < nProj; p++)
    {
        TH2D *chainResponse = (TH2D *)responseFile->Get(p == 0 ? "hResponseNorm" : "rapidity/hResponseNorm");
        for (int j = 1; j <= nTruth[p]; j++)
            for (int i = 1; i <= nReco[p]; i++)
            {
                double mine = responseFull[0][p]->GetBinContent(i, j), theirs = chainResponse->GetBinContent(i, j);
                if (theirs > 0) largestDifference = std::max(largestDifference, std::abs(mine / theirs - 1));
            }
    }
    for (FILE *out : streams) fprintf(out, "check: nominal response of this macro against step 17, largest relative difference of a cell: %.2e\n", largestDifference);

    // ---------------------------------------------------------------------------------
    // 3A and 3B: half A unfolds half B
    //   closure[p][iter]            B with the nominal slope
    //   stress[m][p][iter]          B with the slope of model m (1 low, 2 high, 3 rho = sabotage)
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    TH1D *closure[nProj][nIterMax + 1], *stress[nModels][nProj][nIterMax + 1], *prior[nModels][nProj][nIterMax + 1];
    for (int p = 0; p < nProj; p++)
    {
        for (int iter = 1; iter <= nIterMax; iter++)
        {
            closure[p][iter] = new TH1D(Form("closure_%s_iter%d", projName[p], iter), "", nReco[p], recoEdges[p]);
            for (int m = 0; m < nModels; m++)
            {
                TH1D *hist = closure[p][iter];
                if (m > 0)
                {
                    stress[m][p][iter] = new TH1D(Form("stress_%s_%s_iter%d", modelName[m], projName[p], iter), "", nReco[p], recoEdges[p]);
                    prior[m][p][iter] = new TH1D(Form("prior_%s_%s_iter%d", modelName[m], projName[p], iter), "", nReco[p], recoEdges[p]);
                    hist = stress[m][p][iter];
                }
                double unfolded[12] = {0}, folded[12] = {0}, covariance[12][12] = {{0}};
                unfoldWithJacobian(recB[m][p], responseA[p], genA[p], fidStart[p], iter, unfolded, folded, covariance);
                for (int b = 1; b <= nReco[p]; b++)
                {
                    double truth = genB[m][p]->GetBinContent(fidStart[p] + b - 1);
                    hist->SetBinContent(b, 100 * (unfolded[b] / truth - 1));
                    hist->SetBinError(b, 100 * std::sqrt(covariance[b][b]) / truth);
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // 3C: the data unfolded with each alternative response and prior against the nominal ones
    // ---------------------------------------------------------------------------------
    TFile *yieldFile = TFile::Open(base + "yield_2d/yield_2d.root");
    TH1D *dataYield[nProj] = {(TH1D *)yieldFile->Get("proj_pt_sub"), (TH1D *)yieldFile->Get("proj_y_sub")};
    for (int p = 0; p < nProj; p++)
    {
        // The response describes pairs generated inside the truth acceptance: scale the data by the
        // fraction of the selected MC pairs of each reco bin that were generated inside (as step 18).
        TH1D *dataInput[nModels];
        for (int m = 0; m < nModels; m++)
        {
            dataInput[m] = (TH1D *)dataYield[p]->Clone(Form("data_input_%s_%s", modelName[m], projName[p]));
            dataInput[m]->SetDirectory(0);
            for (int b = 1; b <= nReco[p]; b++)
            {
                double inside = recFull[m][p]->GetBinContent(b);
                double keep = inside / (inside + feedFull[m][p]->GetBinContent(b));
                dataInput[m]->SetBinContent(b, keep * dataYield[p]->GetBinContent(b));
                dataInput[m]->SetBinError(b, keep * dataYield[p]->GetBinError(b));
            }
        }
        for (int iter = 1; iter <= nIterMax; iter++)
        {
            double nominal[12] = {0}, folded[12] = {0}, covariance[12][12] = {{0}};
            unfoldWithJacobian(dataInput[0], responseFull[0][p], genFull[0][p], fidStart[p], iter, nominal, folded, covariance);
            for (int m = 1; m < nModels; m++)
            {
                double alternative[12] = {0};
                unfoldWithJacobian(dataInput[m], responseFull[m][p], genFull[m][p], fidStart[p], iter, alternative, folded, covariance);
                for (int b = 1; b <= nReco[p]; b++) prior[m][p][iter]->SetBinContent(b, 100 * (alternative[b] / nominal[b] - 1));
            }
        }
    }

    // print the tests
    const char *modelTitle[nModels] = {"phi slope (nominal)", "LOWER bound of the phi slope", "UPPER bound of the phi slope", "RHO slope: DELIBERATE SABOTAGE, expected not to close in y"};
    for (FILE *out : streams)
    {
        for (int p = 0; p < nProj; p++)
        {
            fprintf(out, "\n3A. Same-slope closure: A (phi slope) unfolds B (phi slope), unfolded / generated - 1 [%%], +- statistics of B, pair %s\niter", projName[p]);
            for (int b = 1; b <= nReco[p]; b++) fprintf(out, "        bin %d      ", b);
            fprintf(out, "\n");
            for (int iter = 1; iter <= nIterMax; iter++)
            {
                fprintf(out, "%4d", iter);
                for (int b = 1; b <= nReco[p]; b++) fprintf(out, "   %+6.2f +- %4.2f", closure[p][iter]->GetBinContent(b), closure[p][iter]->GetBinError(b));
                fprintf(out, "\n");
            }
        }
        for (int m = 1; m < nModels; m++)
        {
            for (int p = 0; p < nProj; p++)
            {
                fprintf(out, "\n3B. Reweighted stress test: A (phi slope) unfolds B generated with the %s, unfolded / generated - 1 [%%], pair %s\niter", modelTitle[m], projName[p]);
                for (int b = 1; b <= nReco[p]; b++) fprintf(out, "        bin %d      ", b);
                fprintf(out, "\n");
                for (int iter = 1; iter <= nIterMax; iter++)
                {
                    fprintf(out, "%4d", iter);
                    for (int b = 1; b <= nReco[p]; b++) fprintf(out, "   %+6.2f +- %4.2f", stress[m][p][iter]->GetBinContent(b), stress[m][p][iter]->GetBinError(b));
                    fprintf(out, "\n");
                }
            }
        }
        for (int m = 1; m < nModels; m++)
        {
            for (int p = 0; p < nProj; p++)
            {
                fprintf(out, "\n3C. Prior check on the data: unfolded with the response and prior of the %s / with the nominal ones - 1 [%%], pair %s\niter", modelTitle[m], projName[p]);
                for (int b = 1; b <= nReco[p]; b++) fprintf(out, "   bin %d ", b);
                fprintf(out, "\n");
                for (int iter = 1; iter <= nIterMax; iter++)
                {
                    fprintf(out, "%4d", iter);
                    for (int b = 1; b <= nReco[p]; b++) fprintf(out, "   %+6.2f", prior[m][p][iter]->GetBinContent(b));
                    fprintf(out, "\n");
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Diagonal fractions of the nominal full-statistics response
    //   stability: of the selected pairs generated in an analysis bin, the fraction reconstructed in it
    //   purity:    of the selected pairs reconstructed in an analysis bin (generated inside the
    //              truth acceptance), the fraction generated in it
    // ---------------------------------------------------------------------------------
    TH1D *stability[nProj], *purity[nProj];
    for (int p = 0; p < nProj; p++)
    {
        stability[p] = new TH1D(Form("stability_%s", projName[p]), "", nReco[p], recoEdges[p]);
        purity[p] = new TH1D(Form("purity_%s", projName[p]), "", nReco[p], recoEdges[p]);
        for (int b = 1; b <= nReco[p]; b++)
        {
            int j = fidStart[p] + b - 1;
            double fromTruth = 0, intoReco = 0;
            for (int i = 1; i <= nReco[p]; i++) fromTruth += countsFull[0][p]->GetBinContent(i, j);
            for (int jj = 1; jj <= nTruth[p]; jj++) intoReco += countsFull[0][p]->GetBinContent(b, jj);
            stability[p]->SetBinContent(b, countsFull[0][p]->GetBinContent(b, j) / fromTruth);
            purity[p]->SetBinContent(b, countsFull[0][p]->GetBinContent(b, j) / intoReco);
        }
        for (FILE *out : streams)
        {
            fprintf(out, "\ndiagonal fractions, pair %s:\n  stability (generated in the bin -> reconstructed in it):", projName[p]);
            for (int b = 1; b <= nReco[p]; b++) fprintf(out, " %.3f", stability[p]->GetBinContent(b));
            fprintf(out, "\n  purity (reconstructed in the bin <- generated in it):   ");
            for (int b = 1; b <= nReco[p]; b++) fprintf(out, " %.3f", purity[p]->GetBinContent(b));
            fprintf(out, "\n  feed-in from outside the truth acceptance, per reco bin:");
            for (int b = 1; b <= nReco[p]; b++)
                fprintf(out, " %.4f", feedFull[0][p]->GetBinContent(b) / (feedFull[0][p]->GetBinContent(b) + recFull[0][p]->GetBinContent(b)));
            fprintf(out, "\n");
        }
    }

    // ---------------------------------------------------------------------------------
    // Relative statistical error of every bin for the three corrections of step 19
    // ---------------------------------------------------------------------------------
    TFile *crossFile = TFile::Open(base + "cross_section/cross_section.root");
    const int nCorrections = 3;
    const char *correctionName[nCorrections] = {"binbybin", "binbybin2d", "unfolding"};
    TH1D *relativeError[nCorrections][nProj];
    gROOT->cd();
    for (int p = 0; p < nProj; p++)
    {
        for (FILE *out : streams) fprintf(out, "\nrelative statistical error of the corrected yield [%%], pair %s (sideband yield)\n%-12s", projName[p], "correction");
        for (FILE *out : streams)
        {
            for (int b = 1; b <= nReco[p]; b++) fprintf(out, "   bin %d", b);
            fprintf(out, "\n");
        }
        for (int k = 0; k < nCorrections; k++)
        {
            TH1D *corrected = (TH1D *)crossFile->Get(Form("corrected_%s_sideband_%s", projName[p], correctionName[k]));
            relativeError[k][p] = new TH1D(Form("relerr_%s_%s", correctionName[k], projName[p]), "", nReco[p], recoEdges[p]);
            for (int b = 1; b <= nReco[p]; b++) relativeError[k][p]->SetBinContent(b, 100 * corrected->GetBinError(b) / corrected->GetBinContent(b));
            for (FILE *out : streams)
            {
                fprintf(out, "%-12s", correctionName[k]);
                for (int b = 1; b <= nReco[p]; b++) fprintf(out, "   %5.1f", relativeError[k][p]->GetBinContent(b));
                fprintf(out, "      corrected yields:");
                for (int b = 1; b <= nReco[p]; b++) fprintf(out, "  %.0f +- %.0f", corrected->GetBinContent(b), corrected->GetBinError(b));
                fprintf(out, "\n");
            }
        }
    }
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "unfolding_closure.root", "RECREATE");
    TParameter<double>("slope_phi", phiB).Write();
    TParameter<double>("slope_low", lowB).Write();
    TParameter<double>("slope_high", highB).Write();
    TParameter<double>("slope_rho", rhoB).Write();
    TParameter<int>("nIterMax", nIterMax).Write();
    for (int p = 0; p < nProj; p++)
    {
        outFile->cd();
        for (int iter = 1; iter <= nIterMax; iter++)
        {
            closure[p][iter]->Write();
            for (int m = 1; m < nModels; m++)
            {
                stress[m][p][iter]->Write();
                prior[m][p][iter]->Write();
            }
        }
        stability[p]->Write();
        purity[p]->Write();
        for (int k = 0; k < nCorrections; k++) relativeError[k][p]->Write();
        // the two halves, for check_unfolding_toys.C
        TDirectory *dir = outFile->mkdir(Form("split_%s", projName[p]));
        dir->cd();
        genA[p]->Write("hGenA");
        countsA[p]->Write("hCountsA");
        responseA[p]->Write("hResponseA");
        feedA[p]->Write("hFeedA");
        for (int m = 0; m < nModels; m++)
        {
            genB[m][p]->Write(Form("hGenB_%s", modelName[m]));
            recB[m][p]->Write(Form("hRecB_%s", modelName[m]));
            feedB[m][p]->Write(Form("hFeedB_%s", modelName[m]));
        }
    }
    outFile->Close();
    printf("wrote %sunfolding_closure.root and .txt\n", outDir.Data());
}
