// Run from results/incoherent/:   root -l -b -q 'step17_response.C("nominal")'
//
// STEP 17. Response matrices of the incoherent selection, in pair pT and in pair rapidity: the input
// of the unfolding (step 18), the alternative to the bin-by-bin correction of step 16.
// (Copy of mc_analysis/step2_incoherent/folding/folding.C.)
//
//     hResponseNorm(i, j) = selected MC pairs reconstructed in bin i and generated in truth bin j
//                           ---------------------------------------------------------------------
//                           all generated MC pairs in truth bin j
//
// so the sum over i is the selection efficiency of truth bin j, and
//     (expected pairs in reco bin i) = sum over j of hResponseNorm(i, j) * (generated pairs in truth bin j).
// hMigration is the same cell divided by the SELECTED pairs of truth bin j (no efficiency).
//
// Truth acceptance (the population the response describes):
//     pair pT:   generated |vz - cutVzCentre| <= cutVzHalfWidth, generated |y| < cutPairYMax
//                and ptTruthMin <= generated pT <= generatedPtMax (the range of the truth bins)
//     pair y:    generated |vz - cutVzCentre| <= cutVzHalfWidth and cutPairPtMin < generated pT < cutPairPtMax
// Selected pairs generated outside it are the "feed-in" (hFeedIn, in reco bins); hRecoAll is all
// selected pairs. Step 18 scales the data by hRec / hRecoAll before unfolding.
//
// Truth bins = the analysis bins of cuts.h plus outer bins, so that pairs generated outside the
// measured range but reconstructed inside it are part of the response:
//     pair pT:   one bin from ptTruthMin (0.2 GeV/c) to cutPairPtMin, ptEdges, and one bin from
//                cutPairPtMax to the end of the generated range (1 GeV/c)
//     pair y:    yEdges, and one bin of 0.05 on each side (everything generated outside goes there)
//
// Weight of a generated phi, as in step 16:
//     event weight w_run_zdc(run, R) * w_vz(true vz)  (step 11), times the pT weight
//     pT * exp(-b pT^2) / (its mean over the generated range), pT = GENERATED pair pT.
// Two generated shapes, filled in ONE pass over the tree:
//     nominal ("phi"): b = best_b, fitted to the incoherent phi data (step 15). Stored at the top of the file.
//     alternative ("alt"): b = b_high, the upper bound of the same fit (b_low in the variation that already uses
//                          b_high). Stored in the folder alt_response. Only a cross-check of the prior.
//     The slope of the incoherent rho (step 14) is NOT used: for incoherent production the slope depends on the
//     meson, so the rho cannot stand in for the phi (it can for coherent production, where the nucleus sets it).
//                      Only used as a cross-check of the prior.
//
// PID: the PID cuts are not applied to the MC tracks. A selected pair passes them with probability
// pid_p (step 13). The selected fills (hRec, hResponse, hRecoAll, hFeedIn) get weight * pid_p; the
// part that fails the PID, weight * (1 - pid_p), goes to hMiss, so hGen = selected + hMiss still holds.
//
// MC statistical covariance of the normalized cells of one truth bin j (hResponseNormCov(i, k, j)):
// the cells of one truth bin share the denominator, and each cell is part of it.
//
// Reads
//   minitreeFile                                                 tree mc (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz (step 11)
//   output/<variation>/pid_mc_weight/pid_friend.root             tree pid, branch pid_p (step 13)
//   output/<variation>/pt_shape/pt_shape.root                    best_b (step 15)
// Writes, in output/<variation>/response/
//   response.root   pair pT at the top, pair y in the folder rapidity/; the alternative shape in
//                   alt_response/ and alt_response/rapidity/. In each:
//                       hPtGen (hYGen)   generated pairs inside the truth acceptance, truth bins
//                       hPtRec (hYRec)   selected pairs generated inside the truth acceptance, reco bins
//                       hResponse        raw weighted counts (x = reco bin, y = truth bin)
//                       hResponseNorm, hMigration, hResponseNormCov, hMigrationCov
//                       hSelectedTruth, hEfficiency, hMiss, hFeedIn, hRecoAll
//                       hFolded, hPctDiff (closure: hResponseNorm * hGen against hRec)
//                       slopeB (TParameter<double>): b of the generated shape
//   response.pdf/.png, response_y.*, response_alt.*, response_alt_y.*   hResponseNorm and hMigration
//   response.txt    the matrices, the efficiencies and the feed-in fractions
#include "TFile.h"
#include "TDirectory.h"
#include "TParameter.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TString.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"

void step17_response(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "response");

    // The MC hit count includes the vertex: data nhits >= N is getNhitsFit() >= N + 1.
    const int nHitsFitMin = cutNHitsMin + 1;
    // The MC is generated flat in pair pT between 0 and this value.
    const double generatedPtMax = 1.0; // GeV/c
    // Lower edge of the outer truth bin below the measured pT range.
    const double ptTruthMin = 0.2; // GeV/c
    // Width of the outer truth bin on each side of the measured rapidity range.
    const double yTruthMargin = 0.05;

    // ---------------------------------------------------------------------------------
    // Event weights (step 11)
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open("output/" + variation + "/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");

    // ---------------------------------------------------------------------------------
    // Generated pT shapes pT * exp(-b pT^2): b of the phi data (step 15, nominal) and a bound of the same fit (alternative)
    // ---------------------------------------------------------------------------------
    TFile *shapeFile = TFile::Open("output/" + variation + "/pt_shape/pt_shape.root");
    double phiB = ((TParameter<double> *)shapeFile->Get("best_b"))->GetVal(); // slope b [(GeV/c)^-2]
    if (ptShapeChoice == -1) phiB = ((TParameter<double> *)shapeFile->Get("b_low"))->GetVal();  // cuts.h: lower bound of the slope
    if (ptShapeChoice == 1) phiB = ((TParameter<double> *)shapeFile->Get("b_high"))->GetVal();  // cuts.h: upper bound of the slope
    // alternative: the upper bound of the phi slope; the lower bound when the upper one is already the nominal
    double altB = ((TParameter<double> *)shapeFile->Get("b_high"))->GetVal();
    if (ptShapeChoice == 1) altB = ((TParameter<double> *)shapeFile->Get("b_low"))->GetVal();

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    // Open the minitree for reading.
    TFile input(minitreeFile, "READ");
    TTree *tree = input.Get<TTree>("mc");
    if (!tree) {
        std::printf("Could not open tree mc in %s\n", input.GetName());
        return;
    }

    // Replace the previous outputs for this macro on each run.
    const TString outName = "response";
    TFile output(outDir + outName + ".root", "RECREATE");
    if (output.IsZombie()) return;
    output.cd();

    // PID pass probability of every reconstructed pair: a friend tree, same entries, same order.
    tree->AddFriend("pid", "output/" + variation + "/pid_mc_weight/pid_friend.root"); // PID pass probability pid_p
    Float_t pidP = 1;

    // Read only the minitree branches used by these two projections.
    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"run", "zdc_rate", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum",
                               "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit",
                               "bbc_east", "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    // Generated pair, the run and ZDC rate of the zero-bias event for the event weight,
    // the reconstructed pair, its vertex, the track quality and the BBC bits.
    Int_t run;
    Float_t zdcRate, mcPt, mcY, mcVz;
    Float_t rcPt, rcY, rcMass, vx, vy, vz;
    Int_t rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;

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
    tree->SetBranchStatus("pid_p", 1);
    tree->SetBranchAddress("pid_p", &pidP);

    // ---------------------------------------------------------------------------------
    // Bins. Reco = the analysis bins of cuts.h. Truth = the same plus the outer bins.
    // ---------------------------------------------------------------------------------
    const int nPtTruth = nPtBins + 2; // one outer bin below cutPairPtMin, one above cutPairPtMax
    const int nYTruth = nYBins + 2;   // one outer bin on each side
    double ptTruthEdges[nPtTruth + 1];
    double yTruthEdges[nYTruth + 1];
    const double *ptRecoEdges = ptEdges;
    const double *yRecoEdges = yEdges;
    ptTruthEdges[0] = ptTruthMin;
    for (int e = 0; e <= nPtBins; e++) ptTruthEdges[e + 1] = ptEdges[e];
    ptTruthEdges[nPtTruth] = generatedPtMax;
    yTruthEdges[0] = yEdges[0] - yTruthMargin;
    for (int e = 0; e <= nYBins; e++) yTruthEdges[e + 1] = yEdges[e];
    yTruthEdges[nYTruth] = yEdges[nYBins] + yTruthMargin;

    // Build both the nominal (b = best_b of step 15) and the cross-check (a bound of that fit)
    // responses in ONE pass over the tree.
    const double slopes[2] = {phiB, altB};
    const char *labels[2]  = {"phi", "alt"};
    // meanShape: the average of each shape over the flat generated range, as in step 16.
    double meanShape[2] = {0, 0};
    for (int m = 0; m < 2; ++m) {
        for (int k = 0; k < 2000; ++k) {
            double pt = generatedPtMax * (k + 0.5) / 2000;
            meanShape[m] += pt * std::exp(-slopes[m] * pt * pt) / 2000;
        }
    }

    // Summary file; every line is also printed.
    FILE *summary = fopen(outDir + outName + ".txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Response matrices, %s, variation %s\n", sampleName, variation.Data());
        fprintf(out, "generated shape pT exp(-b pT^2), selected pairs weighted with pid_p\n");
        fprintf(out, "nominal (phi, step 15): b = %.6f (GeV/c)^-2;  alternative (bound of the phi slope): b = %.6f (GeV/c)^-2\n", phiB, altB);
    }

    // ---------------------------------------------------------------------------------
    // Histograms: [model][projection], model 0 = phi (nominal), 1 = alternative; projection 0 = pT, 1 = y
    // ---------------------------------------------------------------------------------
    TDirectory *dirs[2][2];
    TH1D *hGen[2][2], *hRec[2][2], *hMiss[2][2], *hFeedIn[2][2], *hRecoAll[2][2];
    TH2D *hResponse[2][2];

    for (int m = 0; m < 2; ++m) {
        TDirectory *group = (m == 1) ? output.mkdir("alt_response") : &output;
        for (int proj = 0; proj < 2; ++proj) {
            const bool rapidity = (proj == 1);
            const int nTruth = rapidity ? nYTruth : nPtTruth;
            const int nReco  = rapidity ? nYBins : nPtBins;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
            const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";

            dirs[m][proj] = rapidity ? group->mkdir("rapidity") : group;
            dirs[m][proj]->cd();
            TParameter<double>("slopeB", slopes[m]).Write();

            // Missed pairs are counted in truth bins. Feed-in is counted in reconstructed bins.
            hGen[m][proj]      = new TH1D(rapidity ? "hYGen" : "hPtGen", "Generated;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            hRec[m][proj]      = new TH1D(rapidity ? "hYRec" : "hPtRec", "Reconstructed;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hResponse[m][proj] = new TH2D("hResponse", "Response;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
            hMiss[m][proj]     = new TH1D("hMiss", "Generated in acceptance, missed;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            hFeedIn[m][proj]   = new TH1D("hFeedIn", "Selected from outside truth acceptance;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hRecoAll[m][proj]  = new TH1D("hRecoAll", "All selected pairs;" + recoAxis + ";Weighted pairs", nReco, recoEdges);

            // Keep the sum of squared event weights in each bin before any fills.
            hGen[m][proj]->Sumw2();
            hRec[m][proj]->Sumw2();
            hResponse[m][proj]->Sumw2();
            hMiss[m][proj]->Sumw2();
            hFeedIn[m][proj]->Sumw2();
            hRecoAll[m][proj]->Sumw2();
        }
    }

    // ---------------------------------------------------------------------------------
    // Single pass over minitree for all 4 (model x projection) combinations
    // ---------------------------------------------------------------------------------
    const Long64_t entries = tree->GetEntries();
    for (Long64_t entry = 0; entry < entries; ++entry) {
        tree->GetEntry(entry);

        // Event weight (step 11), looked up as in step 16.
        double wRunZdc = 0; // stays 0 if the zero-bias run is not in the good-run data
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double wVz = vzWeight->Interpolate(mcVz);
        double eventWeight = wRunZdc * wVz;
        if (eventWeight == 0) continue;

        // Weight of the generated pair for each of the two pT shapes.
        double pt = mcPt;
        double wModel[2];
        for (int m = 0; m < 2; ++m) {
            wModel[m] = eventWeight * pt * std::exp(-slopes[m] * pt * pt) / meanShape[m];
        }

        // Apply the cuts of cuts.h to the reconstructed pair, as in step 16.
        bool passBoth = rcBoth == 1;                                            // both kaons have a reco track
        bool passSameVertex = sameVertex == 1;                                  // on one vertex
        bool passVertexMult = vertexTracks == 2;                                // that vertex has 2 primary tracks
        bool passNPrim = primaryTracks == 2 && vertices == storedVertices;      // exactly 2 primary tracks in the event
        bool passBbc = passBbcVeto(bbcEast != 0, bbcWest != 0);       // BBC veto of the zero-bias event (cutBbcVeto in cuts.h)
        if (!cutRequireNPrim2) passNPrim = true;                                // switched off in cuts.h
        bool passHits = hitsPlus >= nHitsFitMin && hitsMinus >= nHitsFitMin;    // track quality
        bool passVz = std::abs(vz - cutVzCentre) <= cutVzHalfWidth;             // reconstructed vertex z
        bool passVr = std::hypot(vx, vy) <= cutVrMax;                           // reconstructed vertex r
        bool passY = std::abs(rcY) < cutPairYMax;                               // pair rapidity
        bool passMass = rcMass > cutMassWindowLow && rcMass < cutMassWindowHigh; // phi mass window
        bool passPt = rcPt > cutPairPtMin && rcPt < cutPairPtMax;               // incoherent pair pT
        bool goodVertex = passBoth && passSameVertex && passVertexMult && passNPrim && passVz && passVr;
        bool selected = goodVertex && passBbc && passHits && passY && passPt && passMass;

        // Define the truth acceptance separately for each measured spectrum.
        bool inVz = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth;
        bool inTruthPt = inVz && std::abs(mcY) < cutPairYMax && mcPt >= ptTruthMin && mcPt <= generatedPtMax;
        bool inTruthY  = inVz && mcPt > cutPairPtMin && mcPt < cutPairPtMax;

        // Truth values: the upper end of the generated pT range goes into the last pT bin, and
        // everything generated outside the measured rapidity range into the outer rapidity bins.
        double truthPt = (mcPt >= float(generatedPtMax)) ? std::nextafter(generatedPtMax, 0.) : double(mcPt);
        double truthY  = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[nYTruth], 0.));

        for (int m = 0; m < 2; ++m) {
            double wt = wModel[m];          // generated weight
            double wtPass = wt * pidP;       // selected pair that passes the PID
            double wtFail = wt * (1 - pidP); // selected pair that fails the PID: counted as missed

            // pT projection (proj = 0). Keep selected feed-in separate from the response for
            // in-acceptance truth; every truth pair is either missed or contributes to one cell.
            if (selected) hRecoAll[m][0]->Fill(rcPt, wtPass);
            if (!inTruthPt) {
                if (selected) hFeedIn[m][0]->Fill(rcPt, wtPass);
            } else {
                hGen[m][0]->Fill(truthPt, wt);
                if (!selected) {
                    hMiss[m][0]->Fill(truthPt, wt);
                } else {
                    hRec[m][0]->Fill(rcPt, wtPass);
                    hResponse[m][0]->Fill(rcPt, truthPt, wtPass);
                    hMiss[m][0]->Fill(truthPt, wtFail);
                }
            }

            // rapidity projection (proj = 1), the same logic
            if (selected) hRecoAll[m][1]->Fill(rcY, wtPass);
            if (!inTruthY) {
                if (selected) hFeedIn[m][1]->Fill(rcY, wtPass);
            } else {
                hGen[m][1]->Fill(truthY, wt);
                if (!selected) {
                    hMiss[m][1]->Fill(truthY, wt);
                } else {
                    hRec[m][1]->Fill(rcY, wtPass);
                    hResponse[m][1]->Fill(rcY, truthY, wtPass);
                    hMiss[m][1]->Fill(truthY, wtFail);
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------
    // Normalize responses, compute MC covariances, verify closure, plot and save
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    for (int m = 0; m < 2; ++m) {
        for (int proj = 0; proj < 2; ++proj) {
            const bool rapidity = (proj == 1);
            const int nTruth = rapidity ? nYTruth : nPtTruth;
            const int nReco  = rapidity ? nYBins : nPtBins;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges  = rapidity ? yRecoEdges  : ptRecoEdges;
            const TString recoAxis  = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";
            const TString observable = rapidity ? "pair rapidity" : "pair p_{T}";
            const TString plotName = outDir + outName + (m == 1 ? "_alt" : "") + (rapidity ? "_y" : "");

            // Full response divides by all generated pairs. Migration divides by selected pairs
            // reconstructed inside the measured range. Each denominator is for one truth bin j.
            dirs[m][proj]->cd();
            TH2D *hRespNorm = (TH2D *)hResponse[m][proj]->Clone("hResponseNorm");
            TH2D *hMig      = (TH2D *)hResponse[m][proj]->Clone("hMigration");
            hRespNorm->SetTitle(Form("Response including efficiency (%s b=%.2f)", labels[m], slopes[m]));
            hMig->SetTitle(Form("Migration among selected pairs (%s b=%.2f)", labels[m], slopes[m]));
            hRespNorm->Reset();
            hMig->Reset();

            // Selected pairs per truth bin, and the selection efficiency of each truth bin.
            TH1D *hSelectedTruth = hResponse[m][proj]->ProjectionY("hSelectedTruth", 1, nReco, "e");
            TH1D *hEfficiency = (TH1D *)hGen[m][proj]->Clone("hEfficiency");
            hEfficiency->SetTitle("Selection efficiency;" + truthAxis + ";Efficiency");
            hEfficiency->Divide(hSelectedTruth, hGen[m][proj], 1, 1, "B");

            // Axes i and k are reconstructed bins. Axis j is the common generated bin.
            TString covTitle = "MC statistical covariance;" + recoAxis + " i;" + recoAxis + " k;" + truthAxis;
            TH3D fullCov("hResponseNormCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
            TH3D migrationCov("hMigrationCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);

            for (int j = 1; j <= nTruth; ++j) {
                double generated = hGen[m][proj]->GetBinContent(j);
                double selected  = hSelectedTruth->GetBinContent(j);
                double genVar = std::pow(hGen[m][proj]->GetBinError(j), 2);
                double selVar = std::pow(hSelectedTruth->GetBinError(j), 2);
                if (generated <= 0) continue;

                // Divide the same raw cell by all generated pairs or by selected pairs.
                for (int i = 1; i <= nReco; ++i) {
                    double cell = hResponse[m][proj]->GetBinContent(i, j);
                    hRespNorm->SetBinContent(i, j, cell / generated);
                    if (selected > 0) hMig->SetBinContent(i, j, cell / selected);
                }

                // Both denominators contain the cell. Propagate their shared counting errors.
                for (int i = 1; i <= nReco; ++i) {
                    double vi = std::pow(hResponse[m][proj]->GetBinError(i, j), 2);
                    double ri = hRespNorm->GetBinContent(i, j);
                    double mi = hMig->GetBinContent(i, j);
                    for (int k = 1; k <= nReco; ++k) {
                        double vk = std::pow(hResponse[m][proj]->GetBinError(k, j), 2);
                        double diag = (i == k) ? vi : 0.;
                        double rk = hRespNorm->GetBinContent(k, j);
                        double covR = (diag - rk * vi - ri * vk + ri * rk * genVar) / (generated * generated);
                        fullCov.SetBinContent(i, k, j, covR);
                        if (selected > 0) {
                            double mk = hMig->GetBinContent(k, j);
                            double covM = (diag - mk * vi - mi * vk + mi * mk * selVar) / (selected * selected);
                            migrationCov.SetBinContent(i, k, j, covM);
                        }
                    }
                    hRespNorm->SetBinError(i, j, std::sqrt(std::max(0., fullCov.GetBinContent(i, i, j))));
                    hMig->SetBinError(i, j, std::sqrt(std::max(0., migrationCov.GetBinContent(i, i, j))));
                }
            }

            // Folding self-check: hResponseNorm * hGen should reproduce hRec bin contents.
            TH1D *hFolded = (TH1D *)hRec[m][proj]->Clone("hFolded");
            hFolded->Reset("ICESM");
            for (int i = 1; i <= nReco; ++i) {
                double val = 0;
                for (int j = 1; j <= nTruth; ++j)
                    val += hRespNorm->GetBinContent(i, j) * hGen[m][proj]->GetBinContent(j);
                hFolded->SetBinContent(i, val);
                // Folding the same events recovers their direct weighted count and its error.
                hFolded->SetBinError(i, hRec[m][proj]->GetBinError(i));
            }

            // Percent difference histogram: 100 * (Folded - hRec) / hRec.
            TH1D *hPctDiff = (TH1D *)hRec[m][proj]->Clone("hPctDiff");
            hPctDiff->Reset("ICESM");
            double maxAbsPct = 0.0;
            for (int i = 1; i <= nReco; ++i) {
                double rec = hRec[m][proj]->GetBinContent(i);
                double pct = (rec != 0) ? 100.0 * (hFolded->GetBinContent(i) - rec) / rec : 0.0;
                hPctDiff->SetBinContent(i, pct);
                hPctDiff->SetBinError(i, 0.0);
                maxAbsPct = std::max(maxAbsPct, std::abs(pct));
            }

            // Print and write the numbers of this response.
            for (FILE *out : streams)
            {
                fprintf(out, "\nIncoherent %s, %s response (b = %.6f)\n", rapidity ? "pair rapidity" : "pair pT", labels[m], slopes[m]);
                fprintf(out, "truth bin              generated     selected   efficiency            hResponseNorm, reco bins 1..%d\n", nReco);
                for (int j = 1; j <= nTruth; ++j)
                {
                    fprintf(out, "%d [%6.3f, %6.3f]  %11.2f  %11.3f   %.6f +- %.6f  ", j, truthEdges[j - 1], truthEdges[j], hGen[m][proj]->GetBinContent(j),
                            hSelectedTruth->GetBinContent(j), hEfficiency->GetBinContent(j), hEfficiency->GetBinError(j));
                    for (int i = 1; i <= nReco; ++i) fprintf(out, " %.6f", hRespNorm->GetBinContent(i, j));
                    fprintf(out, "\n");
                }
                fprintf(out, "reco bin               selected (truth in acceptance)   all selected   feed-in fraction\n");
                for (int i = 1; i <= nReco; ++i)
                    fprintf(out, "%d [%6.3f, %6.3f]  %11.3f                      %11.3f    %.5f\n", i, recoEdges[i - 1], recoEdges[i], hRec[m][proj]->GetBinContent(i),
                            hRecoAll[m][proj]->GetBinContent(i), hFeedIn[m][proj]->GetBinContent(i) / hRecoAll[m][proj]->GetBinContent(i));
                fprintf(out, "closure, largest |folded - direct| / direct: %.3g %%\n", maxAbsPct);
            }

            // Save the weighted counts, normalized matrices and their covariances.
            dirs[m][proj]->cd();
            hFolded->Write();
            hPctDiff->Write();
            hGen[m][proj]->Write();
            hRec[m][proj]->Write();
            hResponse[m][proj]->Write();
            hRespNorm->Write();
            hMig->Write();
            hSelectedTruth->Write();
            hEfficiency->Write();
            hMiss[m][proj]->Write();
            hFeedIn[m][proj]->Write();
            hRecoAll[m][proj]->Write();
            fullCov.Write();
            migrationCov.Write();

            // Plot response & migration matrices. Each panel has its own color scale.
            TCanvas canvas(Form("cMat_%d_%d", m, proj), "Incoherent " + observable, 1280, 560);
            canvas.Divide(2, 1);
            gStyle->SetPaintTextFormat(".3f");
            canvas.cd(1)->SetRightMargin(0.16);
            hRespNorm->SetMarkerSize(1.2);
            hRespNorm->Draw("COLZ TEXT");
            canvas.cd(2)->SetRightMargin(0.16);
            hMig->SetMarkerSize(1.2);
            hMig->Draw("COLZ TEXT");
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");

            // Diagonal of the migration matrix: reco bin b against truth bin b + 1 (one outer bin below).
            for (FILE *out : streams)
            {
                fprintf(out, "Incoherent %s (%s b=%.2f): diagonal migration =", rapidity ? "pair rapidity" : "pair pT", labels[m], slopes[m]);
                for (int b = 1; b <= nReco; ++b) fprintf(out, " %.3f", hMig->GetBinContent(b, b + 1));
                fprintf(out, "\n");
            }
        }
    }
    fclose(summary);
    output.Close();
}
