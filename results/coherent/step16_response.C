// Run from results/coherent/:   root -l -b -q 'step16_response.C("nominal")'
//
// STEP 16. Response matrices of the coherent selection, in pair pT and in pair rapidity: the input
// of the unfolding (step 17), the alternative to the bin-by-bin correction of step 14.
// (Copy of mc_analysis/step1_coherent/folding/folding.C.)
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
//     pair pT:   generated |vz - cutVzCentre| <= cutVzHalfWidth and generated |y| < cutPairYMax
//     pair y:    generated |vz - cutVzCentre| <= cutVzHalfWidth and generated pT <= cutPairPtMax
// Selected pairs generated outside it are the "feed-in" (hFeedIn, in reco bins); hRecoAll is all
// selected pairs. Step 17 scales the data by hRec / hRecoAll before unfolding.
//
// Truth bins = the analysis bins of cuts.h plus outer bins, so that pairs generated outside the
// measured range but reconstructed inside it are part of the response:
//     pair pT:   ptEdges, and one more bin from cutPairPtMax to the end of the generated range (0.15 GeV/c)
//     pair y:    yEdges, and one bin of 0.05 on each side (everything generated outside goes there)
//
// Weight of a generated phi, as in step 14:
//     event weight w_run_zdc(run, R) * w_vz(true vz)  (step 11), times the pT weight
//     pT * exp(-b pT^2) * [1 - c exp(-pT^2 / (2 s^2))] / (its mean over the generated range), pT = GENERATED pair pT.
// Two generated shapes:
//     nominal ("rho"): b, c, s of the coherent rho (step 12). Stored at the top of the file.
//     alternative ("phi"): the same c, s with b = best_b of the scan against the phi data (step 13).
//                      Stored in the folder phi_response. Only used as a cross-check of the prior.
//
// MC statistical covariance of the normalized cells of one truth bin j (hResponseNormCov(i, k, j)):
// the cells of one truth bin share the denominator, and each cell is part of it.
//
// Reads
//   minitreeFile                                                 tree mc (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz (step 11)
//   output/<variation>/pt_shape_rho/pt_shape_rho.root            rho_b, rho_c, rho_s (step 12)
//   output/<variation>/pt_shape_check/pt_shape_check.root        best_b (step 13)
// Writes, in output/<variation>/response/
//   response.root   pair pT at the top, pair y in the folder rapidity/; the alternative shape in
//                   phi_response/ and phi_response/rapidity/. In each:
//                       hPtGen (hYGen)   generated pairs inside the truth acceptance, truth bins
//                       hPtRec (hYRec)   selected pairs generated inside the truth acceptance, reco bins
//                       hResponse        raw weighted counts (x = reco bin, y = truth bin)
//                       hResponseNorm, hMigration, hResponseNormCov, hMigrationCov
//                       hSelectedTruth, hEfficiency, hMiss, hFeedIn, hRecoAll
//                       hFolded, hPctDiff (closure: hResponseNorm * hGen against hRec)
//                       slopeA, shapeC, shapeS (TParameter<double>): b, c, s of the generated shape
//   response.pdf/.png, response_y.*, response_phi.*, response_phi_y.*   hResponseNorm and hMigration
//   response_closure.pdf/.png (and _y, _phi, _phi_y)                    the closure
//   response.txt    the matrices, the efficiencies and the feed-in fractions
#include "TFile.h"
#include "TDirectory.h"
#include "TParameter.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TString.h"
#include "TROOT.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "cuts.h"
#include "inputs.h"

void step16_response(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "response");

    // The MC hit count includes the vertex: data nhits >= N is getNhitsFit() >= N + 1.
    const int nHitsFitMin = cutNHitsMin + 1;
    // The MC is generated flat in pair pT between 0 and this value.
    const double generatedPtMax = 0.15; // GeV/c
    // Width of the outer truth bin on each side of the measured rapidity range.
    const double yTruthMargin = 0.05;

    // ---------------------------------------------------------------------------------
    // Event weights (step 11)
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open("output/" + variation + "/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");

    // ---------------------------------------------------------------------------------
    // Generated pT shapes: the rho (step 12, nominal) and the best b of the phi data (step 13)
    // ---------------------------------------------------------------------------------
    TFile *shapeFile = TFile::Open("output/" + variation + "/pt_shape_rho/pt_shape_rho.root");
    double rhoB = ((TParameter<double> *)shapeFile->Get("rho_b"))->GetVal(); // slope b [(GeV/c)^-2]
    const double c = ((TParameter<double> *)shapeFile->Get("rho_c"))->GetVal();    // depth c of the dip at very low pT
    const double s = ((TParameter<double> *)shapeFile->Get("rho_s"))->GetVal();    // width s of the dip [GeV/c]
    TFile *checkFile = TFile::Open("output/" + variation + "/pt_shape_check/pt_shape_check.root");
    const double phiB = ((TParameter<double> *)checkFile->Get("best_b"))->GetVal(); // best b of the phi data
    if (ptShapeChoice == 1) rhoB = phiB; // cuts.h: the nominal response is built with the phi slope too

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    // Open the minitree for reading.
    TFile input(minitreeFile, "READ");
    TTree *tree = input.Get<TTree>("mc");

    if (!tree)
    {
        std::printf("Could not open tree mc in %s\n", input.GetName());
        return;
    }

    // Replace the previous outputs for this macro on each run.
    const TString outName = "response";
    TFile output(outDir + outName + ".root", "RECREATE");
    if (output.IsZombie()) return;
    output.cd();

    // Read only the minitree branches used by these two projections.
    tree->SetBranchStatus("*", 0);
    for (const char *branch : {"run", "zdc_rate", "mc_pt", "mc_y", "mc_vz",
                               "rc_pt", "rc_y", "rc_mass", "rc_both", "rc_same_vertex",
                               "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_kp_vtx_nprim", "n_prim_sum",
                               "n_prim_vertices", "n_stored_vertices", "rc_kp_nhits_fit", "rc_km_nhits_fit", "bbc_east",
                               "bbc_west"})
        tree->SetBranchStatus(branch, 1);

    // Generated pair, and the run and ZDC rate of the zero-bias event for the event weight.
    Int_t run;
    Float_t zdcRate, mcPt, mcY, mcVz;
    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_vz", &mcVz);

    // Reconstructed pair, vertex, track quality and BBC bits.
    Float_t rcPt, rcY, rcMass, vx, vy, vz;
    Int_t rcBoth, sameVertex, vertexTracks, primaryTracks, vertices, storedVertices;
    Int_t hitsPlus, hitsMinus, bbcEast, bbcWest;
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

    // ---------------------------------------------------------------------------------
    // Bins. Reco = the analysis bins of cuts.h. Truth = the same plus the outer bins.
    // ---------------------------------------------------------------------------------
    // Both projections use the same selections, event weights and folding calculation.
    const int nPtTruth = nPtBins + 1; // one outer bin above cutPairPtMax
    const int nYTruth = nYBins + 2;   // one outer bin on each side
    double ptTruthEdges[nPtTruth + 1];
    double yTruthEdges[nYTruth + 1];
    const double *ptRecoEdges = ptEdges;
    const double *yRecoEdges = yEdges;
    for (int e = 0; e <= nPtBins; e++) ptTruthEdges[e] = ptEdges[e];
    ptTruthEdges[nPtTruth] = generatedPtMax;
    yTruthEdges[0] = yEdges[0] - yTruthMargin;
    for (int e = 0; e <= nYBins; e++) yTruthEdges[e + 1] = yEdges[e];
    yTruthEdges[nYTruth] = yEdges[nYBins] + yTruthMargin;

    // Summary file; every line is also printed.
    FILE *summary = fopen(outDir + outName + ".txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Response matrices, %s, variation %s\n", sampleName, variation.Data());
        fprintf(out, "generated shape pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))], c = %.6f, s = %.8f GeV/c\n", c, s);
        fprintf(out, "nominal (rho, step 12): b = %.6f (GeV/c)^-2;  alternative (phi, step 13): b = %.6f (GeV/c)^-2\n", rhoB, phiB);
    }

    // Build each response with its fitted pT slope. Keep the original rho keys at the file root.
    for (int model = 0; model < 2; ++model) {
        const bool phiResponse = model == 1;
        const double slopeA = phiResponse ? phiB : rhoB;
        const char *responseLabel = phiResponse ? "phi" : "rho";
        TDirectory *group = phiResponse ? output.mkdir("phi_response") : &output;
        // Normalize the chosen generated pT shape over the flat generated range, as in step 14.
        double meanShape = 0;
        for (int k = 0; k < 1500; ++k)
        {
            double pt = generatedPtMax * (k + 0.5) / 1500;
            meanShape += pt * std::exp(-slopeA * pt * pt) * (1 - c * std::exp(-pt * pt / (2 * s * s))) / 1500;
        }

        for (int projection = 0; projection < 2; ++projection) {
            const bool rapidity = projection == 1;
            const int nTruth = rapidity ? nYTruth : nPtTruth, nReco = rapidity ? nYBins : nPtBins;
            const double *truthEdges = rapidity ? yTruthEdges : ptTruthEdges;
            const double *recoEdges = rapidity ? yRecoEdges : ptRecoEdges;
            const TString recoAxis = rapidity ? "Reconstructed pair rapidity" : "Reconstructed pair p_{T} (GeV/c)";
            const TString truthAxis = rapidity ? "Generated pair rapidity" : "Generated pair p_{T} (GeV/c)";
            const TString observable = rapidity ? "pair rapidity" : "pair p_{T}";
            TDirectory *dir = rapidity ? group->mkdir("rapidity") : group;
            dir->cd();
            TParameter<double>("slopeA",slopeA).Write();
            TParameter<double>("shapeC",c).Write();
            TParameter<double>("shapeS",s).Write();
            const TString plotName = outDir + outName + (phiResponse ? "_phi" : "") + (rapidity ? "_y" : "");
            for (FILE *out : streams)
                fprintf(out, "\nCoherent %s, %s response (b = %.6f)\n", rapidity ? "pair rapidity" : "pair pT", responseLabel, slopeA);

            // Keep the sum of squared event weights in each bin before any fills.
            TH1D *hGen = new TH1D(rapidity ? "hYGen" : "hPtGen", "Generated;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            TH1D *hRec = new TH1D(rapidity ? "hYRec" : "hPtRec", "Reconstructed;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            TH2D *hResponse = new TH2D("hResponse", "Response;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
            // Missed pairs are counted in truth bins. Feed-in is counted in reconstructed bins.
            TH1D hMiss("hMiss", "Generated in acceptance, missed;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
            TH1D hFeedIn("hFeedIn", "Selected from outside truth acceptance;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            TH1D hRecoAll("hRecoAll", "All selected pairs;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
            hMiss.Sumw2();
            hFeedIn.Sumw2();
            hRecoAll.Sumw2();
            hGen->Sumw2();
            hRec->Sumw2();
            hResponse->Sumw2();

            // Loop over the coherent sample. Both fill points use the same weight.
            const Long64_t entries = tree->GetEntries();
            for (Long64_t entry = 0; entry < entries; ++entry)
            {
                tree->GetEntry(entry);

                // Event weight (step 11), looked up as in step 14.
                double wRunZdc = 0; // stays 0 if the zero-bias run is not in the good-run data
                if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
                double wVz = vzWeight->Interpolate(mcVz);
                double eventWeight = wRunZdc * wVz;
                if (eventWeight == 0) continue;

                // pT weight of the generated shape.
                double pt = mcPt;
                double shape = pt * std::exp(-slopeA * pt * pt) * (1 - c * std::exp(-pt * pt / (2 * s * s)));
                double weight = eventWeight * shape / meanShape;

                // Define the truth acceptance separately for each measured spectrum.
                bool insideTruth = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth;
                double truthValue = mcPt;
                double recoValue = rcPt;
                if (rapidity) {
                    insideTruth = insideTruth && mcPt <= cutPairPtMax;
                    truthValue = std::clamp(double(mcY), yTruthEdges[0], std::nextafter(yTruthEdges[nTruth], 0.));
                    recoValue = rcY;
                } else {
                    insideTruth = insideTruth && std::abs(mcY) < cutPairYMax;
                    if (mcPt == float(generatedPtMax)) truthValue = std::nextafter(ptTruthEdges[nTruth], 0.);
                }

                // Apply the cuts of cuts.h to the reconstructed pair, as in step 14.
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
                bool passPt = rcPt <= cutPairPtMax;                                     // coherent pair pT
                bool goodVertex = passBoth && passSameVertex && passVertexMult && passNPrim && passVz && passVr;
                bool selected = goodVertex && passBbc && passHits && passY && passPt && passMass;

                // Keep selected feed-in separate from the response for in-acceptance truth.
                if (selected) hRecoAll.Fill(recoValue, weight);
                if (!insideTruth) {
                    if (selected) hFeedIn.Fill(recoValue, weight);
                    continue;
                }

                // Every truth pair is either missed or contributes to one response cell.
                hGen->Fill(truthValue, weight);
                if (!selected) {
                    hMiss.Fill(truthValue, weight);
                    continue;
                }
                hRec->Fill(recoValue, weight);
                hResponse->Fill(recoValue, truthValue, weight);
            }

            // Full response divides by all generated pairs. Migration divides by selected pairs
            // reconstructed inside the measured range. Each denominator is for one truth bin j.
            TH2D *hResponseNorm = (TH2D *)hResponse->Clone("hResponseNorm");
            TH2D *hMigration = (TH2D *)hResponse->Clone("hMigration");
            hResponseNorm->SetTitle(Form("Response including efficiency (%s slope)", responseLabel));
            hMigration->SetTitle(Form("Migration among selected pairs (%s slope)", responseLabel));
            hResponseNorm->Reset();
            hMigration->Reset();
            TH1D *hSelectedTruth = hResponse->ProjectionY("hSelectedTruth", 1, nReco, "e");
            TH1D *hEfficiency = (TH1D *)hGen->Clone("hEfficiency");
            hEfficiency->SetTitle("Selection efficiency;" + truthAxis + ";Efficiency");
            hEfficiency->Divide(hSelectedTruth, hGen, 1, 1, "B");

            // Axes i and k are reconstructed bins. Axis j is the common generated bin.
            TString covTitle = "MC statistical covariance;" + recoAxis + " i;" + recoAxis + " k;" + truthAxis;
            TH3D fullCov("hResponseNormCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
            TH3D migrationCov("hMigrationCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
            for (int j = 1; j <= nTruth; ++j) {
                double generated = hGen->GetBinContent(j);
                double selected = hSelectedTruth->GetBinContent(j);
                double genVar = std::pow(hGen->GetBinError(j), 2);
                double selVar = std::pow(hSelectedTruth->GetBinError(j), 2);
                if (generated <= 0 || selected <= 0) {
                    std::printf("Empty generated or selected truth bin %d in %s\n", j, dir->GetPath());
                    if (generated <= 0) continue;
                }

                // Divide the same raw cell by all generated pairs or by selected pairs.
                for (int i = 1; i <= nReco; ++i) {
                    double cell = hResponse->GetBinContent(i,j);
                    hResponseNorm->SetBinContent(i,j,cell/generated);
                    if (selected > 0) hMigration->SetBinContent(i,j,cell/selected);
                }

                // Both denominators contain the cell. Propagate their shared counting errors.
                for (int i = 1; i <= nReco; ++i) {
                    double vi = std::pow(hResponse->GetBinError(i,j), 2);
                    double ri = hResponseNorm->GetBinContent(i,j);
                    double mi = hMigration->GetBinContent(i,j);
                    for (int k = 1; k <= nReco; ++k) {
                        double vk = std::pow(hResponse->GetBinError(k,j), 2);
                        double diagonal = (i == k) ? vi : 0.;
                        double rk = hResponseNorm->GetBinContent(k,j);
                        double covR = (diagonal - rk*vi - ri*vk + ri*rk*genVar)/(generated*generated);
                        fullCov.SetBinContent(i,k,j,covR);
                        if (selected > 0) {
                            double mk = hMigration->GetBinContent(k,j);
                            double covM = (diagonal - mk*vi - mi*vk + mi*mk*selVar)/(selected*selected);
                            migrationCov.SetBinContent(i,k,j,covM);
                        }
                    }
                    hResponseNorm->SetBinError(i,j,std::sqrt(std::max(0.,fullCov.GetBinContent(i,i,j))));
                    hMigration->SetBinError(i,j,std::sqrt(std::max(0.,migrationCov.GetBinContent(i,i,j))));
                }
            }
            // Verify folding: hResponseNorm * hGen should reproduce hRec bin contents.
            TH1D *hFolded = (TH1D *)hRec->Clone("hFolded");
            hFolded->Reset("ICESM");
            for (int i = 1; i <= nReco; ++i)
            {
                double val = 0.0;
                for (int j = 1; j <= nTruth; ++j)
                {
                    double P_ij = hResponseNorm->GetBinContent(i, j);
                    double G_j = hGen->GetBinContent(j);
                    val += P_ij * G_j;
                }
                hFolded->SetBinContent(i, val);
                // Folding the same events recovers their direct weighted count and its error.
                hFolded->SetBinError(i, hRec->GetBinError(i));
            }
            // Build percent difference histogram: 100 * (Folded - hRec) / hRec.
            TH1D *hPctDiff = (TH1D *)hRec->Clone("hPctDiff");
            hPctDiff->Reset("ICESM");
            double maxAbsPct = 0.0;
            for (int i = 1; i <= nReco; ++i)
            {
                double rec  = hRec->GetBinContent(i);
                double fold = hFolded->GetBinContent(i);
                double pct  = (rec != 0.0) ? 100.0 * (fold - rec) / rec : 0.0;
                hPctDiff->SetBinContent(i, pct);
                hPctDiff->SetBinError(i, 0.0);
                maxAbsPct = std::max(maxAbsPct, std::abs(pct));
            }

            // Print and write the numbers of this response.
            for (FILE *out : streams)
            {
                fprintf(out, "truth bin              generated     selected   efficiency            hResponseNorm, reco bins 1..%d\n", nReco);
                for (int j = 1; j <= nTruth; ++j)
                {
                    fprintf(out, "%d [%6.3f, %6.3f]  %11.2f  %11.3f   %.6f +- %.6f  ", j, truthEdges[j - 1], truthEdges[j], hGen->GetBinContent(j),
                            hSelectedTruth->GetBinContent(j), hEfficiency->GetBinContent(j), hEfficiency->GetBinError(j));
                    for (int i = 1; i <= nReco; ++i) fprintf(out, " %.6f", hResponseNorm->GetBinContent(i, j));
                    fprintf(out, "\n");
                }
                fprintf(out, "reco bin               selected (truth in acceptance)   all selected   feed-in fraction\n");
                for (int i = 1; i <= nReco; ++i)
                    fprintf(out, "%d [%6.3f, %6.3f]  %11.3f                      %11.3f    %.5f\n", i, recoEdges[i - 1], recoEdges[i], hRec->GetBinContent(i),
                            hRecoAll.GetBinContent(i), hFeedIn.GetBinContent(i) / hRecoAll.GetBinContent(i));
                fprintf(out, "closure, largest |folded - direct| / direct: %.3g %%\n", maxAbsPct);
            }

            // Two-pad comparison plot: spectra on top, percent difference on bottom.
            TCanvas cComp("foldingClosure", "Folding closure check", 750, 650);
            TPad *pTop = new TPad("pTop", "", 0.0, 0.30, 1.0, 1.0);
            pTop->SetTopMargin(0.08);
            pTop->SetBottomMargin(0.02);
            pTop->SetLeftMargin(0.14);
            pTop->SetRightMargin(0.05);
            pTop->Draw();
            pTop->cd();

            hRec->SetStats(false);
            hRec->SetTitle("Coherent " + observable + " closure (" + responseLabel + " slope);;Weighted pairs");
            hRec->SetLineColor(kBlack);
            hRec->SetMarkerColor(kBlack);
            hRec->SetMarkerStyle(20);
            hRec->SetLineWidth(2);
            hRec->GetXaxis()->SetLabelSize(0);
            hRec->GetYaxis()->SetTitleSize(0.05);
            hRec->GetYaxis()->SetLabelSize(0.045);
            hRec->GetYaxis()->SetRangeUser(0.0, 1.25 * std::max(hRec->GetMaximum(), hFolded->GetMaximum()));
            hRec->Draw("E1");

            hFolded->SetLineColor(kRed + 1);
            hFolded->SetMarkerColor(kRed + 1);
            hFolded->SetMarkerStyle(24);
            hFolded->SetMarkerSize(1.2);
            hFolded->SetLineWidth(2);
            hFolded->SetLineStyle(2);
            hFolded->Draw("E1 SAME");

            TLegend leg(0.58, 0.72, 0.92, 0.88);
            leg.SetBorderSize(0);
            leg.SetFillStyle(0);
            leg.AddEntry(hRec, "Direct MC", "lep");
            leg.AddEntry(hFolded, "Folded MC", "lep");
            leg.Draw();

            cComp.cd();
            TPad *pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, 0.30);
            pBot->SetTopMargin(0.03);
            pBot->SetBottomMargin(0.32);
            pBot->SetLeftMargin(0.14);
            pBot->SetRightMargin(0.05);
            pBot->SetGridy(true);
            pBot->Draw();
            pBot->cd();

            double yLim = std::max(1.0, 1.3 * maxAbsPct);
            hPctDiff->SetStats(false);
            hPctDiff->SetTitle(";" + recoAxis + ";(Fold - Rec) / Rec (%)");
            hPctDiff->SetMarkerColor(kRed + 1);
            hPctDiff->SetMarkerStyle(20);
            hPctDiff->GetYaxis()->SetRangeUser(-yLim, yLim);
            hPctDiff->GetYaxis()->SetNdivisions(505);
            hPctDiff->GetYaxis()->CenterTitle(true);
            hPctDiff->GetYaxis()->SetTitleSize(0.10);
            hPctDiff->GetYaxis()->SetTitleOffset(0.60);
            hPctDiff->GetYaxis()->SetLabelSize(0.10);
            hPctDiff->GetXaxis()->SetTitleSize(0.12);
            hPctDiff->GetXaxis()->SetLabelSize(0.11);
            hPctDiff->Draw("P");

            TLine zeroLine(recoEdges[0], 0.0, recoEdges[nReco], 0.0);
            zeroLine.SetLineStyle(2);
            zeroLine.SetLineColor(kGray + 2);
            zeroLine.Draw("SAME");

            cComp.Print(plotName + "_closure.pdf");
            cComp.Print(plotName + "_closure.png");

            // Save the weighted counts, normalized matrices and their covariances.
            dir->cd();
            hFolded->Write();
            hPctDiff->Write();
            hGen->Write();
            hRec->Write();
            hResponse->Write();
            hResponseNorm->Write();
            hMigration->Write();
            hSelectedTruth->Write();
            hEfficiency->Write();
            hMiss.Write();
            hFeedIn.Write();
            hRecoAll.Write();
            fullCov.Write();
            migrationCov.Write();

            // Plot the cell probabilities. Each panel has its own color scale.
            TCanvas canvas("foldingMatrices", "Coherent pair pT", 1200, 520);
            canvas.Divide(2, 1);
            gStyle->SetPaintTextFormat(".3g");
            canvas.cd(1)->SetRightMargin(0.16);
            hResponseNorm->SetStats(false);
            hResponseNorm->Draw("COLZ TEXT");
            canvas.cd(2)->SetRightMargin(0.16);
            hMigration->SetStats(false);
            hMigration->Draw("COLZ TEXT");
            canvas.Print(plotName + ".pdf");
            canvas.Print(plotName + ".png");

        }
    }
    fclose(summary);
}
