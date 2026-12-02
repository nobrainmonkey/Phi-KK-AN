// Run from results/incoherent/:
//     root -l -b -q 'step16_mc_efficiency.C("nominal")'                  with the pT weight and the PID weight (nominal)
//     root -l -b -q 'step16_mc_efficiency.C("nominal", false)'           MC flat in pT, for comparison
//     root -l -b -q 'step16_mc_efficiency.C("nominal", true, false)'     without the PID weight, for comparison
//
// STEP 16. MC efficiency of the incoherent selection, bin by bin, in pair pT and pair rapidity:
//
//     rc / mc (bin) = selected MC pairs in the bin of RECONSTRUCTED pT (or y)
//                     ---------------------------------------------------------
//                     generated MC pairs in the bin of GENERATED pT (or y)
//
// It contains the efficiency of the whole selection (acceptance, tracking, vertex, N_prim == 2,
// BBC veto of the zero-bias event, track hits, mass window, kaon PID) and the net migration
// between bins. A data yield is divided by it directly (step 19). It does NOT contain the
// vertex-window efficiency (step 7) or the data/MC factor of the N_prim cut (step 9).
//
// Weight of a generated phi:
//     event weight        w_run_zdc(run, R) * w_vz(true vz)                           (step 11)
//     pT weight           pT * exp(-b pT^2), pT = GENERATED pair pT. The MC is generated flat in
//                         pair pT; b is fitted to the incoherent phi data              (step 15)
//     rapidity weight     1: the MC is generated flat in pair rapidity, which is the nominal shape
// The same weight is used for the generated and for the selected pairs.
//
// PID efficiency: the embedding dE/dx is not trusted, so the PID cuts are not applied to the MC
// tracks. Every SELECTED pair is weighted with
//     pid_p = probability that the pair passes chi2_KK <= cutChi2KKMax and chi2_pipi >= cutChi2PiPiMin,
// from TOF-identified kaons in data at the two reconstructed kaon momenta (steps 12 and 13).
// The generated pairs do not get it, so rc / mc contains the PID efficiency. The selected
// histograms without pid_p are kept (rc_*_no_pid), and eff_pid_* = with / without is the PID
// efficiency alone.
//
// Denominator: generated |vz - cutVzCentre| <= cutVzHalfWidth. The fraction of the luminous region
// inside that window is the separate factor eps_Vz (step 7).
//
// Reads
//   minitreeFile                                                 tree mc (step 1)
//   output/<variation>/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz (step 11)
//   output/<variation>/pid_mc_weight/pid_friend.root             tree pid, branch pid_p (step 13)
//   output/<variation>/pt_shape/pt_shape.root                    best_b (step 15)
// Writes, in output/<variation>/mc_efficiency/   (file names end in _flat_pt without the pT weight,
//                                                 in _no_pid without the PID weight)
//   mc_efficiency.root   TH1D eff_pt, eff_y (rc / mc), TH2D eff_pt_y; the numerators rc_pt, rc_y, rc_pt_y,
//                        the denominators mc_pt, mc_y, mc_pt_y; eff_pid_pt, eff_pid_y, eff_pid_pt_y
//   mc_efficiency.pdf    the two 1-D efficiencies and the PID efficiency alone
//   mc_efficiency.txt    the numbers
#include "TFile.h"
#include "TF1.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include "cuts.h"
#include "inputs.h"

void step16_mc_efficiency(TString variation = "nominal", bool applyPtWeight = true, bool applyPid = true)
{
    setCuts(variation);
    TString outDir = outputDir(variation, "mc_efficiency");
    TString tag = "";
    if (!applyPtWeight) tag += "_flat_pt";
    if (!applyPid) tag += "_no_pid";

    // Enable weighted error propagation (Sumw2) automatically for all histograms
    TH1::SetDefaultSumw2(kTRUE);

    // The MC hit count includes the vertex: data nhits >= N is getNhitsFit() >= N + 1.
    const int nHitsFitMin = cutNHitsMin + 1;
    // The MC is generated flat in pair pT between 0 and this value.
    const double generatedPtMax = 1.0; // GeV/c

    // ---------------------------------------------------------------------------------
    // Event weights (step 11)
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open("output/" + variation + "/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");

    // ---------------------------------------------------------------------------------
    // Generated pT shape (step 15): pT * exp(-b pT^2)
    // ---------------------------------------------------------------------------------
    TFile *shapeFile = TFile::Open("output/" + variation + "/pt_shape/pt_shape.root");
    double ptShapeB = ((TParameter<double> *)shapeFile->Get("best_b"))->GetVal(); // slope b [(GeV/c)^-2]
    if (ptShapeChoice == -1) ptShapeB = ((TParameter<double> *)shapeFile->Get("b_low"))->GetVal();  // cuts.h: lower bound of the slope
    if (ptShapeChoice == 1) ptShapeB = ((TParameter<double> *)shapeFile->Get("b_high"))->GetVal();  // cuts.h: upper bound of the slope

    // ptShapeMean: the average of the shape over the generated range. It comes from the formula
    // only: the formula is evaluated at 2000 evenly spaced pT values and averaged. The pT weight is
    // divided by it, which brings the weights close to 1, so that the sums of weights are still
    // numbers of generated phi. It is one constant for all events and cancels in every efficiency.
    double ptShapeMean = 0;
    for (int step = 0; step < 2000; step++)
    {
        double pt = generatedPtMax * (step + 0.5) / 2000;
        ptShapeMean += pt * std::exp(-ptShapeB * pt * pt) / 2000;
    }

    // ---------------------------------------------------------------------------------
    // Minitree
    // ---------------------------------------------------------------------------------
    TFile *file = TFile::Open(minitreeFile);
    TTree *tree = (TTree *)file->Get("mc");
    // PID pass probability of every reconstructed pair: a friend tree, same entries, same order
    if (applyPid) tree->AddFriend("pid", "output/" + variation + "/pid_mc_weight/pid_friend.root");

    Int_t run;                                      // zero-bias run, -999 if not in the good-run data
    Float_t zdcRate;                                // ZDC coincidence rate of the zero-bias event [Hz]
    Float_t mcVz, mcPt, mcY;                        // generated
    Int_t bbcEast, bbcWest;                         // BBC veto bits
    Int_t nPrimVertices, nStoredVertices, nPrimSum; // event multiplicity
    Int_t rcBoth, rcSameVertex, kpVtxNPrim;         // reconstructed pair and its vertex
    Int_t kpNHitsFit, kmNHitsFit;                   // reconstructed kaons
    Float_t kpVx, kpVy, kpVz;                       // reconstructed vertex [cm]
    Float_t rcMass, rcPt, rcY;                      // reconstructed pair
    Float_t pidP = 1;                               // PID pass probability; stays 1 if applyPid is false

    tree->SetBranchStatus("*", 0); // read only the branches used below
    tree->SetBranchStatus("run", 1);
    tree->SetBranchStatus("zdc_rate", 1);
    tree->SetBranchStatus("mc_vz", 1);
    tree->SetBranchStatus("mc_pt", 1);
    tree->SetBranchStatus("mc_y", 1);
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

    tree->SetBranchAddress("run", &run);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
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
        tree->SetBranchAddress("pid_p", &pidP); // plain branch name
    }

    // ---------------------------------------------------------------------------------
    // Histograms, in the analysis bins of cuts.h
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    // generated pairs, binned in GENERATED pT and y: the denominators
    TH1D *mcPtHist = new TH1D("mc_pt", "generated;pair p_{T} [GeV/c];weighted pairs", nPtBins, ptEdges);
    TH1D *mcYHist = new TH1D("mc_y", "generated;pair y;weighted pairs", nYBins, yEdges);
    TH2D *mcPtYHist = new TH2D("mc_pt_y", "generated;pair p_{T} [GeV/c];pair y", nPtBins, ptEdges, nYBins, yEdges);
    // selected pairs, binned in RECONSTRUCTED pT and y: the numerators
    TH1D *rcPtHist = new TH1D("rc_pt", "selected;reconstructed pair p_{T} [GeV/c];weighted pairs", nPtBins, ptEdges);
    TH1D *rcYHist = new TH1D("rc_y", "selected;reconstructed pair y;weighted pairs", nYBins, yEdges);
    // Rapidity shape of the generated phi (yShapeChoice in cuts.h). Nominal: flat, a = 0. Variation: the even
    // function 1 + a y^2 (the two beams are the same) fitted to dsigma/dy of the NOMINAL run of this folder.
    double yShapeA = 0;
    if (yShapeChoice == 1)
    {
        TFile *nominalFile = TFile::Open("output/nominal/cross_section/cross_section.root");
        TH1D *nominalDy = (TH1D *)nominalFile->Get("dsigma_dy_sideband_binbybin");
        TF1 even("even", "[0]*(1+[1]*x*x)", -cutPairYMax, cutPairYMax);
        even.SetParameters(nominalDy->GetBinContent(1), 0);
        nominalDy->Fit(&even, "QN0I"); // I: the bins are wide, compare with the bin integral
        yShapeA = even.GetParameter(1);
        printf("rapidity shape 1 + a y^2 from dsigma/dy of the nominal run: a = %.3f +- %.3f\n", yShapeA, even.GetParError(1));
        nominalFile->Close();
        gROOT->cd();
    }

    // Reconstructed mass of the pairs passing every cut except the mass window, over the range of the mass fit,
    // in 0.5 MeV/c^2 bins: the signal shape of the simulation (used as a template by the variation "signal_template").
    TH1D *rcMassHist = new TH1D("rc_mass", "selected, before the mass window;reconstructed M_{KK} [GeV/c^{2}];weighted pairs", 425, fitMassMin, fitMassMin + 425 * 0.0005);
    TH2D *rcPtYHist = new TH2D("rc_pt_y", "selected;reconstructed pair p_{T} [GeV/c];reconstructed pair y", nPtBins, ptEdges, nYBins, yEdges);
    // the same selected pairs WITHOUT pid_p, to get the PID efficiency alone
    TH1D *rcPtNoPidHist = new TH1D("rc_pt_no_pid", "selected, no PID weight;reconstructed pair p_{T} [GeV/c];weighted pairs", nPtBins, ptEdges);
    TH1D *rcYNoPidHist = new TH1D("rc_y_no_pid", "selected, no PID weight;reconstructed pair y;weighted pairs", nYBins, yEdges);
    TH2D *rcPtYNoPidHist = new TH2D("rc_pt_y_no_pid", "selected, no PID weight;reconstructed pair p_{T} [GeV/c];reconstructed pair y", nPtBins, ptEdges, nYBins, yEdges);

    double sumGenerated = 0;     // weighted generated pairs inside the vertex window
    double sumSelected = 0;      // weighted selected pairs, with pid_p
    double sumSelectedNoPid = 0; // weighted selected pairs, without pid_p

    // ---------------------------------------------------------------------------------
    // Loop over the generated phi
    // ---------------------------------------------------------------------------------
    Long64_t nEntries = tree->GetEntries();
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);

        // -----------------------------------------------------------------------------
        // Weight of this generated phi: event weight times the pT weight times the rapidity weight
        // -----------------------------------------------------------------------------
        double wRunZdc = 0; // stays 0 if the zero-bias run is not in the good-run data
        if (run != -999) wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        double wVz = vzWeight->Interpolate(mcVz);
        double w = wRunZdc * wVz;
        if (w == 0) continue;

        // The MC is flat in pT, real phi are not: ptWeight is how common this generated pT is
        // in reality. Dividing by ptShapeMean only brings the weights close to 1.
        double ptWeight = 1;
        if (applyPtWeight) ptWeight = mcPt * std::exp(-ptShapeB * mcPt * mcPt) / ptShapeMean;
        // flat in rapidity as generated (nominal), or 1 + a y^2 (yShapeChoice in cuts.h); never below 0.05
        double yWeight = std::max(0.05, 1 + yShapeA * mcY * mcY);
        double weight = w * ptWeight * yWeight;

        // -----------------------------------------------------------------------------
        // Generated pair: efficiency denominator
        // -----------------------------------------------------------------------------
        bool inDenominator = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth; // generated inside the vertex window
        if (inDenominator)
        {
            sumGenerated += weight;

            // A 1-D histogram in one variable only counts pairs generated inside the measured
            // range of the other variable, as the selected pairs are.
            bool mcInY = std::abs(mcY) < cutPairYMax; // generated inside the measured rapidity range
            bool mcInPt = mcPt > cutPairPtMin && mcPt < cutPairPtMax; // generated inside the measured pT range
            if (mcInY) mcPtHist->Fill(mcPt, weight);
            if (mcInPt) mcYHist->Fill(mcY, weight);
            mcPtYHist->Fill(mcPt, mcY, weight); // outside the measured ranges: under/overflow
        }

        // -----------------------------------------------------------------------------
        // Reconstructed pair: the data cuts
        // -----------------------------------------------------------------------------
        bool passBoth = rcBoth == 1;                                            // both kaons have a reco track
        bool passSameVertex = rcSameVertex == 1;                                // on one vertex
        bool passVertexMult = kpVtxNPrim == 2;                                  // that vertex has 2 primary tracks
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;     // exactly 2 primary tracks in the event
        bool passBbc = passBbcVeto(bbcEast != 0, bbcWest != 0);       // BBC veto of the zero-bias event (cutBbcVeto in cuts.h)
        if (!cutRequireNPrim2) passNPrim = true;                                // switched off in cuts.h
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin; // track quality
        bool passVz = std::abs(kpVz - cutVzCentre) <= cutVzHalfWidth;           // reconstructed vertex z
        bool passVr = std::hypot(kpVx, kpVy) <= cutVrMax;                       // reconstructed vertex r
        bool passY = std::abs(rcY) < cutPairYMax;                               // pair rapidity
        bool passMass = rcMass > cutMassWindowLow && rcMass < cutMassWindowHigh; // phi mass window
        bool passPt = rcPt > cutPairPtMin && rcPt < cutPairPtMax;               // incoherent pair pT

        if (!passBoth) continue; // nothing reconstructed: the rc_ values are -999
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        if (passY && passPt) rcMassHist->Fill(rcMass, weight * pidP); // before the mass window
        if (!passY || !passMass || !passPt) continue;

        // Selected pairs: the weight times the PID pass probability. Only this side gets pid_p.
        double weightRc = weight * pidP;
        sumSelected += weightRc;
        sumSelectedNoPid += weight;
        rcPtHist->Fill(rcPt, weightRc);
        rcYHist->Fill(rcY, weightRc);
        rcPtYHist->Fill(rcPt, rcY, weightRc);
        rcPtNoPidHist->Fill(rcPt, weight);
        rcYNoPidHist->Fill(rcY, weight);
        rcPtYNoPidHist->Fill(rcPt, rcY, weight);
    }

    // ---------------------------------------------------------------------------------
    // rc / mc: the bin-by-bin correction factor
    // ---------------------------------------------------------------------------------
    TH1D *effPtHist = (TH1D *)rcPtHist->Clone("eff_pt");
    effPtHist->SetTitle("rc / mc;pair p_{T} [GeV/c];rc / mc");
    effPtHist->Divide(rcPtHist, mcPtHist, 1, 1, "B");
    TH1D *effYHist = (TH1D *)rcYHist->Clone("eff_y");
    effYHist->SetTitle("rc / mc;pair y;rc / mc");
    effYHist->Divide(rcYHist, mcYHist, 1, 1, "B");
    TH2D *effPtYHist = (TH2D *)rcPtYHist->Clone("eff_pt_y");
    effPtYHist->SetTitle("rc / mc;pair p_{T} [GeV/c];pair y");
    effPtYHist->Divide(rcPtYHist, mcPtYHist, 1, 1, "B");

    // PID efficiency alone: selected with pid_p / selected without (1 if applyPid is false)
    TH1D *effPidPtHist = (TH1D *)rcPtHist->Clone("eff_pid_pt");
    effPidPtHist->SetTitle("PID efficiency;reconstructed pair p_{T} [GeV/c];#varepsilon_{PID}");
    effPidPtHist->Divide(rcPtHist, rcPtNoPidHist, 1, 1, "B");
    TH1D *effPidYHist = (TH1D *)rcYHist->Clone("eff_pid_y");
    effPidYHist->SetTitle("PID efficiency;reconstructed pair y;#varepsilon_{PID}");
    effPidYHist->Divide(rcYHist, rcYNoPidHist, 1, 1, "B");
    TH2D *effPidPtYHist = (TH2D *)rcPtYHist->Clone("eff_pid_pt_y");
    effPidPtYHist->SetTitle("PID efficiency;reconstructed pair p_{T} [GeV/c];reconstructed pair y");
    effPidPtYHist->Divide(rcPtYHist, rcPtYNoPidHist, 1, 1, "B");

    // ---------------------------------------------------------------------------------
    // Print and write the numbers
    // ---------------------------------------------------------------------------------
    FILE *summary = fopen(outDir + "mc_efficiency" + tag + ".txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# MC efficiency, %s, variation %s\n", sampleName, variation.Data());
        if (applyPtWeight) fprintf(out, "pT weight with b = %.4f (GeV/c)^-2\n", ptShapeB);
        else fprintf(out, "no pT weight (MC flat in pair pT)\n");
        if (applyPid) fprintf(out, "PID weight pid_p on the selected pairs; PID efficiency alone = %.4f\n", sumSelected / sumSelectedNoPid);
        else fprintf(out, "no PID weight\n");
        fprintf(out, "sums of weights: generated inside the vertex window %.1f, selected %.1f, selected / generated %.5f\n", sumGenerated,
                sumSelected, sumSelected / sumGenerated);
        fprintf(out, "\npair pT [GeV/c]     rc / mc                   PID efficiency alone\n");
        for (int b = 1; b <= nPtBins; b++)
            fprintf(out, "%.3f - %.3f       %.6f +- %.6f      %.4f\n", ptEdges[b - 1], ptEdges[b], effPtHist->GetBinContent(b), effPtHist->GetBinError(b),
                    effPidPtHist->GetBinContent(b));
        fprintf(out, "\npair y              rc / mc                   PID efficiency alone\n");
        for (int b = 1; b <= nYBins; b++)
            fprintf(out, "%5.2f to %5.2f      %.6f +- %.6f      %.4f\n", yEdges[b - 1], yEdges[b], effYHist->GetBinContent(b), effYHist->GetBinError(b),
                    effPidYHist->GetBinContent(b));
        fprintf(out, "\n2-D, rows = pair y, columns = pair pT:   rc / mc\n");
        for (int iy = 1; iy <= nYBins; iy++)
        {
            fprintf(out, "%5.2f to %5.2f   ", yEdges[iy - 1], yEdges[iy]);
            for (int ix = 1; ix <= nPtBins; ix++) fprintf(out, "%.6f  ", effPtYHist->GetBinContent(ix, iy));
            fprintf(out, "\n");
        }
    }
    fclose(summary);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile(outDir + "mc_efficiency" + tag + ".root", "RECREATE");
    effPtHist->Write();
    effYHist->Write();
    effPtYHist->Write();
    rcPtHist->Write();
    rcMassHist->Write();
    {
        // Signal outside the mass window but inside the fit range, relative to the signal in the window. In the
        // sideband yield S = W_win - R W_out these pairs are subtracted with weight R; the efficiency does not do that.
        double inWindow = rcMassHist->Integral(rcMassHist->FindBin(cutMassWindowLow + 1e-6), rcMassHist->FindBin(cutMassWindowHigh - 1e-6));
        double total = rcMassHist->Integral(1, rcMassHist->FindBin(fitMassMax - 1e-6));
        TParameter<double>("signal_tail_over_window", (total - inWindow) / inWindow).Write();
        printf("reconstructed mass: signal outside the window but inside the fit range / signal in the window = %.4f\n", (total - inWindow) / inWindow);
    }
    rcYHist->Write();
    rcPtYHist->Write();
    mcPtHist->Write();
    mcYHist->Write();
    mcPtYHist->Write();
    rcPtNoPidHist->Write();
    rcYNoPidHist->Write();
    rcPtYNoPidHist->Write();
    effPidPtHist->Write();
    effPidYHist->Write();
    effPidPtYHist->Write();
    outFile->Close();

    // ---------------------------------------------------------------------------------
    // Plot: the two 1-D efficiencies (top) and the PID efficiency alone (bottom)
    // ---------------------------------------------------------------------------------
    gStyle->SetOptStat(0);
    TCanvas *canvas = new TCanvas("canvas", "", 1300, 1000);
    canvas->Divide(2, 2);
    TH1D *effList[2] = {effPtHist, effYHist};
    TH1D *effPidList[2] = {effPidPtHist, effPidYHist};
    for (int pad = 0; pad < 2; pad++)
    {
        // bottom row: PID efficiency alone
        canvas->cd(pad + 3);
        gPad->SetLeftMargin(0.13);
        gPad->SetTopMargin(0.10);
        effPidList[pad]->SetTitle("");
        effPidList[pad]->SetMarkerStyle(20);
        effPidList[pad]->SetMarkerColor(kRed + 1);
        effPidList[pad]->SetLineColor(kRed + 1);
        effPidList[pad]->SetMinimum(0.9);
        effPidList[pad]->SetMaximum(1.02);
        effPidList[pad]->GetYaxis()->SetTitleOffset(1.6);
        effPidList[pad]->Draw("E1");
        TLatex pidText;
        pidText.SetNDC();
        pidText.SetTextSize(0.035);
        pidText.DrawLatex(0.13, 0.93, Form("PID efficiency alone: #chi^{2}_{KK} #leq %g, #chi^{2}_{#pi#pi} #geq %g, from TOF kaons in data", cutChi2KKMax, cutChi2PiPiMin));

        // top row: rc / mc
        canvas->cd(pad + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetTopMargin(0.10);
        effList[pad]->SetTitle("");
        effList[pad]->SetMarkerStyle(20);
        effList[pad]->SetMarkerColor(kBlue + 1);
        effList[pad]->SetLineColor(kBlue + 1);
        effList[pad]->SetMinimum(0);
        effList[pad]->SetMaximum(1.5 * effList[pad]->GetMaximum());
        effList[pad]->GetYaxis()->SetTitleOffset(1.6);
        effList[pad]->Draw("E1");
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.035);
        text.DrawLatex(0.13, 0.93, Form("%s MC, %s: selected (reco bin) / generated (true bin)", sampleName, variation.Data()));
        text.DrawLatex(0.17, 0.84, applyPtWeight ? Form("p_{T} weight: b = %.2f (GeV/c)^{-2}", ptShapeB) : "no p_{T} weight");
        text.DrawLatex(0.17, 0.79, pad == 0 ? Form("|y| < %g", cutPairYMax) : Form("%g < p_{T} < %g GeV/c", cutPairPtMin, cutPairPtMax));
    }
    canvas->Print(outDir + "mc_efficiency" + tag + ".pdf");
}
