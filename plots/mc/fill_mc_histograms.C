// Run from plots/mc/:
//     root -l -b -q 'fill_mc_histograms.C("coherent")'
//     root -l -b -q 'fill_mc_histograms.C("incoherent")'
//
// FILLS the histograms of the Monte Carlo figures of the analysis note that the results chain does
// not save. One loop over the MC minitree of the sample and one over its data skim. The drawing
// macros of this folder (draw_*.C) read the output; nothing is drawn here.
//
// The cuts and weights are those of the NOMINAL run of results/<sample>/ (cuts.h; steps 11, 12, 14
// for coherent; steps 11, 13, 15, 16 for incoherent). They are written out again below because the
// two cuts.h cannot be included in one macro. As a check the macro prints its sum of selected
// weights against the sum of rc_pt of the chain: the ratio must be 1.
//
// Weight of a generated phi (as in the MC efficiency step):
//     event weight   w_run_zdc(run, R) * w_vz(generated vz)                                   (step 11)
//     pT weight      coherent:   pT exp(-b pT^2) [1 - c exp(-pT^2 / (2 s^2))], b, c, s from rho (step 12)
//                    incoherent: pT exp(-b pT^2), b fitted to the phi data                     (step 15)
//                    divided by its mean over the generated range, pT = generated pair pT
//     PID weight     incoherent only, on the selected pairs: pid_p of the friend tree         (step 13)
//
// Reads (all read-only)
//   ../../results/<sample>/output/mc_minitree/minitree.root                         tree mc
//   ../../results/<sample>/output/nominal/mc_event_weights/mc_event_weights.root    w_run_zdc, w_vz
//   ../../results/<sample>/output/nominal/vz_efficiency/vz_efficiency.root          lum_* (luminous region)
//   ../../results/coherent/output/nominal/pt_shape_rho/pt_shape_rho.root            rho_b, rho_c, rho_s
//   ../../results/incoherent/output/nominal/pt_shape/pt_shape.root                  best_b
//   ../../results/incoherent/output/nominal/pid_mc_weight/pid_friend.root           tree pid, pid_p
//   ../../results/<sample>/output/nominal/mc_efficiency/mc_efficiency.root          rc_pt (for the check)
//   ../../results/<sample>/output/nominal/data_skim/skim.root                       trees uls, zdc_rate_table
// Writes
//   mc_histograms_<sample>.root    see the comments at the histogram definitions
//   mc_histograms_<sample>.txt     effective sample sizes, closure numbers, the MC cut flow, resolutions
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TMath.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <map>

// Gaussian normalized to unit area
double unitGaussian(double z, double mean, double sigma)
{
    double u = (z - mean) / sigma;
    return std::exp(-0.5 * u * u) / (sigma * std::sqrt(2 * TMath::Pi()));
}

void fill_mc_histograms(TString sample = "coherent")
{
    TH1::SetDefaultSumw2(kTRUE);
    bool isCoherent = sample == "coherent";
    TString chain = "../../results/" + sample + "/output/";

    // ---------------------------------------------------------------------------------
    // Nominal cuts of results/<sample>/cuts.h
    // ---------------------------------------------------------------------------------
    const double cutVzCentre = -5, cutVzHalfWidth = 45; // cm
    const double cutVrMax = 5;                          // cm
    const int nHitsFitMin = 20 + 1;                     // the MC hit count includes the vertex
    const double cutPairYMax = 0.5;
    const double cutPairPtMin = isCoherent ? -1 : 0.3; // GeV/c (coherent: pT <= max; incoherent: min < pT < max)
    const double cutPairPtMax = isCoherent ? 0.1 : 0.9;
    const double cutMassWindowLow = 1.00, cutMassWindowHigh = 1.04; // GeV/c^2
    const int cutBbcVeto = isCoherent ? 1 : 2;                      // 1 either side, 2 both sides
    const double generatedPtMax = isCoherent ? 0.15 : 1.0;          // the MC is flat in pair pT up to here
    const double genMean = -5.45, genSigmaNarrow = 18.6, genSigmaWide = 40; // generated vertex [cm]

    // ---------------------------------------------------------------------------------
    // Weights of the chain
    // ---------------------------------------------------------------------------------
    TFile *weightFile = TFile::Open(chain + "nominal/mc_event_weights/mc_event_weights.root");
    TH2D *runZdcWeight = (TH2D *)weightFile->Get("w_run_zdc");
    TH1D *vzWeight = (TH1D *)weightFile->Get("w_vz");
    double fNarrow = ((TParameter<double> *)weightFile->Get("f_narrow"))->GetVal();

    TFile *vzFile = TFile::Open(chain + "nominal/vz_efficiency/vz_efficiency.root");
    double lumMu1 = ((TParameter<double> *)vzFile->Get("lum_mu1"))->GetVal();
    double lumSigma1 = ((TParameter<double> *)vzFile->Get("lum_sigma1"))->GetVal();
    double lumMu2 = ((TParameter<double> *)vzFile->Get("lum_mu2"))->GetVal();
    double lumSigma2 = ((TParameter<double> *)vzFile->Get("lum_sigma2"))->GetVal();
    double lumW2 = ((TParameter<double> *)vzFile->Get("lum_w2"))->GetVal();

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
    // mean of the pT shape over the generated range (the weight is divided by it)
    double ptShapeMean = 0;
    for (int step = 0; step < 2000; step++)
    {
        double pt = generatedPtMax * (step + 0.5) / 2000;
        ptShapeMean += pt * std::exp(-ptShapeB * pt * pt) * (1 - ptShapeC * std::exp(-pt * pt / (2 * ptShapeS * ptShapeS))) / 2000;
    }
    printf("%s: pT shape b = %.3f, c = %.4f, s = %.4f GeV/c\n", sample.Data(), ptShapeB, ptShapeC, ptShapeS);

    // ---------------------------------------------------------------------------------
    // Data: the scaler table of all good-run zdcmb events (target of w_run_zdc)
    // ---------------------------------------------------------------------------------
    TFile *dataFile = TFile::Open(chain + "nominal/data_skim/skim.root");
    TTree *table = (TTree *)dataFile->Get("zdc_rate_table");
    Int_t tableRun = 0, tableFill = 0;
    Double_t tableRate = 0;
    ULong64_t tableEvents = 0;
    table->SetBranchAddress("run_number", &tableRun);
    table->SetBranchAddress("fill_number", &tableFill);
    table->SetBranchAddress("zdc_coincidence_rate", &tableRate);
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
    // Histograms
    // ---------------------------------------------------------------------------------
    gROOT->cd();
    const int nRateBins = 54;
    const double rateMin = 1300, rateMax = 6700; // Hz, the 100 Hz bins of the weight

    // 1. closure of w_run_zdc: all good-run data events, and all MC events without [0] and with [1] the weight
    TH1D *dataRate = new TH1D("data_rate", ";ZDC coincidence rate [Hz];fraction of events", nRateBins, rateMin, rateMax);
    TH1D *dataFill = new TH1D("data_fill", ";fill;fraction of events", nFills, 0, nFills);
    TH1D *dataRun = new TH1D("data_run", ";run;fraction of events", nRuns, 0, nRuns);
    TH1D *mcRate[2], *mcFill[2], *mcRun[2];
    for (int k = 0; k < 2; k++)
    {
        mcRate[k] = new TH1D(Form("mc_rate_%d", k), ";ZDC coincidence rate [Hz];fraction of events", nRateBins, rateMin, rateMax);
        mcFill[k] = new TH1D(Form("mc_fill_%d", k), ";fill;fraction of events", nFills, 0, nFills);
        mcRun[k] = new TH1D(Form("mc_run_%d", k), ";run;fraction of events", nRuns, 0, nRuns);
    }
    // the weight map with one column per run (the chain stores one bin per run NUMBER, mostly empty)
    TH2D *weightMap = new TH2D("weight_map", ";run;ZDC coincidence rate [Hz]", nRuns, 0, nRuns, nRateBins, rateMin, rateMax);
    TH1D *fillOfRunIndex = new TH1D("fill_of_run_index", ";run index;fill number", nRuns, 0, nRuns);
    TH1D *runOfRunIndex = new TH1D("run_of_run_index", ";run index;run number", nRuns, 0, nRuns);

    // 2. closure of w_vz: generated vz of all MC events, without and with w_vz, and the luminous region
    TH1D *genVz[2];
    genVz[0] = new TH1D("gen_vz_0", ";generated V_{z} [cm];normalized / cm", 200, -100, 100);
    genVz[1] = new TH1D("gen_vz_1", ";generated V_{z} [cm];normalized / cm", 200, -100, 100);
    TH1D *lumVz = new TH1D("lum_vz", ";V_{z} [cm];normalized / cm", 200, -100, 100);
    TH1D *genVzNarrow = new TH1D("gen_vz_narrow", ";generated V_{z} [cm];events / cm", 200, -100, 100); // files with sigma = 18.6 cm
    TH1D *genVzWide = new TH1D("gen_vz_wide", ";generated V_{z} [cm];events / cm", 200, -100, 100);     // files with sigma = 40 cm

    // 3. generated pair pT and y inside the vertex window (and |y| < 0.5 for pT, the pT range for y): event weight [0], event x pT weight [1]
    TH1D *genPt[2], *genY[2];
    for (int k = 0; k < 2; k++)
    {
        genPt[k] = new TH1D(Form("gen_pt_%d", k), ";generated pair p_{T} [GeV/c];weighted pairs", 100, 0, generatedPtMax);
        genY[k] = new TH1D(Form("gen_y_%d", k), ";generated pair y;weighted pairs", 44, -0.55, 0.55);
    }

    // 4. mass: generated mass of all generated pairs and of the selected pairs; reconstructed mass and the shift
    const double massLow = 0.985, massHigh = 1.065;
    TH1D *genMassAll = new TH1D("gen_mass_all", ";M_{KK} [GeV/c^{2}];normalized", 160, massLow, massHigh);
    TH1D *genMassSelected = new TH1D("gen_mass_selected", ";M_{KK} [GeV/c^{2}];normalized", 160, massLow, massHigh);
    TH1D *rcMassSelected = new TH1D("rc_mass_selected", ";M_{KK} [GeV/c^{2}];normalized", 160, massLow, massHigh); // before the mass window
    TH1D *massShift = new TH1D("mass_shift", ";reconstructed #minus generated M_{KK} [MeV/c^{2}];normalized", 120, -30, 30);

    // 5. selected pairs (all cuts, mass window): kaons, rates, vertex, resolution
    TH1D *mcNHitsFit = new TH1D("mc_nhits_fit", ";N_{fit};kaons", 30, 15.5, 75.5);
    TH1D *mcNHitsDedx = new TH1D("mc_nhits_dedx", ";dE/dx hits;kaons", 38, 0.5, 76.5);
    TH1D *mcKaonPt = new TH1D("mc_kaon_pt", ";kaon p_{T} [GeV/c];kaons", isCoherent ? 20 : 30, isCoherent ? 0.05 : 0, isCoherent ? 0.25 : 0.9);
    TH1D *mcKaonEta = new TH1D("mc_kaon_eta", ";kaon #eta;kaons", 20, -1.5, 1.5);
    TH1D *mcSelRate = new TH1D("mc_sel_rate", ";ZDC coincidence rate [kHz];pairs", 10, 1.2, 5.2);
    TH1D *mcSelEast = new TH1D("mc_sel_east", ";ZDC East rate [kHz];pairs", 12, 28, 52);
    TH1D *mcSelWest = new TH1D("mc_sel_west", ";ZDC West rate [kHz];pairs", 9, 28, 46);
    TH1D *mcSelVz = new TH1D("mc_sel_vz", ";reconstructed V_{z} [cm];pairs", 18, -50, 40);
    TH1D *mcSelPt = new TH1D("mc_sel_pt", ";reconstructed pair p_{T} [GeV/c];pairs", isCoherent ? 10 : 12, isCoherent ? 0 : 0.3, isCoherent ? 0.1 : 0.9);
    TH1D *mcSelY = new TH1D("mc_sel_y", ";reconstructed pair y;pairs", 10, -0.5, 0.5);
    TH1D *resolutionPt = new TH1D("resolution_pt", ";reconstructed #minus generated pair p_{T} [MeV/c];normalized", 100, isCoherent ? -40 : -60, isCoherent ? 40 : 60);
    TH1D *resolutionY = new TH1D("resolution_y", ";reconstructed #minus generated pair y;normalized", 100, isCoherent ? -0.1 : -0.03, isCoherent ? 0.1 : 0.03);
    TH2D *ptRcVsGen = new TH2D("pt_rc_vs_gen", ";generated pair p_{T} [GeV/c];reconstructed pair p_{T} [GeV/c]", 60, isCoherent ? 0 : 0.2, isCoherent ? 0.15 : 1.0, 60,
                               isCoherent ? 0 : 0.2, isCoherent ? 0.15 : 1.0);
    // efficiency against generated pT and y in fine bins (generated quantity on both sides: no migration)
    TH1D *finePtGenerated = new TH1D("fine_pt_generated", ";generated pair p_{T} [GeV/c];weighted pairs", isCoherent ? 30 : 40, 0, generatedPtMax);
    TH1D *finePtSelected = new TH1D("fine_pt_selected", ";generated pair p_{T} [GeV/c];weighted pairs", isCoherent ? 30 : 40, 0, generatedPtMax);
    TH1D *fineYGenerated = new TH1D("fine_y_generated", ";generated pair y;weighted pairs", 22, -0.55, 0.55);
    TH1D *fineYSelected = new TH1D("fine_y_selected", ";generated pair y;weighted pairs", 22, -0.55, 0.55);
    TH1D *fineVzGenerated = new TH1D("fine_vz_generated", ";generated V_{z} [cm];weighted pairs", 18, -50, 40);
    TH1D *fineVzSelected = new TH1D("fine_vz_selected", ";generated V_{z} [cm];weighted pairs", 18, -50, 40);
    TH1D *fineRateGenerated = new TH1D("fine_rate_generated", ";ZDC coincidence rate [kHz];weighted pairs", 12, 1.2, 6.0);
    TH1D *fineRateSelected = new TH1D("fine_rate_selected", ";ZDC coincidence rate [kHz];weighted pairs", 12, 1.2, 6.0);

    // 6. MC cut flow: weighted pairs generated in the fiducial region that survive each cut, in the order of the chain
    const int nCutSteps = 11;
    const char *cutName[nCutSteps] = {"generated", "both kaons reconstructed", "on one vertex", "vertex has 2 primaries", "N_{prim} = 2 in the event", "BBC veto",
                                      "N_{hits} #geq 20", "vertex window", "V_{r} #leq 5 cm", "pair y, p_{T}", "mass window"};
    TH1D *cutFlow = new TH1D("mc_cutflow", ";;weighted pairs", nCutSteps + 1, 0, nCutSteps + 1); // last bin: PID weight (incoherent)
    for (int k = 0; k < nCutSteps; k++) cutFlow->GetXaxis()->SetBinLabel(k + 1, cutName[k]);
    cutFlow->GetXaxis()->SetBinLabel(nCutSteps + 1, "kaon PID");

    // ---------------------------------------------------------------------------------
    // Data loop 1: the scaler table
    // ---------------------------------------------------------------------------------
    for (Long64_t row = 0; row < table->GetEntries(); row++)
    {
        table->GetEntry(row);
        dataRate->Fill(tableRate, tableEvents);
        dataFill->Fill(fillIndex[tableFill], tableEvents);
        dataRun->Fill(runIndex[tableRun], tableEvents);
    }
    for (std::map<int, int>::iterator it = runIndex.begin(); it != runIndex.end(); ++it)
    {
        int run = it->first, index = it->second;
        fillOfRunIndex->SetBinContent(index + 1, fillOfRun[run]);
        runOfRunIndex->SetBinContent(index + 1, run);
        for (int iy = 1; iy <= nRateBins; iy++)
        {
            double rate = weightMap->GetYaxis()->GetBinCenter(iy);
            weightMap->SetBinContent(index + 1, iy, runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, rate)));
        }
    }

    // ---------------------------------------------------------------------------------
    // MC minitree
    // ---------------------------------------------------------------------------------
    TFile *mcFile = TFile::Open(chain + "mc_minitree/minitree.root");
    TTree *tree = (TTree *)mcFile->Get("mc");
    if (!isCoherent) tree->AddFriend("pid", chain + "nominal/pid_mc_weight/pid_friend.root");

    Int_t run, bbcEast, bbcWest, nPrimVertices, nStoredVertices, nPrimSum, rcBoth, rcSameVertex, kpVtxNPrim;
    Int_t kpNHitsFit, kmNHitsFit, kpNHitsDedx, kmNHitsDedx;
    Float_t zdcRate, zdcEast, zdcWest, sigmaVz, mcVz, mcPt, mcY, mcMass;
    Float_t kpPt, kmPt, kpEta, kmEta, kpVx, kpVy, kpVz, rcMass, rcPt, rcY;
    Float_t pidP = 1;
    tree->SetBranchStatus("*", 0);
    const char *branches[31] = {"run", "bbc_east", "bbc_west", "n_prim_vertices", "n_stored_vertices", "n_prim_sum", "rc_both", "rc_same_vertex", "rc_kp_vtx_nprim",
                                "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_nhits_dedx", "rc_km_nhits_dedx", "zdc_rate", "zdc_east_rate", "zdc_west_rate", "sigma_vz",
                                "mc_vz", "mc_pt", "mc_y", "mc_mass", "rc_kp_pt", "rc_km_pt", "rc_kp_eta", "rc_km_eta", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_mass",
                                "rc_pt", "rc_y"};
    for (int k = 0; k < 31; k++) tree->SetBranchStatus(branches[k], 1);
    tree->SetBranchAddress("run", &run);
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
    tree->SetBranchAddress("rc_kp_nhits_dedx", &kpNHitsDedx);
    tree->SetBranchAddress("rc_km_nhits_dedx", &kmNHitsDedx);
    tree->SetBranchAddress("zdc_rate", &zdcRate);
    tree->SetBranchAddress("zdc_east_rate", &zdcEast);
    tree->SetBranchAddress("zdc_west_rate", &zdcWest);
    tree->SetBranchAddress("sigma_vz", &sigmaVz);
    tree->SetBranchAddress("mc_vz", &mcVz);
    tree->SetBranchAddress("mc_pt", &mcPt);
    tree->SetBranchAddress("mc_y", &mcY);
    tree->SetBranchAddress("mc_mass", &mcMass);
    tree->SetBranchAddress("rc_kp_pt", &kpPt);
    tree->SetBranchAddress("rc_km_pt", &kmPt);
    tree->SetBranchAddress("rc_kp_eta", &kpEta);
    tree->SetBranchAddress("rc_km_eta", &kmEta);
    tree->SetBranchAddress("rc_kp_vx", &kpVx);
    tree->SetBranchAddress("rc_kp_vy", &kpVy);
    tree->SetBranchAddress("rc_kp_vz", &kpVz);
    tree->SetBranchAddress("rc_mass", &rcMass);
    tree->SetBranchAddress("rc_pt", &rcPt);
    tree->SetBranchAddress("rc_y", &rcY);
    if (!isCoherent)
    {
        tree->SetBranchStatus("pid_p", 1);
        tree->SetBranchAddress("pid_p", &pidP);
    }

    double sumW = 0, sumW2 = 0;                          // w_run_zdc, all events
    double sumWWindow = 0, sumW2Window = 0, nWindow = 0; // w_vz, events generated inside the vertex window
    double sumSelected = 0, sumSelected2 = 0, nSelected = 0;
    double sumFull = 0, sumFull2 = 0, nFull = 0; // full weight, events generated inside the vertex window
    Long64_t nEntries = tree->GetEntries(), nWithoutRun = 0;
    for (Long64_t i = 0; i < nEntries; i++)
    {
        tree->GetEntry(i);
        if (i % 5000000 == 0) printf("  %lld / %lld\n", i, nEntries);

        // ----- event weights and their closure -----
        double wVz = vzWeight->Interpolate(mcVz);
        genVz[0]->Fill(mcVz);
        genVz[1]->Fill(mcVz, wVz);
        if (std::abs(sigmaVz - genSigmaNarrow) < 0.1) genVzNarrow->Fill(mcVz);
        else genVzWide->Fill(mcVz);
        bool inWindow = std::abs(mcVz - cutVzCentre) <= cutVzHalfWidth;
        if (inWindow)
        {
            nWindow++;
            sumWWindow += wVz;
            sumW2Window += wVz * wVz;
        }
        if (run == -999)
        {
            nWithoutRun++;
            continue; // weight 0
        }
        double wRunZdc = runZdcWeight->GetBinContent(runZdcWeight->FindBin(run, zdcRate));
        sumW += wRunZdc;
        sumW2 += wRunZdc * wRunZdc;
        int iFill = fillIndex[fillOfRun[run]], iRun = runIndex[run];
        mcRate[0]->Fill(zdcRate);
        mcFill[0]->Fill(iFill);
        mcRun[0]->Fill(iRun);
        mcRate[1]->Fill(zdcRate, wRunZdc);
        mcFill[1]->Fill(iFill, wRunZdc);
        mcRun[1]->Fill(iRun, wRunZdc);

        double w = wRunZdc * wVz;
        if (w == 0) continue;
        double ptWeight = mcPt * std::exp(-ptShapeB * mcPt * mcPt) * (1 - ptShapeC * std::exp(-mcPt * mcPt / (2 * ptShapeS * ptShapeS))) / ptShapeMean;
        double weight = w * ptWeight;

        // ----- generated pairs -----
        bool mcInY = std::abs(mcY) < cutPairYMax;
        bool mcInPt = isCoherent ? mcPt <= cutPairPtMax : (mcPt > cutPairPtMin && mcPt < cutPairPtMax);
        bool fiducial = inWindow && mcInY && mcInPt;
        if (inWindow)
        {
            nFull++;
            sumFull += weight;
            sumFull2 += weight * weight;
            if (mcInY)
            {
                genPt[0]->Fill(mcPt, w);
                genPt[1]->Fill(mcPt, weight);
                finePtGenerated->Fill(mcPt, weight);
            }
            if (mcInPt)
            {
                genY[0]->Fill(mcY, w);
                genY[1]->Fill(mcY, weight);
                fineYGenerated->Fill(mcY, weight);
            }
            if (fiducial)
            {
                genMassAll->Fill(mcMass, weight);
                fineVzGenerated->Fill(mcVz, weight);
                fineRateGenerated->Fill(zdcRate / 1000, weight);
            }
        }

        // ----- the data cuts on the reconstructed pair, in the order of the chain -----
        bool passBoth = rcBoth == 1;
        bool passSameVertex = rcSameVertex == 1;
        bool passVertexMult = kpVtxNPrim == 2;
        bool passNPrim = nPrimSum == 2 && nPrimVertices == nStoredVertices;
        bool east = bbcEast != 0, west = bbcWest != 0;
        bool passBbc = cutBbcVeto == 1 ? (!east && !west) : !(east && west);
        bool passHits = kpNHitsFit >= nHitsFitMin && kmNHitsFit >= nHitsFitMin;
        bool passVz = std::abs(kpVz - cutVzCentre) <= cutVzHalfWidth;
        bool passVr = std::hypot(kpVx, kpVy) <= cutVrMax;
        bool passY = std::abs(rcY) < cutPairYMax;
        bool passPt = isCoherent ? rcPt <= cutPairPtMax : (rcPt > cutPairPtMin && rcPt < cutPairPtMax);
        bool passMass = rcMass > cutMassWindowLow && rcMass < cutMassWindowHigh;

        // cut flow of the pairs generated in the fiducial region
        if (fiducial)
        {
            bool pass[nCutSteps] = {true, passBoth, passSameVertex, passVertexMult, passNPrim, passBbc, passHits, passVz, passVr, passY && passPt, passMass};
            for (int k = 0; k < nCutSteps; k++)
            {
                if (!pass[k]) break;
                cutFlow->Fill(k + 0.5, weight);
                if (k == nCutSteps - 1) cutFlow->Fill(nCutSteps + 0.5, weight * pidP);
            }
        }

        if (!passBoth) continue;
        if (!passSameVertex || !passVertexMult || !passNPrim || !passBbc) continue;
        if (!passHits || !passVz || !passVr) continue;
        double weightRc = weight * pidP; // selected pairs carry the PID pass probability (1 for coherent)
        if (passY && passPt)
        {
            rcMassSelected->Fill(rcMass, weightRc);
            if (passMass) massShift->Fill(1000 * (rcMass - mcMass), weightRc);
        }
        if (!passY || !passMass || !passPt) continue;

        nSelected++;
        sumSelected += weightRc;
        sumSelected2 += weightRc * weightRc;
        genMassSelected->Fill(mcMass, weightRc);
        mcNHitsFit->Fill(kpNHitsFit, weightRc);
        mcNHitsFit->Fill(kmNHitsFit, weightRc);
        mcNHitsDedx->Fill(kpNHitsDedx, weightRc);
        mcNHitsDedx->Fill(kmNHitsDedx, weightRc);
        mcKaonPt->Fill(kpPt, weightRc);
        mcKaonPt->Fill(kmPt, weightRc);
        mcKaonEta->Fill(kpEta, weightRc);
        mcKaonEta->Fill(kmEta, weightRc);
        mcSelRate->Fill(zdcRate / 1000, weightRc);
        mcSelEast->Fill(zdcEast / 1000, weightRc);
        mcSelWest->Fill(zdcWest / 1000, weightRc);
        mcSelVz->Fill(kpVz, weightRc);
        mcSelPt->Fill(rcPt, weightRc);
        mcSelY->Fill(rcY, weightRc);
        resolutionPt->Fill(1000 * (rcPt - mcPt), weightRc);
        resolutionY->Fill(rcY - mcY, weightRc);
        ptRcVsGen->Fill(mcPt, rcPt, weightRc);
        if (inWindow && mcInY) finePtSelected->Fill(mcPt, weightRc);
        if (inWindow && mcInPt) fineYSelected->Fill(mcY, weightRc);
        if (fiducial)
        {
            fineVzSelected->Fill(mcVz, weightRc);
            fineRateSelected->Fill(zdcRate / 1000, weightRc);
        }
    }

    // luminous region in the bins of gen_vz (bin centres)
    for (int b = 1; b <= lumVz->GetNbinsX(); b++)
    {
        double z = lumVz->GetBinCenter(b);
        lumVz->SetBinContent(b, (1 - lumW2) * unitGaussian(z, lumMu1, lumSigma1) + lumW2 * unitGaussian(z, lumMu2, lumSigma2));
        lumVz->SetBinError(b, 0);
    }

    // ---------------------------------------------------------------------------------
    // Data loop 2: the selected unlike-sign pairs inside the mass window, with their pileup weight
    // ---------------------------------------------------------------------------------
    gROOT->cd(); // the data histograms belong to the same list as the MC ones (written together below)
    TH1D *dataNHitsFit = (TH1D *)mcNHitsFit->Clone("data_nhits_fit");
    TH1D *dataNHitsDedx = (TH1D *)mcNHitsDedx->Clone("data_nhits_dedx");
    TH1D *dataKaonPt = (TH1D *)mcKaonPt->Clone("data_kaon_pt");
    TH1D *dataKaonEta = (TH1D *)mcKaonEta->Clone("data_kaon_eta");
    TH1D *dataSelRate = (TH1D *)mcSelRate->Clone("data_sel_rate");
    TH1D *dataSelEast = (TH1D *)mcSelEast->Clone("data_sel_east");
    TH1D *dataSelWest = (TH1D *)mcSelWest->Clone("data_sel_west");
    TH1D *dataSelVz = (TH1D *)mcSelVz->Clone("data_sel_vz");
    TH1D *dataHists[8] = {dataNHitsFit, dataNHitsDedx, dataKaonPt, dataKaonEta, dataSelRate, dataSelEast, dataSelWest, dataSelVz};
    for (int k = 0; k < 8; k++) dataHists[k]->Reset();
    TH1D *dataMass = new TH1D("data_mass", ";M_{KK} [GeV/c^{2}];weighted pairs", isCoherent ? 16 : 40, massLow, massHigh);

    TTree *uls = (TTree *)dataFile->Get("uls");
    Double_t dMass, dW, dVz, dPt1, dPt2, dEta1, dEta2, dRate, dEast, dWest;
    Int_t dInWindow, dFit1, dFit2, dDedx1, dDedx2;
    uls->SetBranchAddress("mass", &dMass);
    uls->SetBranchAddress("w", &dW);
    uls->SetBranchAddress("vz", &dVz);
    uls->SetBranchAddress("in_window", &dInWindow);
    uls->SetBranchAddress("kaon1_pt", &dPt1);
    uls->SetBranchAddress("kaon2_pt", &dPt2);
    uls->SetBranchAddress("kaon1_eta", &dEta1);
    uls->SetBranchAddress("kaon2_eta", &dEta2);
    uls->SetBranchAddress("kaon1_nhits_fit", &dFit1);
    uls->SetBranchAddress("kaon2_nhits_fit", &dFit2);
    uls->SetBranchAddress("kaon1_nhits_dedx", &dDedx1);
    uls->SetBranchAddress("kaon2_nhits_dedx", &dDedx2);
    uls->SetBranchAddress("zdc_rate", &dRate);
    uls->SetBranchAddress("zdc_east_rate", &dEast);
    uls->SetBranchAddress("zdc_west_rate", &dWest);
    double dataWindowSum = 0;
    for (Long64_t i = 0; i < uls->GetEntries(); i++)
    {
        uls->GetEntry(i);
        dataMass->Fill(dMass, dW);
        if (!dInWindow) continue;
        dataWindowSum += dW;
        dataNHitsFit->Fill(dFit1, dW);
        dataNHitsFit->Fill(dFit2, dW);
        dataNHitsDedx->Fill(dDedx1, dW);
        dataNHitsDedx->Fill(dDedx2, dW);
        dataKaonPt->Fill(dPt1, dW);
        dataKaonPt->Fill(dPt2, dW);
        dataKaonEta->Fill(dEta1, dW);
        dataKaonEta->Fill(dEta2, dW);
        dataSelRate->Fill(dRate / 1000, dW);
        dataSelEast->Fill(dEast / 1000, dW);
        dataSelWest->Fill(dWest / 1000, dW);
        dataSelVz->Fill(dVz, dW);
    }

    // ---------------------------------------------------------------------------------
    // Numbers
    // ---------------------------------------------------------------------------------
    FILE *out = fopen("mc_histograms_" + sample + ".txt", "w");
    fprintf(out, "# MC histograms for the note, %s, nominal cuts and weights of results/%s/\n", sample.Data(), sample.Data());
    fprintf(out, "MC events %lld, not in the good-run data (w = 0): %lld (%.2f%%)\n", nEntries, nWithoutRun, 100.0 * nWithoutRun / nEntries);
    fprintf(out, "f_narrow (events generated with sigma_z = 18.6 cm) = %.4f\n", fNarrow);
    fprintf(out, "w_run_zdc: n_eff / N = %.3f\n", sumW * sumW / (nEntries * sumW2));
    fprintf(out, "w_vz, generated inside the vertex window: n_eff / N = %.3f\n", sumWWindow * sumWWindow / (nWindow * sumW2Window));
    fprintf(out, "full weight (event x pT), generated inside the vertex window: n_eff / N = %.3f\n", sumFull * sumFull / (nFull * sumFull2));
    fprintf(out, "selected pairs: %.0f MC events, sum of weights %.1f, n_eff = %.0f\n", nSelected, sumSelected, sumSelected * sumSelected / sumSelected2);

    // misplaced fraction (1/2) sum |MC - data| of the normalized distributions, without and with the weight
    TH1D *dataClosure[3] = {dataRate, dataFill, dataRun};
    const char *closureName[3] = {"rate", "fill", "run"};
    for (int v = 0; v < 3; v++) dataClosure[v]->Scale(1.0 / dataClosure[v]->Integral());
    for (int k = 0; k < 2; k++)
    {
        TH1D *mcClosure[3] = {mcRate[k], mcFill[k], mcRun[k]};
        fprintf(out, "%s misplaced against the data:", k == 0 ? "unweighted" : "weighted  ");
        for (int v = 0; v < 3; v++)
        {
            mcClosure[v]->Scale(1.0 / mcClosure[v]->Integral());
            double misplaced = 0;
            for (int b = 1; b <= mcClosure[v]->GetNbinsX(); b++) misplaced += 0.5 * std::abs(mcClosure[v]->GetBinContent(b) - dataClosure[v]->GetBinContent(b));
            fprintf(out, " %s %.2f%%", closureName[v], 100 * misplaced);
        }
        fprintf(out, "\n");
    }
    // closure of w_vz inside the window: largest |weighted MC / luminous region - 1|
    genVz[0]->Scale(1.0 / genVz[0]->Integral(), "width");
    genVz[1]->Scale(1.0 / genVz[1]->Integral(), "width");
    double worst = 0;
    for (int b = 1; b <= genVz[1]->GetNbinsX(); b++)
    {
        double z = genVz[1]->GetBinCenter(b);
        if (z < cutVzCentre - cutVzHalfWidth || z > cutVzCentre + cutVzHalfWidth) continue;
        worst = std::max(worst, std::abs(genVz[1]->GetBinContent(b) / lumVz->GetBinContent(b) - 1));
    }
    fprintf(out, "w_vz closure inside the window: max |weighted MC / luminous region - 1| = %.4f\n", worst);

    // check against the chain
    TFile *effFile = TFile::Open(chain + "nominal/mc_efficiency/mc_efficiency.root");
    double chainSelected = ((TH1D *)effFile->Get("rc_pt"))->Integral();
    fprintf(out, "check: selected sum of weights, this macro / chain rc_pt = %.1f / %.1f = %.5f\n", sumSelected, chainSelected, sumSelected / chainSelected);
    printf("check: selected sum of weights, this macro / chain = %.5f\n", sumSelected / chainSelected);

    fprintf(out, "\nMC cut flow, weighted pairs generated inside the vertex window, |y| < %.1f and the pT range of the sample\n", cutPairYMax);
    fprintf(out, "%-28s %14s %10s %10s\n", "cut", "pairs", "of previous", "of generated");
    for (int k = 0; k <= nCutSteps; k++)
    {
        if (k == nCutSteps && isCoherent) continue;
        double now = cutFlow->GetBinContent(k + 1), before = k == 0 ? now : cutFlow->GetBinContent(k), first = cutFlow->GetBinContent(1);
        fprintf(out, "%-28s %14.1f %10.4f %10.5f\n", cutFlow->GetXaxis()->GetBinLabel(k + 1), now, now / before, now / first);
    }
    fprintf(out, "\nresolution of the selected pairs: pair pT mean %.2f MeV/c, RMS %.2f MeV/c; pair y RMS %.4f\n", resolutionPt->GetMean(), resolutionPt->GetRMS(), resolutionY->GetRMS());
    fprintf(out, "mass: reconstructed - generated mean %.2f MeV/c^2, RMS %.2f MeV/c^2\n", massShift->GetMean(), massShift->GetRMS());
    fprintf(out, "mass of the selected pairs: generated mean %.2f, reconstructed mean %.2f MeV/c^2 (all generated: %.2f)\n", 1000 * genMassSelected->GetMean(), 1000 * rcMassSelected->GetMean(),
            1000 * genMassAll->GetMean());
    fprintf(out, "data: %.1f weighted unlike-sign pairs in the mass window\n", dataWindowSum);
    fprintf(out, "mean N_fit: MC %.2f, data %.2f +- %.2f;  mean dE/dx hits: MC %.2f, data %.2f +- %.2f\n", mcNHitsFit->GetMean(), dataNHitsFit->GetMean(), dataNHitsFit->GetMeanError(),
            mcNHitsDedx->GetMean(), dataNHitsDedx->GetMean(), dataNHitsDedx->GetMeanError());
    fclose(out);

    // ---------------------------------------------------------------------------------
    // Save
    // ---------------------------------------------------------------------------------
    TFile *outFile = new TFile("mc_histograms_" + sample + ".root", "RECREATE");
    gROOT->GetList()->Write();
    TParameter<double>("f_narrow", fNarrow).Write();
    TParameter<double>("pt_shape_b", ptShapeB).Write();
    TParameter<double>("pt_shape_c", ptShapeC).Write();
    TParameter<double>("pt_shape_s", ptShapeS).Write();
    TParameter<double>("neff_run_zdc", sumW * sumW / (nEntries * sumW2)).Write();
    TParameter<double>("neff_vz_window", sumWWindow * sumWWindow / (nWindow * sumW2Window)).Write();
    outFile->Close();
    printf("wrote mc_histograms_%s.root and .txt\n", sample.Data());
}
