// Run from plots/pileup/:   root -l -b -q pileup_figures.C
//
// FIGURES OF THE OUT-OF-TIME PILEUP CORRECTION for the analysis note, in the note style.
// The figures follow the story of the section: the evidence, the two clocks (TOF and ZDC), the
// in-time fraction with every ingredient shown, the topology and the weights of the phi pairs,
// the uncertainty, and the check with the phi candidates.
// Nothing here changes a number of the analysis. Parts B and C repeat the counting of chain
// step 3 (results/<sample>/step03_pileup_weight.C) with the nominal cuts, so that every
// ingredient can be drawn; the macro prints its in-time fractions next to the ones the chain
// saved (they agree to the printed digits: the same pairs, the same random numbers).
//
// A. Evidence
//    pileup_phi_vz_width.pdf        vz of the coherent and incoherent phi candidates in the mass window
//                                   (|vz| <= 100 cm, no pileup weight) against TOF-matched rho0: the phi is too wide
//    rho0 -> pi+ pi- with both tracks in the TOF acceptance (the same for both samples):
//      BBC veto (neither side fired), 2 primary tracks, vr <= 5 cm, |vz| <= 100 cm, both tracks
//      |nSigmaPion| < 3 and nhits >= 20, 0.6 < M < 0.95 GeV/c^2, pair pT < 1 GeV/c, |y| < 1,
//      |eta| < 0.5 and pT > 0.2 GeV/c for both tracks, so that an in-time pair misses the TOF
//      only through the matching inefficiency.
//      "TOF" = at least one track matched to the TOF (in time); "no TOF" = none.
//      core = |vz + 5| < 20 cm,  tails = |vz + 5| > 50 cm (and |vz| <= 100 cm)
//    pileup_rho_vz_tof.pdf          vz of the two classes, each divided by its pairs in the core
//    pileup_rho_vz_ratio.pdf        no TOF / TOF of those two distributions
//    pileup_rate_ratio.pdf          no TOF / TOF pairs against the ZDC coincidence rate, core and tails, straight-line fits
//    pileup_rate_tail_fraction.pdf  tail pairs / core pairs against the rate, for the two classes
//
// B. The ZDC vertex, for each sample (the rho selection of step 3 uses the BBC veto of the sample):
//    pileup_zdc_vertex_raw_<sample>.pdf      raw ZDC vertex of the rho pairs with a valid one, TOF-matched and not
//    pileup_zdc_vs_vz_tof_<sample>.pdf       ZDC vertex against TPC vz, TOF-matched pairs: the diagonal, with the calibration line
//    pileup_zdc_vs_vz_notof_<sample>.pdf     the same for pairs without a TOF match: the diagonal and a horizontal band
//    pileup_zdc_calibration_<sample>.pdf     mean ZDC vertex against TPC vz of TOF-matched pairs with the fitted line
//    pileup_zdc_residual_<sample>.pdf        calibrated ZDC vertex minus TPC vz of TOF-matched pairs, Gaussian core, the 2 sigma window
//    pileup_zdc_residual_classes_<sample>.pdf  the same residual for three samples at 30 <= |vz + 5| < 45 cm: TOF-matched pairs,
//                                            all same-half pairs, and pairs given the ZDC vertex of another event (chance)
//
// C. The in-time fraction, for each sample:
//    pileup_pass_rates_samehalf_<sample>.pdf   f_TOF, f_pairs, f_chance against |vz + 5| for same-half pairs
//    pileup_pass_rates_other_<sample>.pdf      the same for crossing / opposite-half pairs
//    pileup_in_time_fraction_<sample>.pdf      in-time fraction: same-half pairs (THE WEIGHT), other pairs (must be 1), all pairs
//
// D. Topology and the weights of the phi pairs, for each sample:
//    pileup_phi_weights_<sample>.pdf           weights of the phi pairs in the mass window
//    pileup_mean_weight_<sample>_pt.pdf, _y.pdf  mean weight of the mass-window pairs per analysis bin
//
// E. Uncertainty and check, for each sample (last step of the chain):
//    pileup_toy_yield_<sample>.pdf          yield of the whole sample for the 500 toy maps
//    pileup_closure_windows.pdf             closure of the method for matching windows of 1.5, 2 and 2.5 sigma, both samples
//    pileup_uncertainty_<sample>_pt.pdf     relative uncertainty of the yield per pT bin: toy maps, method closure
//    pileup_uncertainty_<sample>_y.pdf      the same per rapidity bin
//    pileup_phi_vz_<sample>.pdf             vz of the sideband-subtracted phi candidates with and without the weight,
//                                           against the in-time luminous region
//
// Reads   ../../data/rho_pipi_mudst.root                                  tree uls_data
//         ../../data/phi-kk-mudst.root                                    tree uls_data (part A, phi vz)
//         ../../results/<sample>/output/nominal/nsigma_kaon_shift/nsigma_kaon_shift.root   hMeanNSigmaKaon
//         ../../results/<sample>/output/nominal/pileup_weight/pileup_weight.root           w_same_half, in_time_other, in_time_all, residual
//         ../../results/<sample>/output/nominal/data_skim/skim.root                        tree uls
//         ../../results/<sample>/output/nominal/yield_2d/yield_2d.root                     R_nominal, proj_pt_sub, proj_y_sub
//         ../../results/<sample>/output/<variation>/pileup_uncertainty/pileup_uncertainty.root   nominal, pileup_window15, pileup_window25
// Writes  the PDF files above, in this folder, and pileup_figures.txt (every number of the plots and the per-bin tables)
#include "../NoteStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TF1.h"
#include "TParameter.h"
#include "TBox.h"
#include "TGraphErrors.h"
#include "TRandom3.h"
#include <cmath>
#include <cstdio>
#include <vector>

void pileup_figures()
{
    setNoteStyle();
    FILE *out = fopen("pileup_figures.txt", "w");

    const char *sample[2] = {"coherent", "incoherent"};
    const char *sampleTitle[2] = {"Coherent", "Incoherent"};
    const char *vetoLine[2] = {"ZDCMB, BBC veto (neither side)", "ZDCMB, BBC veto (not both sides)"};

    // Nominal cuts of results/<sample>/cuts.h that this macro repeats
    const int nHitsMin = 20;
    const double vrMax = 5;                             // cm
    const double vzCentre = -5, windowHalfWidth = 45;   // cm: the vertex window |vz + 5| <= 45
    const double pileupWindowNSigma = 2;                // a pair follows the ZDC vertex within 2 sigma of the residual
    const double phiMassLow = 1.00, phiMassHigh = 1.04; // GeV/c^2

    // =================================================================================
    // A0. The phi vertex distribution is too wide
    //     phi candidates of the two samples in the mass window, nominal selection but |vz| <= 100 cm
    // =================================================================================
    TH1D *phiVz[2];
    for (int s = 0; s < 2; s++)
    {
        phiVz[s] = new TH1D(Form("phi_vz_%d", s), "", 20, -100, 100);
        phiVz[s]->Sumw2();
    }
    {
        TFile *shiftFile = TFile::Open("../../results/coherent/output/nominal/nsigma_kaon_shift/nsigma_kaon_shift.root");
        TH1D *shift = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
        double shiftPMin = shift->GetBinCenter(1), shiftPMax = shift->GetBinCenter(shift->GetNbinsX());

        TFile *phiFile = TFile::Open("../../data/phi-kk-mudst.root");
        TTree *tree = (TTree *)phiFile->Get("uls_data");
        Double_t mass = 0, pairPt = 0, pairY = 0, chi2PiPi = 0, vx = 0, vy = 0, vz = 0;
        Double_t pt1 = 0, pt2 = 0, eta1 = 0, eta2 = 0, nSigmaKaon1 = 0, nSigmaKaon2 = 0;
        UShort_t nHits1 = 0, nHits2 = 0, bbcEast = 0, bbcWest = 0;
        UInt_t nPrimary = 0;
        tree->SetBranchStatus("*", 0);
        const int nUsed = 17;
        const char *used[nUsed] = {"uls_phi_mass", "uls_phi_pt", "uls_phi_rapidity", "uls_phi_x2pipi", "uls_pair_event_vx", "uls_pair_event_vy", "uls_pair_event_vz",
                                   "uls_kaon1_pt", "uls_kaon2_pt", "uls_kaon1_eta", "uls_kaon2_eta", "uls_kaon1_nsigma_kaon", "uls_kaon2_nsigma_kaon", "uls_kaon1_nhits",
                                   "uls_kaon2_nhits", "uls_pair_BBC_Veto_East", "uls_pair_BBC_Veto_West"};
        for (int i = 0; i < nUsed; i++) tree->SetBranchStatus(used[i], 1);
        tree->SetBranchStatus("uls_pair_event_n_primary_tracks", 1);
        tree->SetBranchAddress("uls_phi_mass", &mass);
        tree->SetBranchAddress("uls_phi_pt", &pairPt);
        tree->SetBranchAddress("uls_phi_rapidity", &pairY);
        tree->SetBranchAddress("uls_phi_x2pipi", &chi2PiPi);
        tree->SetBranchAddress("uls_pair_event_vx", &vx);
        tree->SetBranchAddress("uls_pair_event_vy", &vy);
        tree->SetBranchAddress("uls_pair_event_vz", &vz);
        tree->SetBranchAddress("uls_kaon1_pt", &pt1);
        tree->SetBranchAddress("uls_kaon2_pt", &pt2);
        tree->SetBranchAddress("uls_kaon1_eta", &eta1);
        tree->SetBranchAddress("uls_kaon2_eta", &eta2);
        tree->SetBranchAddress("uls_kaon1_nsigma_kaon", &nSigmaKaon1);
        tree->SetBranchAddress("uls_kaon2_nsigma_kaon", &nSigmaKaon2);
        tree->SetBranchAddress("uls_kaon1_nhits", &nHits1);
        tree->SetBranchAddress("uls_kaon2_nhits", &nHits2);
        tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
        for (Long64_t entry = 0; entry < tree->GetEntries(); entry++)
        {
            tree->GetEntry(entry);
            if (mass <= phiMassLow || mass >= phiMassHigh) continue; // phi mass window
            if (nPrimary != 2) continue;
            if (std::abs(vz) > 100 || std::hypot(vx, vy) > vrMax) continue;
            if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
            if (std::abs(pairY) >= 0.5) continue;
            double p1 = pt1 * std::cosh(eta1), p2 = pt2 * std::cosh(eta2);
            if (p1 < shiftPMin) p1 = shiftPMin;
            if (p1 > shiftPMax) p1 = shiftPMax;
            if (p2 < shiftPMin) p2 = shiftPMin;
            if (p2 > shiftPMax) p2 = shiftPMax;
            double corrected1 = nSigmaKaon1 - shift->Interpolate(p1), corrected2 = nSigmaKaon2 - shift->Interpolate(p2);
            double chi2KK = corrected1 * corrected1 + corrected2 * corrected2;
            // coherent: either-side veto, pT <= 0.1, chi2_KK <= 15
            if (bbcEast == 0 && bbcWest == 0 && pairPt <= 0.1 && chi2KK <= 15) phiVz[0]->Fill(vz);
            // incoherent: both-sides veto, 0.3 < pT < 0.9, chi2_KK <= 10, chi2_pipi >= 15
            if (!(bbcEast != 0 && bbcWest != 0) && pairPt > 0.3 && pairPt < 0.9 && chi2KK <= 10 && chi2PiPi >= 15) phiVz[1]->Fill(vz);
        }
        phiFile->Close();
        shiftFile->Close();
        gROOT->cd();
    }

    // =================================================================================
    // A. Evidence with rho0 -> pi+ pi- in the TOF acceptance
    // =================================================================================
    const double massMin = 0.6, massMax = 0.95; // GeV/c^2
    const double yMax = 1.0;
    const double nSigmaPionMax = 3;
    const double coreHalfWidth = 20, tailHalfWidth = 50; // cm
    const double trackEtaMax = 0.5, trackPtMin = 0.2;    // TOF acceptance; GeV/c
    const int nRate = 4;
    double rateEdges[nRate + 1] = {1.5, 2.5, 3.0, 3.5, 4.5}; // ZDC coincidence rate [kHz]

    TFile *rhoFile = TFile::Open("../../data/rho_pipi_mudst.root");
    TTree *tree = (TTree *)rhoFile->Get("uls_data");
    Double_t pairPt = 0, pairY = 0, mass = 0, vx = 0, vy = 0, vz = 0, zdcRate = 0;
    Double_t nsp1 = 0, nsp2 = 0, eta1 = 0, eta2 = 0, pt1 = 0, pt2 = 0;
    UShort_t bbcEast = 0, bbcWest = 0, nhits1 = 0, nhits2 = 0, nCrossCm = 0, nWestOnly = 0, nEastOnly = 0;
    UInt_t nPrimary = 0;
    Int_t nTofMatched = 0;
    Float_t zdcVertex = 0;
    tree->SetBranchStatus("*", 0);
    const int nRhoUsed = 23;
    const char *rhoUsed[nRhoUsed] = {"uls_phi_pt", "uls_phi_rapidity", "uls_phi_mass", "uls_phi_vx", "uls_phi_vy", "uls_phi_vz", "uls_kaon1_nsigma_pion",
                                     "uls_kaon2_nsigma_pion", "uls_kaon1_eta", "uls_kaon2_eta", "uls_kaon1_pt", "uls_kaon2_pt", "uls_kaon1_nhits", "uls_kaon2_nhits",
                                     "uls_pair_BBC_Veto_East", "uls_pair_BBC_Veto_West", "uls_pair_event_n_primary_tracks", "uls_pair_n_tof_matched",
                                     "uls_pair_ZDC_CoincidenceRate", "uls_pair_event_zdc_vertex_z", "uls_pair_vertex_n_cross_cm", "uls_pair_vertex_n_tpc_west_only",
                                     "uls_pair_vertex_n_tpc_east_only"};
    for (int i = 0; i < nRhoUsed; i++) tree->SetBranchStatus(rhoUsed[i], 1);
    tree->SetBranchAddress("uls_phi_pt", &pairPt);
    tree->SetBranchAddress("uls_phi_rapidity", &pairY);
    tree->SetBranchAddress("uls_phi_mass", &mass);
    tree->SetBranchAddress("uls_phi_vx", &vx);
    tree->SetBranchAddress("uls_phi_vy", &vy);
    tree->SetBranchAddress("uls_phi_vz", &vz);
    tree->SetBranchAddress("uls_kaon1_nsigma_pion", &nsp1);
    tree->SetBranchAddress("uls_kaon2_nsigma_pion", &nsp2);
    tree->SetBranchAddress("uls_kaon1_eta", &eta1);
    tree->SetBranchAddress("uls_kaon2_eta", &eta2);
    tree->SetBranchAddress("uls_kaon1_pt", &pt1);
    tree->SetBranchAddress("uls_kaon2_pt", &pt2);
    tree->SetBranchAddress("uls_kaon1_nhits", &nhits1);
    tree->SetBranchAddress("uls_kaon2_nhits", &nhits2);
    tree->SetBranchAddress("uls_pair_BBC_Veto_East", &bbcEast);
    tree->SetBranchAddress("uls_pair_BBC_Veto_West", &bbcWest);
    tree->SetBranchAddress("uls_pair_event_n_primary_tracks", &nPrimary);
    tree->SetBranchAddress("uls_pair_n_tof_matched", &nTofMatched);
    tree->SetBranchAddress("uls_pair_ZDC_CoincidenceRate", &zdcRate);
    tree->SetBranchAddress("uls_pair_event_zdc_vertex_z", &zdcVertex);
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    gROOT->cd();
    TH1D *vzTof = new TH1D("vz_tof", "", 40, -100, 100);
    TH1D *vzNoTof = new TH1D("vz_notof", "", 40, -100, 100);
    TH1D *vzTofCoarse = new TH1D("vz_tof_coarse", "", 20, -100, 100); // the binning of the phi plot
    TH1D *tofCore = new TH1D("tof_core", "", nRate, rateEdges);
    TH1D *noTofCore = new TH1D("notof_core", "", nRate, rateEdges);
    TH1D *tofTail = new TH1D("tof_tail", "", nRate, rateEdges);
    TH1D *noTofTail = new TH1D("notof_tail", "", nRate, rateEdges);
    vzTof->Sumw2();
    vzNoTof->Sumw2();
    vzTofCoarse->Sumw2();
    tofCore->Sumw2();
    noTofCore->Sumw2();
    tofTail->Sumw2();
    noTofTail->Sumw2();

    // For parts B to D: the pairs of chain step 3, kept per sample (the two samples differ in the BBC veto).
    // [sample] one entry per selected pair with a valid ZDC vertex
    std::vector<double> pairVz[2], pairZdc[2];
    std::vector<int> pairHasTof[2], pairSameHalf[2];
    long nSelected[2] = {0, 0}, nSelectedValid[2] = {0, 0};
    long nRhoWindow[2] = {0, 0}, nRhoWindowSameHalf[2] = {0, 0}; // all selected pairs inside the vertex window, and the same-half ones
    const double zdcMax = 1500;                                  // a valid ZDC vertex: not the -999 placeholder, inside +-1500 (raw units, about mm)
    const double step3PairPtMax = 0.9;                           // GeV/c, the rho of step 3

    for (Long64_t entry = 0; entry < tree->GetEntries(); entry++)
    {
        tree->GetEntry(entry);

        // --- part A: both tracks in the TOF acceptance
        bool passEvidence = bbcEast == 0 && bbcWest == 0 && nPrimary == 2 && std::abs(vz) <= 100 && std::hypot(vx, vy) <= vrMax && std::abs(nsp1) < nSigmaPionMax &&
                            std::abs(nsp2) < nSigmaPionMax && nhits1 >= nHitsMin && nhits2 >= nHitsMin && mass > massMin && mass < massMax && pairPt < 1.0 &&
                            std::abs(pairY) < yMax && std::abs(eta1) < trackEtaMax && std::abs(eta2) < trackEtaMax && pt1 > trackPtMin && pt2 > trackPtMin;
        if (passEvidence)
        {
            bool tof = nTofMatched >= 1;
            if (tof)
            {
                vzTof->Fill(vz);
                vzTofCoarse->Fill(vz);
            }
            else vzNoTof->Fill(vz);
            bool inCore = std::abs(vz - vzCentre) < coreHalfWidth;
            bool inTail = std::abs(vz - vzCentre) > tailHalfWidth;
            double rate = zdcRate / 1000.0; // kHz
            if (inCore && tof) tofCore->Fill(rate);
            if (inCore && !tof) noTofCore->Fill(rate);
            if (inTail && tof) tofTail->Fill(rate);
            if (inTail && !tof) noTofTail->Fill(rate);
        }

        // --- parts B to D: the selection of chain step 3, in its order
        if (pairPt <= 0 || pairPt >= step3PairPtMax) continue;
        bool passVeto[2] = {bbcEast == 0 && bbcWest == 0, !(bbcEast != 0 && bbcWest != 0)}; // coherent: neither side; incoherent: not both
        if (std::abs(nsp1) >= nSigmaPionMax || std::abs(nsp2) >= nSigmaPionMax) continue;
        if (nhits1 < nHitsMin || nhits2 < nHitsMin) continue;
        if (mass <= massMin || mass >= massMax) continue;
        if (std::abs(vz) > 100 || std::hypot(vx, vy) > vrMax) continue;
        if (std::abs(pairY) >= yMax) continue;
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        bool validZdc = std::abs(zdcVertex + 999) > 0.5 && std::abs(zdcVertex) < zdcMax;
        for (int s = 0; s < 2; s++)
        {
            if (!passVeto[s]) continue;
            nSelected[s]++;
            if (std::abs(vz - vzCentre) <= windowHalfWidth)
            {
                nRhoWindow[s]++;
                if (sameHalf) nRhoWindowSameHalf[s]++;
            }
            if (!validZdc) continue;
            nSelectedValid[s]++;
            pairVz[s].push_back(vz);
            pairZdc[s].push_back(zdcVertex);
            pairHasTof[s].push_back(nTofMatched >= 1 ? 1 : 0);
            pairSameHalf[s].push_back(sameHalf ? 1 : 0);
        }
    }
    rhoFile->Close();
    gROOT->cd();

    // ---------------------------------------------------------------------------------
    // pileup_phi_vz_width.pdf: phi candidates against in-time rho, unit area
    // ---------------------------------------------------------------------------------
    {
        fprintf(out, "A. vz of the phi candidates in the mass window, |vz| <= 100 cm, no pileup weight (Gaussian fit over |vz| <= 100 cm, binned likelihood):\n");
        double sigma[3], sigmaErr[3], rms[3];
        TH1D *shapes[3] = {phiVz[0], phiVz[1], vzTofCoarse};
        const char *names[3] = {"coherent phi", "incoherent phi", "TOF-matched rho"};
        for (int k = 0; k < 3; k++)
        {
            TF1 *gaus = new TF1(Form("width_%d", k), "gaus", -100, 100);
            gaus->SetParameters(shapes[k]->GetMaximum(), -5, 25);
            shapes[k]->Fit(gaus, "QL0R");
            sigma[k] = gaus->GetParameter(2);
            sigmaErr[k] = gaus->GetParError(2);
            rms[k] = shapes[k]->GetRMS();
            fprintf(out, "   %-16s %6.0f pairs, Gaussian sigma %.1f +- %.1f cm, rms %.1f cm, fraction outside |vz + 5| <= 45 cm: %.3f\n", names[k], shapes[k]->Integral(), sigma[k], sigmaErr[k],
                    rms[k], 1 - shapes[k]->Integral(shapes[k]->FindBin(-50 + 1e-3), shapes[k]->FindBin(40 - 1e-3)) / shapes[k]->Integral());
        }
        for (int k = 0; k < 3; k++) shapes[k]->Scale(1.0 / shapes[k]->Integral());
        TCanvas *c = noteCanvas("c_phi_width");
        double top = 1.75 * vzTofCoarse->GetMaximum();
        noteFrame(c, -100, 0, 100, top, "V_{z} [cm]", "Fraction of pairs / 10 cm");
        noteHist(vzTofCoarse, 5, false);
        vzTofCoarse->SetLineStyle(1);
        vzTofCoarse->SetFillColorAlpha(noteColor(5), 0.25);
        vzTofCoarse->SetFillStyle(1001);
        vzTofCoarse->Draw("HIST SAME");
        noteHist(phiVz[1], 2, true);
        phiVz[1]->SetMarkerStyle(24);
        noteHist(phiVz[0], 0, true);
        // the two sets of points are drawn as graphs shifted by 1.5 cm, so that the error bars do not overlap
        TGraphErrors *graph[2];
        for (int s = 0; s < 2; s++)
        {
            graph[s] = new TGraphErrors();
            for (int b = 1; b <= phiVz[s]->GetNbinsX(); b++)
            {
                if (phiVz[s]->GetBinContent(b) <= 0) continue;
                int point = graph[s]->GetN();
                graph[s]->SetPoint(point, phiVz[s]->GetBinCenter(b) + (s == 0 ? -1.5 : 1.5), phiVz[s]->GetBinContent(b));
                graph[s]->SetPointError(point, 0, phiVz[s]->GetBinError(b));
            }
        }
        noteGraph(graph[0], 0);
        noteGraph(graph[1], 2);
        graph[1]->SetMarkerStyle(24);
        graph[1]->Draw("PZ SAME");
        graph[0]->Draw("PZ SAME");
        noteCutLine(-50, 0, 0.62 * top);
        noteCutLine(40, 0, 0.62 * top);
        noteLabel("ZDCMB, #phi mass window", "no pileup weight");
        TLegend *legend = noteLegend(0.57, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(graph[0], Form("coherent #phi, #sigma = %.0f #pm %.0f cm", sigma[0], sigmaErr[0]), "lep");
        legend->AddEntry(graph[1], Form("incoherent #phi, #sigma = %.0f #pm %.0f cm", sigma[1], sigmaErr[1]), "lep");
        legend->AddEntry(vzTofCoarse, Form("TOF-matched #rho^{0}, #sigma = %.0f cm", sigma[2]), "f");
        legend->Draw();
        c->RedrawAxis();
        c->Print("pileup_phi_vz_width.pdf");
    }

    // vz of rho: each class divided by its pairs in the core
    int coreLow = vzTof->FindBin(vzCentre - coreHalfWidth + 1e-3), coreHigh = vzTof->FindBin(vzCentre + coreHalfWidth - 1e-3);
    double nCoreTof = vzTof->Integral(coreLow, coreHigh), nCoreNoTof = vzNoTof->Integral(coreLow, coreHigh);
    fprintf(out, "A. rho pairs in the TOF acceptance: TOF-matched %.0f (core %.0f), no TOF match %.0f (core %.0f)\n", vzTof->Integral(), nCoreTof, vzNoTof->Integral(), nCoreNoTof);
    vzTof->Scale(1.0 / nCoreTof);
    vzNoTof->Scale(1.0 / nCoreNoTof);
    TH1D *vzRatio = (TH1D *)vzNoTof->Clone("vz_ratio");
    vzRatio->Divide(vzTof);

    const char *rhoLine = "ZDCMB, #rho^{0} #rightarrow #pi^{+}#pi^{-}, p_{T}^{#pi#pi} < 1 GeV/c";
    const char *tofLine = "both tracks |#eta| < 0.5, p_{T} > 0.2 GeV/c";

    // pileup_rho_vz_tof.pdf
    {
        TCanvas *c = noteCanvas("c_vz_tof");
        double top = 1.75 * std::max(vzTof->GetMaximum(), vzNoTof->GetMaximum());
        noteFrame(c, -100, 0, 100, top, "V_{z} [cm]", "Normalised pairs");
        noteHist(vzTof, 0, true);
        noteHist(vzNoTof, 2, true);
        vzNoTof->SetMarkerStyle(24);
        vzNoTof->Draw("E1 SAME");
        vzTof->Draw("E1 SAME");
        noteCutLine(-50, 0, 0.62 * top);
        noteCutLine(40, 0, 0.62 * top);
        noteLabel(rhoLine, tofLine, "normalised in |V_{z} + 5 cm| < 20 cm");
        TLegend *legend = noteLegend(0.66, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(vzTof, "TOF-matched", "lep");
        legend->AddEntry(vzNoTof, "no TOF match", "lep");
        legend->Draw();
        c->Print("pileup_rho_vz_tof.pdf");
    }
    // pileup_rho_vz_ratio.pdf
    {
        TCanvas *c = noteCanvas("c_vz_ratio");
        c->SetLogy();
        noteFrame(c, -100, 0.5, 100, 400, "V_{z} [cm]", "no TOF match / TOF-matched");
        TLine *one = new TLine(-100, 1, 100, 1);
        one->SetLineColor(noteColor(5));
        one->SetLineStyle(2);
        one->SetLineWidth(2);
        one->Draw();
        noteHist(vzRatio, 0, true);
        vzRatio->Draw("E1 SAME");
        noteCutLine(-50, 0.5, 30);
        noteCutLine(40, 0.5, 30);
        noteLabel(rhoLine, tofLine, "both normalised in |V_{z} + 5 cm| < 20 cm");
        c->Print("pileup_rho_vz_ratio.pdf");
    }

    // rate dependence: tail / core of each class, and no TOF / TOF in the core and in the tails
    TH1D *tofFraction = (TH1D *)tofTail->Clone("tof_fraction");
    TH1D *noTofFraction = (TH1D *)noTofTail->Clone("notof_fraction");
    tofFraction->Divide(tofCore);
    noTofFraction->Divide(noTofCore);
    TH1D *ratioCore = (TH1D *)noTofCore->Clone("ratio_core");
    TH1D *ratioTail = (TH1D *)noTofTail->Clone("ratio_tail");
    ratioCore->Divide(tofCore);
    ratioTail->Divide(tofTail);
    TF1 *fitCore = new TF1("fit_core", "pol1", 1.5, 4.5);
    TF1 *fitTail = new TF1("fit_tail", "pol1", 1.5, 4.5);
    ratioCore->Fit(fitCore, "Q0");
    ratioTail->Fit(fitTail, "Q0");
    fprintf(out, "A. no TOF / TOF against the ZDC rate R [kHz]: core %.3f +- %.3f + (%.3f +- %.3f) R, chi2/ndf %.1f/%d; tails %.2f +- %.2f + (%.2f +- %.2f) R, chi2/ndf %.1f/%d\n",
            fitCore->GetParameter(0), fitCore->GetParError(0), fitCore->GetParameter(1), fitCore->GetParError(1), fitCore->GetChisquare(), fitCore->GetNDF(), fitTail->GetParameter(0),
            fitTail->GetParError(0), fitTail->GetParameter(1), fitTail->GetParError(1), fitTail->GetChisquare(), fitTail->GetNDF());
    fprintf(out, "A. rate bins [kHz] 1.5-2.5, 2.5-3.0, 3.0-3.5, 3.5-4.5: no TOF / TOF in the tails %.2f %.2f %.2f %.2f; tail / core TOF %.3f %.3f %.3f %.3f, no TOF %.2f %.2f %.2f %.2f\n",
            ratioTail->GetBinContent(1), ratioTail->GetBinContent(2), ratioTail->GetBinContent(3), ratioTail->GetBinContent(4), tofFraction->GetBinContent(1), tofFraction->GetBinContent(2),
            tofFraction->GetBinContent(3), tofFraction->GetBinContent(4), noTofFraction->GetBinContent(1), noTofFraction->GetBinContent(2), noTofFraction->GetBinContent(3),
            noTofFraction->GetBinContent(4));

    // pileup_rate_ratio.pdf
    {
        TCanvas *c = noteCanvas("c_rate_ratio");
        noteFrame(c, 1.5, 0, 4.5, 1.6 * (ratioTail->GetMaximum() + ratioTail->GetBinError(ratioTail->GetMaximumBin())), "ZDC coincidence rate [kHz]", "no TOF match / TOF-matched");
        noteHist(ratioCore, 0, true);
        noteHist(ratioTail, 2, true);
        ratioTail->SetMarkerStyle(24);
        noteFunction(fitCore, 1, 2);
        noteFunction(fitTail, 1, 2);
        fitCore->Draw("SAME");
        fitTail->Draw("SAME");
        ratioCore->Draw("E1 SAME");
        ratioTail->Draw("E1 SAME");
        noteLabel(rhoLine, tofLine);
        TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(ratioCore, "|V_{z} + 5 cm| < 20 cm", "lep");
        legend->AddEntry(ratioTail, "|V_{z} + 5 cm| > 50 cm", "lep");
        legend->AddEntry(fitTail, "straight-line fits", "l");
        legend->Draw();
        c->Print("pileup_rate_ratio.pdf");
    }
    // pileup_rate_tail_fraction.pdf
    {
        TCanvas *c = noteCanvas("c_rate_fraction");
        c->SetLogy();
        noteFrame(c, 1.5, 0.01, 4.5, 30, "ZDC coincidence rate [kHz]", "Tail pairs / core pairs");
        noteHist(tofFraction, 0, true);
        noteHist(noTofFraction, 2, true);
        noTofFraction->SetMarkerStyle(24);
        tofFraction->Draw("E1 SAME");
        noTofFraction->Draw("E1 SAME");
        noteLabel(rhoLine, tofLine, "tail: |V_{z} + 5 cm| > 50 cm, core: < 20 cm");
        TLegend *legend = noteLegend(0.66, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(tofFraction, "TOF-matched", "lep");
        legend->AddEntry(noTofFraction, "no TOF match", "lep");
        legend->Draw();
        c->Print("pileup_rate_tail_fraction.pdf");
    }

    // =================================================================================
    // B to E, for each sample
    // =================================================================================
    const int nVzBins = 9; // 5 cm bins of |vz + 5| up to 45 cm (nominal window)
    double closureWindows[2][3], closureWindowsErr[2][3];
    for (int s = 0; s < 2; s++)
    {
        const char *rhoStep3Line = "#rho^{0} #rightarrow #pi^{+}#pi^{-}, p_{T}^{#pi#pi} < 0.9 GeV/c";
        long nKept = pairVz[s].size();

        // -----------------------------------------------------------------------------
        // What the chain saved
        // -----------------------------------------------------------------------------
        TFile *weightFile = TFile::Open(Form("../../results/%s/output/nominal/pileup_weight/pileup_weight.root", sample[s]));
        TH1D *sameHalf = (TH1D *)weightFile->Get("w_same_half");
        TH1D *other = (TH1D *)weightFile->Get("in_time_other");
        TH1D *all = (TH1D *)weightFile->Get("in_time_all");
        TH1D *residual = (TH1D *)weightFile->Get("residual");
        sameHalf->SetDirectory(0);
        other->SetDirectory(0);
        all->SetDirectory(0);
        residual->SetDirectory(0);
        weightFile->Close();

        TFile *uncertaintyFile = TFile::Open(Form("../../results/%s/output/nominal/pileup_uncertainty/pileup_uncertainty.root", sample[s]));
        double closure = ((TParameter<double> *)uncertaintyFile->Get("closure"))->GetVal();
        double closureErr = ((TParameter<double> *)uncertaintyFile->Get("closure_err"))->GetVal();
        double chi2Weighted = ((TParameter<double> *)uncertaintyFile->Get("vz_chi2_weighted"))->GetVal();
        double chi2Unweighted = ((TParameter<double> *)uncertaintyFile->Get("vz_chi2_unweighted"))->GetVal();
        int vzNdf = ((TParameter<int> *)uncertaintyFile->Get("vz_ndf"))->GetVal();
        double relMapTotal = ((TParameter<double> *)uncertaintyFile->Get("rel_map_stat_total"))->GetVal();
        double relMethodTotal = ((TParameter<double> *)uncertaintyFile->Get("rel_method_total"))->GetVal();
        TH1D *vzWeighted = (TH1D *)uncertaintyFile->Get("vz_weighted");
        TH1D *vzUnweighted = (TH1D *)uncertaintyFile->Get("vz_unweighted");
        TH1D *expectedWeighted = (TH1D *)uncertaintyFile->Get("expected_weighted");
        TH1D *relMap[2] = {(TH1D *)uncertaintyFile->Get("rel_map_stat_pt"), (TH1D *)uncertaintyFile->Get("rel_map_stat_y")};
        TH1D *relMethod[2] = {(TH1D *)uncertaintyFile->Get("rel_method_pt"), (TH1D *)uncertaintyFile->Get("rel_method_y")};
        vzWeighted->SetDirectory(0);
        vzUnweighted->SetDirectory(0);
        expectedWeighted->SetDirectory(0);
        for (int k = 0; k < 2; k++)
        {
            relMap[k]->SetDirectory(0);
            relMethod[k]->SetDirectory(0);
        }
        uncertaintyFile->Close();
        // the closure for the three matching windows
        const char *windowVariation[3] = {"pileup_window15", "nominal", "pileup_window25"};
        for (int w = 0; w < 3; w++)
        {
            TFile *file = TFile::Open(Form("../../results/%s/output/%s/pileup_uncertainty/pileup_uncertainty.root", sample[s], windowVariation[w]));
            closureWindows[s][w] = ((TParameter<double> *)file->Get("closure"))->GetVal();
            closureWindowsErr[s][w] = ((TParameter<double> *)file->Get("closure_err"))->GetVal();
            file->Close();
        }
        gROOT->cd();

        // -----------------------------------------------------------------------------
        // B. The ZDC vertex: raw distribution, against the TPC vz, calibration, residual
        // -----------------------------------------------------------------------------
        fprintf(out, "\nB. %s: rho pairs of step 3: %ld, with a valid ZDC vertex %ld (%.3f)\n", sample[s], nSelected[s], nSelectedValid[s], nSelectedValid[s] / (double)nSelected[s]);
        TH1D *rawTof = new TH1D(Form("raw_tof_%d", s), "", 60, -1500, 1500);
        TH1D *rawNoTof = new TH1D(Form("raw_notof_%d", s), "", 60, -1500, 1500);
        TH2D *zdcVsVz[2];
        // the y axis runs to 2900 although the ZDC vertex ends at 1500: the empty part holds the label
        zdcVsVz[0] = new TH2D(Form("zdc_vs_vz_notof_%d", s), "", 50, -100, 100, 88, -1500, 2900);
        zdcVsVz[1] = new TH2D(Form("zdc_vs_vz_tof_%d", s), "", 50, -100, 100, 88, -1500, 2900);
        TProfile *profile = new TProfile(Form("profile_%d", s), "", 18, -50, 40);
        long nTofValid = 0;
        for (long i = 0; i < nKept; i++)
        {
            if (pairHasTof[s][i])
            {
                rawTof->Fill(pairZdc[s][i]);
                nTofValid++;
            }
            else rawNoTof->Fill(pairZdc[s][i]);
            zdcVsVz[pairHasTof[s][i]]->Fill(pairVz[s][i], pairZdc[s][i]);
            if (pairHasTof[s][i] && std::abs(pairVz[s][i] - vzCentre) < 45) profile->Fill(pairVz[s][i], pairZdc[s][i]);
        }
        // calibration, as in step 3: straight line through the profile of the TOF-matched pairs
        TF1 *line = new TF1(Form("line_%d", s), "pol1", -50, 40);
        profile->Fit(line, "Q0R");
        double calibA = line->GetParameter(0), calibB = line->GetParameter(1);
        // residual of the TOF-matched pairs near the centre, as in step 3 (the saved histogram is drawn; this one gives sigma)
        TH1D *residualCheck = new TH1D(Form("residual_check_%d", s), "", 200, -200, 200);
        for (long i = 0; i < nKept; i++)
        {
            if (!pairHasTof[s][i] || std::abs(pairVz[s][i] - vzCentre) >= 20) continue;
            residualCheck->Fill((pairZdc[s][i] - calibA) / calibB - pairVz[s][i]);
        }
        TF1 *core = new TF1(Form("core_%d", s), "gaus", -60, 60);
        residualCheck->Fit(core, "Q0R");
        double sigma = core->GetParameter(2), window = pileupWindowNSigma * sigma;
        fprintf(out, "B. %s: TOF-matched among the valid: %ld (%.3f); calibration ZDC vertex = %.1f + %.3f * vz (raw units); resolution sigma %.1f cm, window %.1f cm\n", sample[s], nTofValid,
                nTofValid / (double)nKept, calibA, calibB, sigma, window);

        // pileup_zdc_vertex_raw_<sample>.pdf
        {
            TCanvas *c = noteCanvas(Form("c_raw_%d", s));
            rawTof->Scale(1.0 / rawTof->Integral());
            rawNoTof->Scale(1.0 / rawNoTof->Integral());
            double top = 1.6 * std::max(rawTof->GetMaximum(), rawNoTof->GetMaximum());
            noteFrame(c, -1500, 0, 1500, top, "ZDC vertex [raw units]", "Fraction of pairs / 50");
            noteHist(rawNoTof, 2, true);
            rawNoTof->SetMarkerStyle(24);
            noteHist(rawTof, 0, true);
            rawNoTof->Draw("E1 SAME");
            rawTof->Draw("E1 SAME");
            noteLabel(vetoLine[s], rhoStep3Line, Form("valid ZDC vertex: %.1f%% of the pairs", 100.0 * nSelectedValid[s] / nSelected[s]));
            TLegend *legend = noteLegend(0.66, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(rawTof, "TOF-matched", "lep");
            legend->AddEntry(rawNoTof, "no TOF match", "lep");
            legend->Draw();
            c->Print(Form("pileup_zdc_vertex_raw_%s.pdf", sample[s]));
        }
        // pileup_zdc_vs_vz_tof_<sample>.pdf, pileup_zdc_vs_vz_notof_<sample>.pdf
        const char *tofName[2] = {"notof", "tof"};
        const char *tofText[2] = {"no TOF match", "TOF-matched"};
        for (int k = 0; k < 2; k++)
        {
            TCanvas *c = noteCanvas(Form("c_zdc_vs_vz_%d_%d", s, k), true);
            c->SetLogz();
            noteHist2D(zdcVsVz[k]);
            zdcVsVz[k]->GetXaxis()->SetTitle("TPC V_{z} [cm]");
            zdcVsVz[k]->GetYaxis()->SetTitle("ZDC vertex [raw units]");
            zdcVsVz[k]->GetZaxis()->SetTitle("Pairs");
            zdcVsVz[k]->GetZaxis()->SetTitleOffset(1.1);
            zdcVsVz[k]->SetMinimum(0.8);
            zdcVsVz[k]->Draw("COLZ");
            TF1 *calibration = new TF1(Form("calibration_%d_%d", s, k), "pol1", -100, 100); // drawn over the range of the data
            calibration->SetParameters(calibA, calibB);
            calibration->SetLineColor(noteColor(1));
            calibration->SetLineWidth(2);
            calibration->SetLineStyle(k == 1 ? 1 : 2);
            calibration->Draw("SAME");
            noteLabel(vetoLine[s], rhoStep3Line, tofText[k]);
            TLegend *legend = noteLegend(0.50, 0.925 - 0.051, 0.83, 0.925);
            legend->AddEntry(calibration, "calibration line", "l");
            legend->Draw();
            c->Print(Form("pileup_zdc_vs_vz_%s_%s.pdf", tofName[k], sample[s]));
        }
        // pileup_zdc_calibration_<sample>.pdf
        {
            TCanvas *c = noteCanvas(Form("c_calibration_%d", s));
            noteFrame(c, -50, calibA + calibB * (-50) - 150, 40, calibA + calibB * 40 + 250, "TPC V_{z} [cm]", "Mean ZDC vertex [raw units]");
            TH1D *points = profile->ProjectionX(Form("profile_points_%d", s));
            noteHist(points, 0, true);
            noteFunction(line, 1);
            line->Draw("SAME");
            points->Draw("E1 SAME");
            noteLabel(vetoLine[s], rhoStep3Line, "TOF-matched");
            TLegend *legend = noteLegend(0.50, 0.20, 0.93, 0.20 + 0.051 * 2);
            legend->AddEntry(points, "mean of the TOF-matched pairs", "lep");
            legend->AddEntry(line, Form("%.1f + %.2f V_{z}, #chi^{2}/ndf = %.1f/%d", calibA, calibB, line->GetChisquare(), line->GetNDF()), "l");
            legend->Draw();
            c->Print(Form("pileup_zdc_calibration_%s.pdf", sample[s]));
            fprintf(out, "B. %s: calibration fit chi2/ndf = %.1f/%d\n", sample[s], line->GetChisquare(), line->GetNDF());
        }
        // pileup_zdc_residual_<sample>.pdf: the residual saved by step 3, its Gaussian core (fit in -60, 60 cm), window = 2 sigma
        {
            TF1 *savedCore = new TF1(Form("saved_core_%d", s), "gaus", -60, 60);
            residual->Fit(savedCore, "Q0R");
            double savedSigma = savedCore->GetParameter(2), savedWindow = pileupWindowNSigma * savedSigma;
            fprintf(out, "B. %s: residual saved by the chain: sigma %.1f cm, window %.1f cm\n", sample[s], savedSigma, savedWindow);
            TCanvas *c = noteCanvas(Form("c_residual_%d", s));
            double top = 1.45 * residual->GetMaximum();
            noteFrame(c, -150, 0, 150, top, "ZDC vertex #minus TPC V_{z} [cm]", "Pairs / 2 cm");
            noteHist(residual, 0, true);
            residual->SetMarkerSize(0.9); // 150 points: smaller markers
            residual->Draw("E1 SAME");
            noteFunction(savedCore, 1);
            savedCore->Draw("SAME");
            noteCutLine(-savedWindow, 0, 0.70 * top);
            noteCutLine(savedWindow, 0, 0.70 * top);
            noteLabel(vetoLine[s], "#rho^{0} #rightarrow #pi^{+}#pi^{-}, TOF-matched", "|V_{z} + 5 cm| < 20 cm");
            TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(residual, "TOF-matched pairs", "lep");
            legend->AddEntry(savedCore, Form("Gaussian core, #sigma = %.1f cm", savedSigma), "l");
            legend->AddEntry((TObject *)0, Form("window #pm 2#sigma = #pm %.1f cm", savedWindow), "");
            legend->Draw();
            c->Print(Form("pileup_zdc_residual_%s.pdf", sample[s]));
        }

        // -----------------------------------------------------------------------------
        // C. The three pass rates, exactly as in loop 5 of step 3 (same pool, same random numbers)
        //    class 0 = all pairs, 1 = same-half pairs, 2 = crossing / opposite-half pairs
        // -----------------------------------------------------------------------------
        const int nDraws = 20; // random ZDC vertices per pair for f_chance
        std::vector<double> inTimeZdcPool;
        for (long i = 0; i < nKept; i++)
        {
            if (pairHasTof[s][i]) inTimeZdcPool.push_back(pairZdc[s][i]);
        }
        double nPairs[3][nVzBins] = {}, nFollow[3][nVzBins] = {}, nChanceDraws[3][nVzBins] = {}, nChanceFollow[3][nVzBins] = {};
        double nTof[nVzBins] = {}, nTofFollow[nVzBins] = {};
        // the residual of three samples far from the centre (30 <= |vz + 5| < 45 cm), same-half pairs
        TH1D *resTof = new TH1D(Form("res_tof_%d", s), "", 50, -250, 250);
        TH1D *resPairs = new TH1D(Form("res_pairs_%d", s), "", 50, -250, 250);
        TH1D *resChance = new TH1D(Form("res_chance_%d", s), "", 50, -250, 250);
        resTof->Sumw2();
        resPairs->Sumw2();
        resChance->Sumw2();
        TRandom3 randomInside(12345), randomOutside(54321); // the generators of step 3
        for (long i = 0; i < nKept; i++)
        {
            double distance = std::abs(pairVz[s][i] - vzCentre);
            bool far = distance >= 30 && distance < 45 && std::abs(pairVz[s][i] - vzCentre) <= windowHalfWidth;
            double chanceFollow = 0;
            for (int d = 0; d < nDraws; d++)
            {
                double u = distance < 45 ? randomInside.Rndm() : randomOutside.Rndm();
                double randomZdc = inTimeZdcPool[(long)(u * inTimeZdcPool.size())];
                double randomZdcInCm = (randomZdc - calibA) / calibB;
                if (std::abs(randomZdcInCm - pairVz[s][i]) < window) chanceFollow++;
                if (far && pairSameHalf[s][i]) resChance->Fill(randomZdcInCm - pairVz[s][i]);
            }
            if (std::abs(pairVz[s][i] - vzCentre) > windowHalfWidth) continue;
            int vzBin = (int)(distance / 5);
            if (vzBin < 0 || vzBin >= nVzBins) continue;
            double zdcInCm = (pairZdc[s][i] - calibA) / calibB;
            bool follows = std::abs(zdcInCm - pairVz[s][i]) < window;
            if (pairHasTof[s][i])
            {
                nTof[vzBin]++;
                if (follows) nTofFollow[vzBin]++;
            }
            if (far && pairHasTof[s][i]) resTof->Fill(zdcInCm - pairVz[s][i]);
            if (far && pairSameHalf[s][i]) resPairs->Fill(zdcInCm - pairVz[s][i]);
            int ownClass = pairSameHalf[s][i] ? 1 : 2;
            int classes[2] = {0, ownClass};
            for (int k = 0; k < 2; k++)
            {
                int c = classes[k];
                nPairs[c][vzBin]++;
                if (follows) nFollow[c][vzBin]++;
                nChanceDraws[c][vzBin] += nDraws;
                nChanceFollow[c][vzBin] += chanceFollow;
            }
        }

        // pileup_zdc_residual_classes_<sample>.pdf
        {
            resTof->Scale(1.0 / resTof->Integral());
            resPairs->Scale(1.0 / resPairs->Integral());
            resChance->Scale(1.0 / resChance->Integral());
            TCanvas *c = noteCanvas(Form("c_residual_classes_%d", s));
            double top = 1.85 * resTof->GetMaximum();
            noteFrame(c, -250, 0, 250, top, "ZDC vertex #minus TPC V_{z} [cm]", "Fraction of pairs / 10 cm");
            noteHist(resChance, 1, false);
            resChance->SetLineStyle(1);
            noteHist(resPairs, 2, true);
            resPairs->SetMarkerStyle(24);
            noteHist(resTof, 0, true);
            resChance->Draw("HIST SAME");
            resPairs->Draw("E1 SAME");
            resTof->Draw("E1 SAME");
            noteCutLine(-window, 0, 0.55 * top);
            noteCutLine(window, 0, 0.55 * top);
            noteLabel(vetoLine[s], rhoStep3Line, "30 #leq |V_{z} + 5 cm| < 45 cm");
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(resTof, "TOF-matched pairs", "lep");
            legend->AddEntry(resPairs, "same-half pairs", "lep");
            legend->AddEntry(resChance, "random ZDC vertex", "l");
            legend->Draw();
            c->Print(Form("pileup_zdc_residual_classes_%s.pdf", sample[s]));
        }

        // the table of the pass rates and of the in-time fraction, and the comparison with the chain
        const char *classLabel[3] = {"all pairs", "same-half pairs (the weight)", "crossing / opposite-half pairs"};
        TH1D *savedFraction[3] = {all, sameHalf, other};
        TH1D *fPairsHist[3], *fChanceHist[3], *fTofHist = new TH1D(Form("f_tof_%d", s), "", nVzBins, 0, 45);
        double largestDifference = 0;
        for (int c = 0; c < 3; c++)
        {
            fPairsHist[c] = new TH1D(Form("f_pairs_%d_%d", s, c), "", nVzBins, 0, 45);
            fChanceHist[c] = new TH1D(Form("f_chance_%d_%d", s, c), "", nVzBins, 0, 45);
            fprintf(out, "C. %s, %s\n   |vz+5| [cm]   pairs   TOF pairs   f_pairs   f_chance   f_TOF    in-time fraction    saved by the chain\n", sample[s], classLabel[c]);
            for (int b = 0; b < nVzBins; b++)
            {
                double n = nPairs[c][b];
                double fPairs = nFollow[c][b] / n, fChance = nChanceFollow[c][b] / nChanceDraws[c][b], fTof = nTofFollow[b] / nTof[b];
                double errPairs = std::sqrt(std::max(fPairs * (1 - fPairs), 0.25 / n) / n);
                double errTof = std::sqrt(fTof * (1 - fTof) / nTof[b]);
                double value = (fPairs - fChance) / (fTof - fChance);
                double error = std::sqrt(std::pow(errPairs / (fTof - fChance), 2) + std::pow((fPairs - fChance) * errTof / std::pow(fTof - fChance, 2), 2));
                if (value > 1) value = 1;
                if (value < 0) value = 0;
                fPairsHist[c]->SetBinContent(b + 1, fPairs);
                fPairsHist[c]->SetBinError(b + 1, errPairs);
                fChanceHist[c]->SetBinContent(b + 1, fChance);
                fChanceHist[c]->SetBinError(b + 1, std::sqrt(fChance * (1 - fChance) / nChanceDraws[c][b]));
                fTofHist->SetBinContent(b + 1, fTof);
                fTofHist->SetBinError(b + 1, errTof);
                fprintf(out, "   %2d-%-2d        %6.0f    %6.0f      %.3f     %.3f      %.3f    %.3f +- %.3f       %.3f +- %.3f\n", 5 * b, 5 * b + 5, n, nTof[b], fPairs, fChance, fTof, value, error,
                        savedFraction[c]->GetBinContent(b + 1), savedFraction[c]->GetBinError(b + 1));
                largestDifference = std::max(largestDifference, std::abs(value - savedFraction[c]->GetBinContent(b + 1)));
            }
        }
        fprintf(out, "C. %s: largest difference between the in-time fraction recomputed here and the one saved by the chain: %.6f\n", sample[s], largestDifference);

        // pileup_pass_rates_samehalf_<sample>.pdf, pileup_pass_rates_other_<sample>.pdf
        const char *className[3] = {"all", "samehalf", "other"};
        const char *classText[3] = {"all pairs", "same-half pairs", "crossing or opposite-half pairs"};
        for (int c = 1; c < 3; c++)
        {
            TCanvas *canvas = noteCanvas(Form("c_pass_%d_%d", s, c));
            noteFrame(canvas, 0, 0, 45, 1.6, "|V_{z} + 5 cm| [cm]", "Pass rate (ZDC vertex within 2#sigma)");
            TH1D *tofCopy = (TH1D *)fTofHist->Clone(Form("f_tof_copy_%d_%d", s, c));
            noteHist(tofCopy, 0, true);
            noteHist(fPairsHist[c], 2, true);
            fPairsHist[c]->SetMarkerStyle(24);
            noteHist(fChanceHist[c], 1, true);
            fChanceHist[c]->SetMarkerStyle(25);
            fChanceHist[c]->Draw("E1 SAME");
            fPairsHist[c]->Draw("E1 SAME");
            tofCopy->Draw("E1 SAME");
            noteLabel(vetoLine[s], rhoStep3Line, classText[c]);
            TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(tofCopy, "f_{TOF}: TOF-matched pairs", "lep");
            legend->AddEntry(fPairsHist[c], "f_{pairs}: pairs of this class", "lep");
            legend->AddEntry(fChanceHist[c], "f_{chance}: random ZDC vertex", "lep");
            legend->Draw();
            canvas->Print(Form("pileup_pass_rates_%s_%s.pdf", className[c], sample[s]));
        }

        // pileup_in_time_fraction_<sample>.pdf (the histograms saved by the chain)
        {
            TCanvas *c = noteCanvas(Form("c_fraction_%d", s));
            double xHigh = sameHalf->GetXaxis()->GetXmax();
            noteFrame(c, 0, 0, xHigh, 1.75, "|V_{z} + 5 cm| [cm]", "In-time fraction");
            // the closure of the method: error-weighted mean of the "other" pairs
            TBox *band = new TBox(0, closure - closureErr, xHigh, closure + closureErr);
            band->SetFillColorAlpha(noteColor(2), 0.20);
            band->SetLineWidth(0);
            band->Draw();
            TLine *one = new TLine(0, 1, xHigh, 1);
            one->SetLineColor(noteColor(5));
            one->SetLineStyle(2);
            one->SetLineWidth(2);
            one->Draw();
            noteHist(all, 5, true);
            all->SetMarkerStyle(25);
            noteHist(other, 2, true);
            other->SetMarkerStyle(24);
            noteHist(sameHalf, 0, true);
            all->Draw("E1 SAME");
            other->Draw("E1 SAME");
            sameHalf->Draw("E1 SAME");
            noteLabel(vetoLine[s], rhoStep3Line);
            TLegend *legend = noteLegend(0.55, 0.925 - 0.051 * 4, 0.93, 0.925);
            legend->AddEntry(sameHalf, "same-half pairs (the weight)", "lep");
            legend->AddEntry(other, "crossing or opposite-half pairs", "lep");
            legend->AddEntry(band, Form("their mean, %.3f #pm %.3f", closure, closureErr), "f");
            legend->AddEntry(all, "all pairs", "lep");
            legend->Draw();
            c->RedrawAxis();
            c->Print(Form("pileup_in_time_fraction_%s.pdf", sample[s]));
            fprintf(out, "C. %s: closure of the method %.4f +- %.4f; weight in the first / last bin %.3f / %.3f\n", sample[s], closure, closureErr, sameHalf->GetBinContent(1),
                    sameHalf->GetBinContent(sameHalf->GetNbinsX()));
        }

        // -----------------------------------------------------------------------------
        // D. Topology and the weights of the phi pairs (data skim of the chain)
        // -----------------------------------------------------------------------------
        TFile *yieldFile = TFile::Open(Form("../../results/%s/output/nominal/yield_2d/yield_2d.root", sample[s]));
        double R = ((TParameter<double> *)yieldFile->Get("R_nominal"))->GetVal();
        TH1D *binning[2] = {(TH1D *)yieldFile->Get("proj_pt_sub"), (TH1D *)yieldFile->Get("proj_y_sub")};
        binning[0]->SetDirectory(0);
        binning[1]->SetDirectory(0);
        yieldFile->Close();
        TFile *skimFile = TFile::Open(Form("../../results/%s/output/nominal/data_skim/skim.root", sample[s]));
        TTree *skim = (TTree *)skimFile->Get("uls");
        Double_t skimW = 0, skimVz = 0, skimPt = 0, skimY = 0;
        Int_t skimSameHalf = 0, skimInWindow = 0;
        skim->SetBranchAddress("w", &skimW);
        skim->SetBranchAddress("vz", &skimVz);
        skim->SetBranchAddress("pair_pt", &skimPt);
        skim->SetBranchAddress("pair_y", &skimY);
        skim->SetBranchAddress("same_half", &skimSameHalf);
        skim->SetBranchAddress("in_window", &skimInWindow);
        gROOT->cd();
        TH1D *weights = new TH1D(Form("weights_%d", s), "", 22, 0, 1.1);
        TH1D *sumW[2], *sumW2[2], *count[2];
        const char *axisName[2] = {"pt", "y"};
        for (int k = 0; k < 2; k++)
        {
            sumW[k] = (TH1D *)binning[k]->Clone(Form("sum_w_%d_%d", s, k));
            sumW2[k] = (TH1D *)binning[k]->Clone(Form("sum_w2_%d_%d", s, k));
            count[k] = (TH1D *)binning[k]->Clone(Form("count_%d_%d", s, k));
            sumW[k]->Reset();
            sumW2[k]->Reset();
            count[k]->Reset();
        }
        // the pairs, kept for the toy maps
        std::vector<double> phiSign;   // +1 in the mass window, -R outside
        std::vector<int> phiMapBin;    // bin of the map (0 for a pair that is not same-half)
        double nWindow = 0, nWindowSameHalf = 0, sumWindow = 0, sumSameHalf = 0, nominalYield = 0;
        for (Long64_t i = 0; i < skim->GetEntries(); i++)
        {
            skim->GetEntry(i);
            phiSign.push_back(skimInWindow ? 1.0 : -R);
            phiMapBin.push_back(skimSameHalf ? sameHalf->FindBin(std::abs(skimVz - vzCentre)) : 0);
            nominalYield += (skimInWindow ? 1.0 : -R) * skimW;
            if (!skimInWindow) continue;
            nWindow++;
            sumWindow += skimW;
            if (skimSameHalf)
            {
                nWindowSameHalf++;
                sumSameHalf += skimW;
            }
            weights->Fill(skimW);
            double value[2] = {skimPt, skimY};
            for (int k = 0; k < 2; k++)
            {
                sumW[k]->Fill(value[k], skimW);
                sumW2[k]->Fill(value[k], skimW * skimW);
                count[k]->Fill(value[k]);
            }
        }
        skimFile->Close();
        gROOT->cd();
        fprintf(out, "D. %s: same-half fraction of the rho pairs in the vertex window: %ld / %ld = %.3f\n", sample[s], nRhoWindowSameHalf[s], nRhoWindow[s], nRhoWindowSameHalf[s] / (double)nRhoWindow[s]);
        fprintf(out, "D. %s: phi pairs in the mass window: %.0f, same-half %.0f (%.3f); mean weight of all %.3f, of the same-half ones %.3f; yield S = %.2f\n", sample[s], nWindow, nWindowSameHalf,
                nWindowSameHalf / nWindow, sumWindow / nWindow, sumSameHalf / nWindowSameHalf, nominalYield);

        // pileup_phi_weights_<sample>.pdf
        {
            TCanvas *c = noteCanvas(Form("c_weights_%d", s));
            noteFrame(c, 0, 0, 1.1, 1.6 * weights->GetMaximum(), "Pileup weight w", "Pairs / 0.05");
            noteHist(weights, 0, false);
            weights->SetLineStyle(1);
            weights->SetFillColorAlpha(noteColor(5), 0.30);
            weights->SetFillStyle(1001);
            weights->Draw("HIST SAME");
            noteLabel(Form("%s #phi candidates", sampleTitle[s]), "pairs in the mass window", Form("same half: %.0f of %.0f pairs", nWindowSameHalf, nWindow),
                      Form("mean weight %.2f (same half %.2f)", sumWindow / nWindow, sumSameHalf / nWindowSameHalf));
            c->RedrawAxis();
            c->Print(Form("pileup_phi_weights_%s.pdf", sample[s]));
        }
        // pileup_mean_weight_<sample>_pt.pdf, _y.pdf
        const char *axisTitle[2] = {"p_{T}^{KK} [GeV/c]", "y_{KK}"};
        for (int k = 0; k < 2; k++)
        {
            TH1D *mean = (TH1D *)binning[k]->Clone(Form("mean_w_%d_%d", s, k));
            mean->Reset();
            fprintf(out, "D. %s: mean weight of the mass-window pairs per %s bin:", sample[s], axisName[k]);
            for (int b = 1; b <= mean->GetNbinsX(); b++)
            {
                double n = count[k]->GetBinContent(b);
                if (n <= 0) continue;
                double m = sumW[k]->GetBinContent(b) / n;
                double variance = std::max(0.0, sumW2[k]->GetBinContent(b) / n - m * m);
                mean->SetBinContent(b, m);
                mean->SetBinError(b, n > 1 ? std::sqrt(variance / n) : 0);
                fprintf(out, " %.3f", m);
            }
            fprintf(out, "\n");
            TCanvas *c = noteCanvas(Form("c_mean_weight_%d_%d", s, k));
            double xLow = mean->GetXaxis()->GetXmin(), xHigh = mean->GetXaxis()->GetXmax();
            noteFrame(c, xLow, 0.5, xHigh, 1.25, axisTitle[k], "Mean pileup weight");
            TLine *overall = new TLine(xLow, sumWindow / nWindow, xHigh, sumWindow / nWindow);
            overall->SetLineColor(noteColor(5));
            overall->SetLineStyle(2);
            overall->SetLineWidth(2);
            overall->Draw();
            noteHist(mean, 0, true);
            mean->Draw("E1 SAME");
            noteLabel(Form("%s #phi candidates", sampleTitle[s]), "pairs in the mass window");
            TLegend *legend = noteLegend(0.55, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(mean, "mean weight in the bin", "lep");
            legend->AddEntry(overall, Form("all bins, %.3f", sumWindow / nWindow), "l");
            legend->Draw();
            c->Print(Form("pileup_mean_weight_%s_%s.pdf", sample[s], axisName[k]));
        }

        // -----------------------------------------------------------------------------
        // E. Uncertainty: the toy maps of the last chain step (same seed, same order), the per-bin
        //    uncertainties, and the check with the phi vz
        // -----------------------------------------------------------------------------
        {
            const int nToys = 500;
            TRandom3 random(20261202);
            int nMapBins = sameHalf->GetNbinsX();
            std::vector<double> toyYield;
            double sum = 0, sum2 = 0;
            for (int t = 0; t < nToys; t++)
            {
                double toyMap[30];
                for (int b = 1; b <= nMapBins; b++) toyMap[b] = random.Gaus(sameHalf->GetBinContent(b), sameHalf->GetBinError(b));
                double total = 0;
                for (size_t i = 0; i < phiSign.size(); i++) total += phiSign[i] * (phiMapBin[i] > 0 ? toyMap[phiMapBin[i]] : 1);
                toyYield.push_back(total);
                sum += total;
                sum2 += total * total;
            }
            double mean = sum / nToys, rms = std::sqrt(std::max(0.0, sum2 / nToys - mean * mean));
            fprintf(out, "E. %s: toy maps: yield %.2f nominal, mean of the toys %.2f, RMS %.3f = %.2f%% of the nominal (chain: %.2f%%)\n", sample[s], nominalYield, mean, rms, 100 * rms / nominalYield,
                    100 * relMapTotal);
            TH1D *toys = new TH1D(Form("toys_%d", s), "", 30, nominalYield - 5 * rms, nominalYield + 5 * rms);
            for (int t = 0; t < nToys; t++) toys->Fill(toyYield[t]);
            TCanvas *c = noteCanvas(Form("c_toys_%d", s));
            double top = 1.6 * toys->GetMaximum();
            noteFrame(c, nominalYield - 5 * rms, 0, nominalYield + 5 * rms, top, "Yield S with a toy map [pairs]", "Toy maps");
            TBox *band = new TBox(nominalYield - rms, 0, nominalYield + rms, 0.62 * top);
            band->SetFillColorAlpha(noteColor(5), 0.25);
            band->SetLineWidth(0);
            band->Draw();
            noteHist(toys, 0, true);
            toys->Draw("E1 SAME");
            TLine *nominalLine = new TLine(nominalYield, 0, nominalYield, 0.62 * top);
            nominalLine->SetLineColor(noteColor(1));
            nominalLine->SetLineWidth(3);
            nominalLine->Draw();
            noteLabel(Form("%s #phi #rightarrow K^{+}K^{-}", sampleTitle[s]), "500 toy maps, R fixed");
            TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(toys, "toy maps", "lep");
            legend->AddEntry(nominalLine, Form("nominal map, S = %.1f", nominalYield), "l");
            legend->AddEntry(band, Form("#pm RMS = #pm %.2f%%", 100 * rms / nominalYield), "f");
            legend->Draw();
            c->RedrawAxis();
            c->Print(Form("pileup_toy_yield_%s.pdf", sample[s]));
        }

        // pileup_uncertainty_<sample>_pt.pdf, _y.pdf
        for (int k = 0; k < 2; k++)
        {
            TCanvas *c = noteCanvas(Form("c_uncertainty_%d_%d", s, k));
            TH1D *map = (TH1D *)relMap[k]->Clone(Form("map_%d_%d", s, k));
            TH1D *method = (TH1D *)relMethod[k]->Clone(Form("method_%d_%d", s, k));
            TH1D *total = (TH1D *)relMap[k]->Clone(Form("total_%d_%d", s, k));
            for (int b = 1; b <= map->GetNbinsX(); b++)
            {
                map->SetBinContent(b, 100 * relMap[k]->GetBinContent(b));
                method->SetBinContent(b, 100 * relMethod[k]->GetBinContent(b));
                total->SetBinContent(b, 100 * std::hypot(relMap[k]->GetBinContent(b), relMethod[k]->GetBinContent(b)));
                map->SetBinError(b, 0);
                method->SetBinError(b, 0);
                total->SetBinError(b, 0);
            }
            noteFrame(c, map->GetXaxis()->GetXmin(), 0, map->GetXaxis()->GetXmax(), 7.5, axisTitle[k], "Relative uncertainty of the yield [%]");
            noteHist(total, 0, false);
            total->SetLineStyle(1);
            total->SetLineWidth(3);
            noteHist(map, 2, false);
            map->SetLineStyle(2);
            noteHist(method, 1, false);
            method->SetLineStyle(9);
            total->Draw("HIST SAME");
            map->Draw("HIST SAME");
            method->Draw("HIST SAME");
            noteLabel(Form("%s #phi #rightarrow K^{+}K^{-}", sampleTitle[s]), "pileup weight");
            TLegend *legend = noteLegend(0.52, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(total, "in quadrature", "l");
            legend->AddEntry(method, "closure of the method", "l");
            legend->AddEntry(map, "statistics of the map (toys)", "l");
            legend->Draw();
            c->Print(Form("pileup_uncertainty_%s_%s.pdf", sample[s], axisName[k]));
        }
        fprintf(out, "E. %s: uncertainty of the whole sample: map statistics %.2f%%, method %.2f%%, together %.2f%%\n", sample[s], 100 * relMapTotal, 100 * relMethodTotal,
                100 * std::hypot(relMapTotal, relMethodTotal));
        fprintf(out, "E. %s: closure of the method for the windows 1.5, 2, 2.5 sigma: %.4f +- %.4f, %.4f +- %.4f, %.4f +- %.4f\n", sample[s], closureWindows[s][0], closureWindowsErr[s][0],
                closureWindows[s][1], closureWindowsErr[s][1], closureWindows[s][2], closureWindowsErr[s][2]);

        // pileup_phi_vz_<sample>.pdf: the unweighted points are scaled to the weighted total, to compare shapes
        {
            TCanvas *c = noteCanvas(Form("c_phi_vz_%d", s));
            TH1D *unweightedScaled = (TH1D *)vzUnweighted->Clone(Form("unweighted_scaled_%d", s));
            unweightedScaled->Scale(vzWeighted->Integral() / vzUnweighted->Integral());
            double top = 0;
            for (int b = 1; b <= vzWeighted->GetNbinsX(); b++)
            {
                top = std::max(top, vzWeighted->GetBinContent(b) + vzWeighted->GetBinError(b));
                top = std::max(top, unweightedScaled->GetBinContent(b) + unweightedScaled->GetBinError(b));
            }
            noteFrame(c, -50, 0, 40, 1.75 * top, "V_{z} [cm]", "Signal pairs / 10 cm");
            noteHist(expectedWeighted, 1, false);
            expectedWeighted->SetLineStyle(1);
            expectedWeighted->SetLineWidth(3);
            expectedWeighted->Draw("HIST SAME");
            // the two sets of points are drawn as graphs shifted by 1 cm, so that the error bars do not overlap
            TGraphErrors *graphUnweighted = new TGraphErrors();
            TGraphErrors *graphWeighted = new TGraphErrors();
            for (int b = 1; b <= vzWeighted->GetNbinsX(); b++)
            {
                graphWeighted->SetPoint(b - 1, vzWeighted->GetBinCenter(b) - 1, vzWeighted->GetBinContent(b));
                graphWeighted->SetPointError(b - 1, 0, vzWeighted->GetBinError(b));
                graphUnweighted->SetPoint(b - 1, vzWeighted->GetBinCenter(b) + 1, unweightedScaled->GetBinContent(b));
                graphUnweighted->SetPointError(b - 1, 0, unweightedScaled->GetBinError(b));
            }
            noteGraph(graphWeighted, 0);
            noteGraph(graphUnweighted, 2);
            graphUnweighted->SetMarkerStyle(24);
            graphUnweighted->Draw("PZ SAME");
            graphWeighted->Draw("PZ SAME");
            noteLabel(Form("%s #phi candidates", sampleTitle[s]), "sideband subtracted");
            TLegend *legend = noteLegend(0.47, 0.925 - 0.051 * 3, 0.93, 0.925);
            legend->AddEntry(graphWeighted, Form("weighted, #chi^{2}/ndf = %.1f/%d", chi2Weighted, vzNdf), "lep");
            legend->AddEntry(graphUnweighted, Form("unweighted (scaled), #chi^{2}/ndf = %.1f/%d", chi2Unweighted, vzNdf), "lep");
            legend->AddEntry(expectedWeighted, "in-time luminous region", "l");
            legend->Draw();
            c->Print(Form("pileup_phi_vz_%s.pdf", sample[s]));
            fprintf(out, "E. %s: phi vz against the luminous region, chi2/ndf %.1f/%d with the weight, %.1f/%d without\n", sample[s], chi2Weighted, vzNdf, chi2Unweighted, vzNdf);
        }
    }

    // pileup_closure_windows.pdf: the closure of the method for the three matching windows, both samples
    {
        TCanvas *c = noteCanvas("c_closure_windows");
        noteFrame(c, 1.2, 0.90, 2.8, 1.06, "Matching window [#sigma of the ZDC vertex]", "Closure of the method c");
        TLine *one = new TLine(1.2, 1, 2.8, 1);
        one->SetLineColor(noteColor(5));
        one->SetLineStyle(2);
        one->SetLineWidth(2);
        one->Draw();
        double windows[3] = {1.5, 2.0, 2.5};
        TGraphErrors *graph[2];
        for (int s = 0; s < 2; s++)
        {
            graph[s] = new TGraphErrors();
            for (int w = 0; w < 3; w++)
            {
                graph[s]->SetPoint(w, windows[w] + (s == 0 ? -0.03 : 0.03), closureWindows[s][w]);
                graph[s]->SetPointError(w, 0, closureWindowsErr[s][w]);
            }
        }
        noteGraph(graph[0], 0);
        noteGraph(graph[1], 2);
        graph[1]->SetMarkerStyle(24);
        graph[1]->Draw("PZ SAME");
        graph[0]->Draw("PZ SAME");
        noteLabel("ZDCMB, #rho^{0} #rightarrow #pi^{+}#pi^{-}", "crossing or opposite-half pairs");
        TLegend *legend = noteLegend(0.60, 0.925 - 0.051 * 2, 0.93, 0.925);
        legend->AddEntry(graph[0], "coherent chain", "lep");
        legend->AddEntry(graph[1], "incoherent chain", "lep");
        legend->Draw();
        c->Print("pileup_closure_windows.pdf");
    }
    fclose(out);
}
