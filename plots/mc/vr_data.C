// Run from plots/mc/, after fill_mc_checks.C:
//     root -l -b -q 'vr_data.C("coherent")'
//     root -l -b -q 'vr_data.C("incoherent")'
//
// V_r OF THE PHI CANDIDATES IN DATA AGAINST THE EMBEDDING.
// V_r = sqrt(vx^2 + vy^2) of the pair vertex. The analysis requires V_r <= 5 cm in data (step 4 of
// the chains, from the branches <sign>_pair_event_vx, _vy of the input tuple) and in the embedding.
// The data skim of the chain does not store V_r, so the selection of step 4 is repeated here on the
// input tuple WITHOUT the V_r requirement, with the nominal cuts of results/<sample>/cuts.h.
//
// Data: unlike-sign pairs, pileup weight w of step 3, background subtracted in every V_r bin as in
//       step 5,  S = W_win - R W_out  (R = R_nominal of step 5, fixed).
// Embedding: mc_vr of mc_checks_<sample>.root (selected pairs without the V_r requirement, all
//       weights), scaled to the data at V_r <= 5 cm.
//
// Reads   ../../data/phi-kk-mudst.root                                                   tree uls_data
//         ../../results/<sample>/output/nominal/pileup_weight/pileup_weight.root           w_same_half
//         ../../results/<sample>/output/nominal/nsigma_kaon_shift/nsigma_kaon_shift.root   hMeanNSigmaKaon
//         ../../results/<sample>/output/nominal/yield_2d/yield_2d.root                     R_nominal
//         mc_checks_<sample>.root                                                          mc_vr
// Writes  vr_data_<sample>.pdf    data and embedding against V_r
//         vr_data_<sample>.txt    the fraction of the pairs with 3 < V_r <= 5 cm in data and embedding
#include "../NoteStyle.h"
#include "TFile.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>

void vr_data(TString sample = "coherent")
{
    setNoteStyle();
    bool coherent = (sample == "coherent");

    // Nominal cuts, as in results/<sample>/cuts.h
    const double kaonMass = 0.493677;
    const double fitMassMin = 2 * kaonMass, fitMassMax = 1.2;   // GeV/c^2
    const double massWindowLow = 1.00, massWindowHigh = 1.04;   // GeV/c^2
    const double vzCentre = -5, vzHalfWidth = 45;               // cm
    const int nHitsMin = 20;
    const double pairYMax = 0.5;
    const double pairPtMin = coherent ? -1 : 0.3;               // GeV/c (coherent: pT <= 0.1)
    const double pairPtMax = coherent ? 0.1 : 0.9;
    const double chi2KKMax = coherent ? 15 : 10;
    const double chi2PiPiMin = coherent ? -1 : 15;              // incoherent only

    TString chain = "../../results/" + sample + "/output/nominal/";
    TFile *weightFile = TFile::Open(chain + "pileup_weight/pileup_weight.root");
    TH1D *wSameHalf = (TH1D *)weightFile->Get("w_same_half");
    TFile *shiftFile = TFile::Open(chain + "nsigma_kaon_shift/nsigma_kaon_shift.root");
    TH1D *shift = (TH1D *)shiftFile->Get("hMeanNSigmaKaon");
    double shiftPMin = shift->GetBinCenter(1), shiftPMax = shift->GetBinCenter(shift->GetNbinsX());
    TFile *yieldFile = TFile::Open(chain + "yield_2d/yield_2d.root");
    double R = ((TParameter<double> *)yieldFile->Get("R_nominal"))->GetVal();

    TFile *inputFile = TFile::Open("../../data/phi-kk-mudst.root");
    TTree *tree = (TTree *)inputFile->Get("uls_data");
    Double_t mass, pairPt, pairY, chi2PiPi, vx, vy, vz, pt1, pt2, eta1, eta2, nSigmaKaon1, nSigmaKaon2;
    UShort_t nHits1, nHits2, bbcEast, bbcWest, nCrossCm, nWestOnly, nEastOnly;
    UInt_t nPrimary;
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
    tree->SetBranchAddress("uls_pair_vertex_n_cross_cm", &nCrossCm);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_west_only", &nWestOnly);
    tree->SetBranchAddress("uls_pair_vertex_n_tpc_east_only", &nEastOnly);

    // weighted pairs inside and outside the mass window, in bins of V_r
    const int nBins = 20;
    const double vrMax = 10; // cm
    gROOT->cd();
    TH1D *window = new TH1D("window", "", nBins, 0, vrMax);
    TH1D *outside = new TH1D("outside", "", nBins, 0, vrMax);
    window->Sumw2();
    outside->Sumw2();
    for (Long64_t i = 0; i < tree->GetEntries(); i++)
    {
        tree->GetEntry(i);
        // the cuts of step 4, in the same order, without the V_r requirement
        bool east = bbcEast != 0, west = bbcWest != 0;
        if (coherent && (east || west)) continue;   // either-side veto
        if (!coherent && east && west) continue;    // both-sides veto
        if (nPrimary != 2) continue;
        if (std::abs(vz - vzCentre) > vzHalfWidth) continue;
        if (nHits1 < nHitsMin || nHits2 < nHitsMin) continue;
        if (std::abs(pairY) >= pairYMax) continue;
        if (mass <= fitMassMin || mass >= fitMassMax) continue;
        if (coherent && pairPt > pairPtMax) continue;
        if (!coherent && (pairPt <= pairPtMin || pairPt >= pairPtMax)) continue;
        double p1 = pt1 * std::cosh(eta1), p2 = pt2 * std::cosh(eta2);
        if (p1 < shiftPMin) p1 = shiftPMin;
        if (p1 > shiftPMax) p1 = shiftPMax;
        if (p2 < shiftPMin) p2 = shiftPMin;
        if (p2 > shiftPMax) p2 = shiftPMax;
        double corrected1 = nSigmaKaon1 - shift->Interpolate(p1), corrected2 = nSigmaKaon2 - shift->Interpolate(p2);
        if (corrected1 * corrected1 + corrected2 * corrected2 > chi2KKMax) continue;
        if (!coherent && chi2PiPi < chi2PiPiMin) continue;
        // pileup weight
        bool sameHalf = !(nCrossCm > 0 || (nWestOnly > 0 && nEastOnly > 0));
        double w = 1;
        if (sameHalf) w = wSameHalf->GetBinContent(wSameHalf->FindBin(std::abs(vz - vzCentre)));
        double vr = std::hypot(vx, vy);
        if (mass > massWindowLow && mass < massWindowHigh) window->Fill(vr, w);
        else outside->Fill(vr, w);
    }

    // S = W_win - R W_out in every V_r bin
    TH1D *data = new TH1D("data_vr", "", nBins, 0, vrMax);
    for (int b = 1; b <= nBins; b++)
    {
        data->SetBinContent(b, window->GetBinContent(b) - R * outside->GetBinContent(b));
        data->SetBinError(b, std::sqrt(std::pow(window->GetBinError(b), 2) + std::pow(R * outside->GetBinError(b), 2)));
    }

    // embedding, scaled to the data at V_r <= 5 cm
    TFile *mcFile = TFile::Open("mc_checks_" + sample + ".root");
    TH1D *mc = (TH1D *)mcFile->Get("mc_vr");
    mc->SetDirectory(0);
    mc->Rebin(mc->GetNbinsX() / nBins);
    int bin5 = data->FindBin(4.999), bin3 = data->FindBin(2.999);
    double dataInside5 = 0, dataBetween = 0, variance5 = 0, varianceBetween = 0;
    for (int b = 1; b <= bin5; b++)
    {
        dataInside5 += data->GetBinContent(b);
        variance5 += std::pow(data->GetBinError(b), 2);
        if (b > bin3)
        {
            dataBetween += data->GetBinContent(b);
            varianceBetween += std::pow(data->GetBinError(b), 2);
        }
    }
    double mcInside5 = mc->Integral(1, bin5), mcBetween = mc->Integral(bin3 + 1, bin5);
    mc->Scale(dataInside5 / mcInside5);
    // fraction f = between / inside5; between is part of inside5
    double fData = dataBetween / dataInside5;
    double varianceInside3 = variance5 - varianceBetween;
    double fDataError = std::sqrt(std::pow(1 - fData, 2) * varianceBetween + fData * fData * varianceInside3) / dataInside5;
    double fMc = mcBetween / mcInside5;
    double dataOutside5 = 0;
    for (int b = bin5 + 1; b <= nBins; b++) dataOutside5 += data->GetBinContent(b);

    FILE *out = fopen("vr_data_" + sample + ".txt", "w");
    fprintf(out, "# V_r of the %s phi candidates: data (pileup weighted, sideband subtracted, R = %.4f) against the embedding\n", sample.Data(), R);
    fprintf(out, "data, V_r <= 5 cm: %.2f pairs; 3 < V_r <= 5 cm: %.2f pairs; V_r > 5 cm (up to 10): %.2f pairs\n", dataInside5, dataBetween, dataOutside5);
    fprintf(out, "fraction of the pairs at V_r <= 5 cm that have 3 < V_r <= 5 cm: data %.3f +- %.3f, embedding %.3f\n", fData, fDataError, fMc);
    fclose(out);
    printf("%s: fraction with 3 < V_r <= 5 cm: data %.3f +- %.3f, embedding %.3f; data pairs at V_r <= 5: %.2f, above 5: %.2f\n", sample.Data(), fData, fDataError, fMc,
           dataInside5, dataOutside5);

    // plot
    TCanvas *canvas = noteCanvas("c_vr_data");
    double top = 1.45 * (data->GetMaximum() + data->GetBinError(data->GetMaximumBin()));
    noteFrame(canvas, 0, std::min(0.0, 1.2 * data->GetMinimum()), vrMax, top, "V_{r} [cm]", Form("Pairs / %.1f cm", vrMax / nBins));
    noteHist(mc, 1, false);
    mc->SetLineStyle(1);
    noteHist(data, 0, true);
    mc->Draw("HIST SAME");
    data->Draw("E1 SAME");
    noteCutLine(3, 0, 0.6 * top);
    noteCutLine(5, 0, 0.6 * top);
    TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 2, 0.93, 0.925);
    legend->AddEntry(data, "Data, sideband subtracted", "lep");
    legend->AddEntry(mc, "Embedding, weighted", "l");
    legend->Draw();
    noteLabel(coherent ? "Coherent #phi #rightarrow K^{+}K^{-}" : "Incoherent #phi #rightarrow K^{+}K^{-}", "All cuts except V_{r}");
    canvas->Print("vr_data_" + sample + ".pdf");
}
