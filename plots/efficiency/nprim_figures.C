// Run from plots/efficiency/:   root -l -b -q nprim_figures.C
//
// FIGURES OF THE N_prim = 2 CUT for the analysis note, in the note style.
// The cut "exactly two primary tracks in the event" also removes signal events that have a primary track on
// ANOTHER vertex of the event. Step 9 of the chain measures that loss with coherent rho0 -> pi+ pi- (loss_data)
// and compares it with the embedding (loss_embedding); the efficiency is multiplied by
//     f_Nprim = (1 - loss_data) / (1 - loss_embedding).
// This macro repeats the counting of plots/events/n_prim_cut/extra_vertex.C and of step 9 and shows where the
// extra primary tracks come from, for coherent rho (the sample of step 9) and for incoherent rho (where an
// additional, in-time loss is seen that is NOT corrected: those events are not exclusive).
//
// rho selection (as step 9): BBC veto (neither side), vr <= 5 cm, |vz + 5| <= 45 cm, both tracks nhits >= 20 and
// |nSigmaPion| < 3, 0.6 < M < 0.95 GeV/c^2, |y| < 1, pair at a 2-track vertex, at least one pion matched to the
// TOF (so the pair is in time). Coherent: pair pT < 0.1 GeV/c; incoherent: 0.3 < pair pT < 0.9 GeV/c.
// All distributions are ULS - LS.
//   pass = N_prim = 2 in the event,  fail = N_prim > 2
// Embedding selection (as step 9, per chain): the analysis cuts on the reconstructed pair without N_prim = 2 and
// without PID, both kaons on one stored vertex with exactly 2 primary tracks, no event weight.
//
// Writes, in this folder (coherent rho without suffix, incoherent rho with _incoherent):
//   nprim_extra_primaries(_incoherent).pdf   number of extra primary tracks in the event, N_prim - 2, of all selected pairs
//   nprim_vertex_dz(_incoherent).pdf         failing pairs whose vertex is not the highest-ranked one: z of the highest-ranked
//                               vertex minus z of the pair vertex, against what a second collision of the SAME
//                               bunch crossing would give (z2 - z1 with both from the in-time vz distribution)
//   nprim_extra_tof(_incoherent).pdf         extra in-time TOF hits (trigger TofMult minus the matched pions), pass and fail
//   nprim_tof_profile.pdf       mean extra in-time TOF hits against the number of extra primaries, coherent and incoherent
//                               rho, with the line expected if the extra primaries were in time (TOF efficiency x extra)
//   nprim_data_vs_embedding.pdf fraction of pairs with 0, 1 to 4, and 5 or more extra primaries: coherent rho data
//                               against the embedded phi of the two chains
//   nprim_figures.txt           the numbers, with loss_data and loss_embedding of the two chains
//
// Reads   ../../data/rho-pipi-mudst-pileup.root      trees uls_data, ls_data
//         ../../results/<sample>/output/nominal/nprim_factor/nprim_factor.root     f_nprim, loss_data, loss_embedding
//         ../../results/<sample>/output/mc_minitree/minitree.root                  tree mc
#include "../NoteStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include <cmath>
#include <cstdio>

void nprim_figures()
{
    setNoteStyle();
    FILE *out = fopen("nprim_figures.txt", "w");

    const double massMin = 0.6, massMax = 0.95; // GeV/c^2
    const double yMax = 1.0;
    const double nSigmaPionMax = 3;
    const int nHitsMin = 20;
    const double vzCentre = -5, vzHalfWidth = 45, vrMax = 5; // cm
    // the two rho regions
    const char *regionName[2] = {"coherent", "incoherent"};
    const char *regionSuffix[2] = {"", "_incoherent"};
    const double regionPtMin[2] = {-1, 0.3}, regionPtMax[2] = {0.1, 0.9}; // GeV/c
    const char *rhoLine[2] = {"ZDCMB, coherent #rho^{0}, ULS #minus LS", "ZDCMB, incoherent #rho^{0}, ULS #minus LS"};
    const char *tofLine = "#geq 1 TOF-matched pion";

    // Histograms per region, filled with +1 for unlike-sign and -1 for like-sign pairs
    gROOT->cd();
    const int nProfile = 8;
    double profileEdges[nProfile + 1] = {-0.5, 0.5, 2.5, 5.5, 10.5, 15.5, 20.5, 30.5, 50.5}; // extra primaries
    TH1D *extraPrimaries[2], *tofPass[2], *tofFail[2], *dz[2], *vzInTime[2], *sumN[2], *sumTof[2], *sumTof2[2];
    double nPass[2] = {0, 0}, nFail[2] = {0, 0}, nOneTof[2] = {0, 0}, nTwoTof[2] = {0, 0};
    for (int r = 0; r < 2; r++)
    {
        extraPrimaries[r] = new TH1D(Form("extra_primaries_%d", r), "", 41, -0.5, 40.5); // the last bin also holds everything above 40
        tofPass[r] = new TH1D(Form("tof_pass_%d", r), "", 23, -2.5, 20.5);
        tofFail[r] = new TH1D(Form("tof_fail_%d", r), "", 23, -2.5, 20.5);
        dz[r] = new TH1D(Form("dz_%d", r), "", 50, -250, 250);
        vzInTime[r] = new TH1D(Form("vz_in_time_%d", r), "", 250, -250, 250); // pair vz, both pions TOF-matched, no vz cut
        sumN[r] = new TH1D(Form("sum_n_%d", r), "", nProfile, profileEdges);
        sumTof[r] = new TH1D(Form("sum_tof_%d", r), "", nProfile, profileEdges);
        sumTof2[r] = new TH1D(Form("sum_tof2_%d", r), "", nProfile, profileEdges);
        extraPrimaries[r]->Sumw2();
        tofPass[r]->Sumw2();
        tofFail[r]->Sumw2();
        dz[r]->Sumw2();
    }

    TFile *file = TFile::Open("../../data/rho-pipi-mudst-pileup.root");
    const char *signName[2] = {"uls", "ls"};
    for (int sign = 0; sign < 2; sign++)
    {
        TString p = signName[sign];
        double fillWeight = sign == 0 ? 1 : -1;
        TTree *tree = (TTree *)file->Get(p + "_data");
        Double_t pt = 0, y = 0, mass = 0, vx = 0, vy = 0, vz = 0, nsp1 = 0, nsp2 = 0, eventVz = 0;
        UShort_t bbcEast = 0, bbcWest = 0, nhits1 = 0, nhits2 = 0, highest = 0, tofMult = 0;
        UInt_t nPrimary = 0;
        Int_t nTofMatched = 0;
        tree->SetBranchStatus("*", 0);
        const char *used[17] = {"_phi_pt", "_phi_rapidity", "_phi_mass", "_phi_vx", "_phi_vy", "_phi_vz", "_kaon1_nsigma_pion", "_kaon2_nsigma_pion", "_kaon1_nhits",
                                "_kaon2_nhits", "_pair_BBC_Veto_East", "_pair_BBC_Veto_West", "_pair_event_n_primary_tracks", "_pair_n_tof_matched", "_pair_is_highest_ranking",
                                "_pair_event_vz", "_pair_TofMult"};
        for (int i = 0; i < 17; i++) tree->SetBranchStatus(p + used[i], 1);
        tree->SetBranchAddress(p + "_phi_pt", &pt);
        tree->SetBranchAddress(p + "_phi_rapidity", &y);
        tree->SetBranchAddress(p + "_phi_mass", &mass);
        tree->SetBranchAddress(p + "_phi_vx", &vx);
        tree->SetBranchAddress(p + "_phi_vy", &vy);
        tree->SetBranchAddress(p + "_phi_vz", &vz);
        tree->SetBranchAddress(p + "_kaon1_nsigma_pion", &nsp1);
        tree->SetBranchAddress(p + "_kaon2_nsigma_pion", &nsp2);
        tree->SetBranchAddress(p + "_kaon1_nhits", &nhits1);
        tree->SetBranchAddress(p + "_kaon2_nhits", &nhits2);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_East", &bbcEast);
        tree->SetBranchAddress(p + "_pair_BBC_Veto_West", &bbcWest);
        tree->SetBranchAddress(p + "_pair_event_n_primary_tracks", &nPrimary);
        tree->SetBranchAddress(p + "_pair_n_tof_matched", &nTofMatched);
        tree->SetBranchAddress(p + "_pair_is_highest_ranking", &highest);
        tree->SetBranchAddress(p + "_pair_event_vz", &eventVz);
        tree->SetBranchAddress(p + "_pair_TofMult", &tofMult);

        for (Long64_t i = 0; i < tree->GetEntries(); i++)
        {
            tree->GetEntry(i);
            if (bbcEast != 0 || bbcWest != 0) continue;
            if (std::hypot(vx, vy) > vrMax) continue;
            if (nhits1 < nHitsMin || nhits2 < nHitsMin) continue;
            if (std::abs(nsp1) >= nSigmaPionMax || std::abs(nsp2) >= nSigmaPionMax) continue;
            if (mass <= massMin || mass >= massMax || std::abs(y) >= yMax) continue;
            int r = -1;
            if (pt < regionPtMax[0]) r = 0;
            if (pt > regionPtMin[1] && pt < regionPtMax[1]) r = 1;
            if (r < 0) continue;
            if (nTofMatched == 2) vzInTime[r]->Fill(vz, fillWeight);
            if (std::abs(vz - vzCentre) > vzHalfWidth || nTofMatched < 1) continue;

            int extra = (int)nPrimary - 2;
            int extraTof = (int)tofMult - nTofMatched;
            extraPrimaries[r]->Fill(std::min(extra, 40), fillWeight);
            if (nTofMatched == 1) nOneTof[r] += fillWeight;
            if (nTofMatched == 2) nTwoTof[r] += fillWeight;
            sumN[r]->Fill(std::min(extra, 50), fillWeight);
            sumTof[r]->Fill(std::min(extra, 50), fillWeight * extraTof);
            sumTof2[r]->Fill(std::min(extra, 50), fillWeight * extraTof * extraTof);
            if (extra == 0)
            {
                tofPass[r]->Fill(extraTof, fillWeight);
                nPass[r] += fillWeight;
            }
            else
            {
                tofFail[r]->Fill(extraTof, fillWeight);
                nFail[r] += fillWeight;
            }
            if (extra > 0 && !highest) dz[r]->Fill(eventVz - vz, fillWeight);
        }
    }
    file->Close();
    gROOT->cd();
    double loss[2];
    for (int r = 0; r < 2; r++)
    {
        loss[r] = nFail[r] / (nPass[r] + nFail[r]);
        fprintf(out, "%s rho, ULS - LS: pass %.0f, fail %.0f, loss = %.4f +- %.4f\n", regionName[r], nPass[r], nFail[r], loss[r], std::sqrt(loss[r] * (1 - loss[r]) / (nPass[r] + nFail[r])));
    }
    fprintf(out, "incoherent minus coherent rho loss: %.4f (in-time extra tracks of the event; not corrected)\n", loss[1] - loss[0]);

    // loss_data, loss_embedding and f_Nprim of the two chains
    for (int s = 0; s < 2; s++)
    {
        TFile *factorFile = TFile::Open(Form("../../results/%s/output/nominal/nprim_factor/nprim_factor.root", regionName[s]));
        fprintf(out, "%s chain: loss_data %.4f, loss_embedding %.4f, f_Nprim %.4f +- %.3f (assigned)\n", regionName[s], ((TParameter<double> *)factorFile->Get("loss_data"))->GetVal(),
                ((TParameter<double> *)factorFile->Get("loss_embedding"))->GetVal(), ((TParameter<double> *)factorFile->Get("f_nprim"))->GetVal(),
                ((TParameter<double> *)factorFile->Get("f_nprim_err"))->GetVal());
        factorFile->Close();
    }
    gROOT->cd();

    double epsTof[2]; // TOF matching efficiency of an in-time pion: N2 / (N1 + N2) = eps / (2 - eps)
    for (int r = 0; r < 2; r++)
    {
        double ratio = nTwoTof[r] / (nOneTof[r] + nTwoTof[r]);
        epsTof[r] = 2 * ratio / (1 + ratio);
        fprintf(out, "%s rho: pairs with one / two TOF-matched pions %.0f / %.0f, TOF matching efficiency per pion %.3f\n", regionName[r], nOneTof[r], nTwoTof[r], epsTof[r]);
    }

    for (int r = 0; r < 2; r++)
    {
        // ---------------------------------------------------------------------------------
        // nprim_extra_primaries(_incoherent).pdf
        // ---------------------------------------------------------------------------------
        {
            TH1D *fraction = (TH1D *)extraPrimaries[r]->Clone(Form("extra_fraction_%d", r));
            fraction->Scale(1.0 / (nPass[r] + nFail[r]));
            double extra1to5 = fraction->Integral(2, 6), extra6to20 = fraction->Integral(7, 21), extraAbove20 = fraction->Integral(22, 41);
            fprintf(out, "%s rho: fraction of pairs with 1-5 extra primaries %.4f, 6-20 %.4f, more than 20 %.4f\n", regionName[r], extra1to5, extra6to20, extraAbove20);
            TCanvas *c = noteCanvas(Form("c_extra_%d", r));
            c->SetLogy();
            noteFrame(c, -0.5, 2e-5, 40.5, 30, "Extra primary tracks in the event, N_{prim} #minus 2", "Fraction of pairs");
            noteHist(fraction, 0, true);
            fraction->SetMarkerSize(1.0);
            fraction->Draw("E1 SAME");
            noteLabel(rhoLine[r], tofLine);
            noteText(0.90, 0.915, Form("N_{prim} = 2: %.1f%%", 100 * nPass[r] / (nPass[r] + nFail[r])), 33);
            noteText(0.90, 0.915 - 0.050, Form("1 to 5 extra: %.1f%%", 100 * extra1to5), 33);
            noteText(0.90, 0.915 - 0.100, Form("6 to 20 extra: %.1f%%", 100 * extra6to20), 33);
            noteText(0.90, 0.915 - 0.150, Form("more than 20: %.1f%%", 100 * extraAbove20), 33);
            c->Print(Form("nprim_extra_primaries%s.pdf", regionSuffix[r]));
        }

        // ---------------------------------------------------------------------------------
        // nprim_vertex_dz(_incoherent).pdf: the same-crossing expectation is z2 - z1, z2 from the in-time vz shape
        // (coherent rho with two TOF-matched pions) and z1 from the same shape inside the vertex window, normalised
        // to the number of failing pairs
        // ---------------------------------------------------------------------------------
        {
            TH1D *sameCrossing = (TH1D *)dz[r]->Clone(Form("dz_same_crossing_%d", r));
            sameCrossing->Reset();
            for (int a = 1; a <= vzInTime[0]->GetNbinsX(); a++)
                for (int b = 1; b <= vzInTime[0]->GetNbinsX(); b++)
                {
                    double z1 = vzInTime[0]->GetBinCenter(a), z2 = vzInTime[0]->GetBinCenter(b);
                    if (std::abs(z1 - vzCentre) > vzHalfWidth) continue;
                    sameCrossing->Fill(z2 - z1, vzInTime[0]->GetBinContent(a) * vzInTime[0]->GetBinContent(b));
                }
            sameCrossing->Scale(dz[r]->Integral() / sameCrossing->Integral());
            for (int b = 1; b <= sameCrossing->GetNbinsX(); b++) sameCrossing->SetBinError(b, 0);
            fprintf(out, "%s rho: failing pairs, pair vertex not highest ranked: %.0f; rms of dz %.0f cm, same-crossing expectation %.0f cm\n", regionName[r], dz[r]->Integral(), dz[r]->GetRMS(),
                    sameCrossing->GetRMS());

            TCanvas *c = noteCanvas(Form("c_dz_%d", r));
            noteFrame(c, -250, 0, 250, 1.70 * std::max(dz[r]->GetMaximum(), sameCrossing->GetMaximum()), "z(highest-ranked vertex) #minus z(pair vertex) [cm]", "Pairs / 10 cm");
            noteHist(sameCrossing, 1, false);
            sameCrossing->SetLineStyle(1);
            sameCrossing->Draw("HIST SAME");
            noteHist(dz[r], 0, true);
            dz[r]->Draw("E1 SAME");
            noteLabel(rhoLine[r], tofLine, "N_{prim} > 2");
            TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(dz[r], "pair vertex not highest ranked", "lep");
            legend->AddEntry(sameCrossing, "second collision, same crossing", "l");
            legend->Draw();
            c->Print(Form("nprim_vertex_dz%s.pdf", regionSuffix[r]));
        }

        // ---------------------------------------------------------------------------------
        // nprim_extra_tof(_incoherent).pdf
        // ---------------------------------------------------------------------------------
        {
            int nBins = tofPass[r]->GetNbinsX(), bin1 = tofPass[r]->FindBin(1), bin5 = tofPass[r]->FindBin(5);
            double lowPass = tofPass[r]->Integral(0, bin1) / tofPass[r]->Integral(0, nBins + 1), lowFail = tofFail[r]->Integral(0, bin1) / tofFail[r]->Integral(0, nBins + 1);
            double highPass = tofPass[r]->Integral(bin5, nBins + 1) / tofPass[r]->Integral(0, nBins + 1), highFail = tofFail[r]->Integral(bin5, nBins + 1) / tofFail[r]->Integral(0, nBins + 1);
            fprintf(out, "%s rho: at most one extra in-time TOF hit: pass %.3f, fail %.3f; five or more: pass %.4f, fail %.4f\n", regionName[r], lowPass, lowFail, highPass, highFail);
            TH1D *pass = (TH1D *)tofPass[r]->Clone(Form("tof_pass_fraction_%d", r));
            TH1D *fail = (TH1D *)tofFail[r]->Clone(Form("tof_fail_fraction_%d", r));
            pass->Scale(1.0 / tofPass[r]->Integral(0, nBins + 1));
            fail->Scale(1.0 / tofFail[r]->Integral(0, nBins + 1));
            TCanvas *c = noteCanvas(Form("c_tof_%d", r));
            c->SetLogy();
            noteFrame(c, -2.5, 1e-5, 20.5, 80, "Extra in-time TOF hits (TofMult #minus matched pions)", "Fraction of pairs");
            noteHist(pass, 0, true);
            noteHist(fail, 2, true);
            fail->SetMarkerStyle(24);
            pass->Draw("E1 SAME");
            fail->Draw("E1 SAME");
            noteLabel(rhoLine[r], tofLine);
            TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 2, 0.93, 0.925);
            legend->AddEntry(pass, Form("N_{prim} = 2, #leq 1 extra hit: %.0f%%", 100 * lowPass), "lep");
            legend->AddEntry(fail, Form("N_{prim} > 2, #leq 1 extra hit: %.0f%%", 100 * lowFail), "lep");
            legend->Draw();
            c->Print(Form("nprim_extra_tof%s.pdf", regionSuffix[r]));
        }
    }

    // ---------------------------------------------------------------------------------
    // nprim_tof_profile.pdf: mean extra in-time TOF hits against the number of extra primaries.
    // If the extra primaries were in time, they would be matched to the TOF with the efficiency of a pion.
    // ---------------------------------------------------------------------------------
    {
        TCanvas *c = noteCanvas("c_profile");
        noteFrame(c, -0.5, -1, 50.5, 18, "Extra primary tracks in the event, N_{prim} #minus 2", "Mean extra in-time TOF hits");
        TF1 *inTime = new TF1("in_time", "[0]*x", 0, 50.5);
        inTime->SetParameter(0, epsTof[0]);
        noteFunction(inTime, 1, 2);
        inTime->Draw("SAME");
        TGraphErrors *profile[2];
        for (int r = 0; r < 2; r++)
        {
            profile[r] = new TGraphErrors();
            fprintf(out, "%s rho: mean extra in-time TOF hits per bin of extra primaries:", regionName[r]);
            for (int b = 1; b <= nProfile; b++)
            {
                double n = sumN[r]->GetBinContent(b);
                if (n <= 1) continue;
                double mean = sumTof[r]->GetBinContent(b) / n;
                double variance = std::max(0.0, sumTof2[r]->GetBinContent(b) / n - mean * mean);
                int point = profile[r]->GetN();
                double centre = 0.5 * (profileEdges[b - 1] + profileEdges[b]);
                profile[r]->SetPoint(point, centre + (r == 0 ? -0.4 : 0.4), mean);
                profile[r]->SetPointError(point, 0, std::sqrt(variance / n));
                fprintf(out, " %.2f", mean);
            }
            fprintf(out, "\n");
        }
        noteGraph(profile[0], 0);
        noteGraph(profile[1], 2);
        profile[1]->SetMarkerStyle(24);
        profile[0]->Draw("PZ SAME");
        profile[1]->Draw("PZ SAME");
        noteLabel("ZDCMB, #rho^{0}, ULS #minus LS", tofLine);
        TLegend *legend = noteLegend(0.56, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(profile[0], "coherent #rho^{0}", "lep");
        legend->AddEntry(profile[1], "incoherent #rho^{0}", "lep");
        legend->AddEntry(inTime, Form("if in time: %.2f #times extra", epsTof[0]), "l");
        legend->Draw();
        c->Print("nprim_tof_profile.pdf");
    }

    // ---------------------------------------------------------------------------------
    // nprim_data_vs_embedding.pdf: classes of extra primaries, coherent rho data against the embedded phi.
    // The UPCDst of the embedding does not store vertices with more than 4 tracks: an event with such a vertex
    // has at least 5 extra primaries, which is why the classes are 0, 1 to 4, and 5 or more.
    // ---------------------------------------------------------------------------------
    {
        double fractions[3][3], errors[3][3]; // [0 data, 1 coherent embedding, 2 incoherent embedding][class]
        double total = nPass[0] + nFail[0];
        double dataClass[3] = {extraPrimaries[0]->Integral(1, 1), extraPrimaries[0]->Integral(2, 5), extraPrimaries[0]->Integral(6, 41)};
        for (int k = 0; k < 3; k++)
        {
            fractions[0][k] = dataClass[k] / total;
            errors[0][k] = std::sqrt(fractions[0][k] * (1 - fractions[0][k]) / total);
        }
        for (int s = 0; s < 2; s++)
        {
            TFile *mcFile = TFile::Open(Form("../../results/%s/output/mc_minitree/minitree.root", regionName[s]));
            TTree *mc = (TTree *)mcFile->Get("mc");
            Int_t bbcEastMc, bbcWestMc, nPrimVertices, nStoredVertices, nPrimSum, rcBoth, rcSameVertex, rcChargePlus, rcChargeMinus, rcNHitsFitPlus, rcNHitsFitMinus, rcVtxNPrim;
            Float_t rcVx, rcVy, rcVz, rcPairPt, rcPairY;
            mc->SetBranchStatus("*", 0);
            const char *usedMc[17] = {"bbc_east", "bbc_west", "n_prim_vertices", "n_stored_vertices", "n_prim_sum", "rc_both", "rc_same_vertex", "rc_kp_charge", "rc_km_charge",
                                      "rc_kp_nhits_fit", "rc_km_nhits_fit", "rc_kp_vtx_nprim", "rc_kp_vx", "rc_kp_vy", "rc_kp_vz", "rc_pt", "rc_y"};
            for (int i = 0; i < 17; i++) mc->SetBranchStatus(usedMc[i], 1);
            mc->SetBranchAddress("bbc_east", &bbcEastMc);
            mc->SetBranchAddress("bbc_west", &bbcWestMc);
            mc->SetBranchAddress("n_prim_vertices", &nPrimVertices);
            mc->SetBranchAddress("n_stored_vertices", &nStoredVertices);
            mc->SetBranchAddress("n_prim_sum", &nPrimSum);
            mc->SetBranchAddress("rc_both", &rcBoth);
            mc->SetBranchAddress("rc_same_vertex", &rcSameVertex);
            mc->SetBranchAddress("rc_kp_charge", &rcChargePlus);
            mc->SetBranchAddress("rc_km_charge", &rcChargeMinus);
            mc->SetBranchAddress("rc_kp_nhits_fit", &rcNHitsFitPlus);
            mc->SetBranchAddress("rc_km_nhits_fit", &rcNHitsFitMinus);
            mc->SetBranchAddress("rc_kp_vtx_nprim", &rcVtxNPrim);
            mc->SetBranchAddress("rc_kp_vx", &rcVx);
            mc->SetBranchAddress("rc_kp_vy", &rcVy);
            mc->SetBranchAddress("rc_kp_vz", &rcVz);
            mc->SetBranchAddress("rc_pt", &rcPairPt);
            mc->SetBranchAddress("rc_y", &rcPairY);
            double nClass[3] = {0, 0, 0}, nAll = 0;
            for (Long64_t i = 0; i < mc->GetEntries(); i++)
            {
                mc->GetEntry(i);
                if (rcBoth != 1 || rcSameVertex != 1) continue;
                // BBC veto of the zero-bias event: coherent neither side, incoherent not both sides
                if (s == 0 && (bbcEastMc != 0 || bbcWestMc != 0)) continue;
                if (s == 1 && (bbcEastMc != 0 && bbcWestMc != 0)) continue;
                if (rcChargePlus * rcChargeMinus >= 0) continue;
                if (rcNHitsFitPlus < nHitsMin + 1 || rcNHitsFitMinus < nHitsMin + 1) continue;
                if (rcVtxNPrim == -999) continue;
                if (std::abs(rcVz - vzCentre) > vzHalfWidth) continue;
                if (std::hypot(rcVx, rcVy) > vrMax) continue;
                if (std::abs(rcPairY) >= 0.5) continue;
                if (s == 0 && rcPairPt > 0.1) continue;
                if (s == 1 && (rcPairPt <= 0.3 || rcPairPt >= 0.9)) continue;
                if (rcVtxNPrim > 2) continue; // a pair at a 2-track vertex, as the rho pairs
                nAll++;
                bool unstoredVertex = (nPrimVertices != nStoredVertices);
                int extra = nPrimSum - 2;
                if (extra == 0 && !unstoredVertex) nClass[0]++;
                else if (extra <= 4 && !unstoredVertex) nClass[1]++;
                else nClass[2]++;
            }
            mcFile->Close();
            gROOT->cd();
            for (int k = 0; k < 3; k++)
            {
                fractions[s + 1][k] = nClass[k] / nAll;
                errors[s + 1][k] = std::sqrt(fractions[s + 1][k] * (1 - fractions[s + 1][k]) / nAll);
            }
            fprintf(out, "%s embedding: pairs at a 2-track vertex %.0f, failing N_prim = 2: %.0f (loss %.4f)\n", regionName[s], nAll, nClass[1] + nClass[2], (nClass[1] + nClass[2]) / nAll);
        }
        const char *who[3] = {"coherent rho data", "coherent phi embedding", "incoherent phi embedding"};
        for (int k = 0; k < 3; k++) fprintf(out, "%-26s extra primaries 0: %.4f, 1 to 4: %.4f, 5 or more: %.4f\n", who[k], fractions[k][0], fractions[k][1], fractions[k][2]);

        TCanvas *c = noteCanvas("c_data_embedding");
        c->SetLogy();
        TH1F *frame = new TH1F("frame_classes", "", 3, 0, 3);
        const char *classLabel[3] = {"0", "1 to 4", "5 or more"};
        for (int k = 0; k < 3; k++) frame->GetXaxis()->SetBinLabel(k + 1, classLabel[k]);
        noteAxis(frame->GetXaxis());
        noteAxis(frame->GetYaxis());
        frame->GetXaxis()->SetLabelSize(0.055);
        frame->GetXaxis()->SetTitle("Extra primary tracks in the event");
        frame->GetYaxis()->SetTitle("Fraction of pairs");
        frame->GetXaxis()->SetTitleOffset(1.15);
        frame->GetYaxis()->SetTitleOffset(1.40);
        frame->SetMinimum(0.01);
        frame->SetMaximum(20);
        frame->Draw("AXIS");
        TGraphErrors *graph[3];
        double shift[3] = {-0.15, 0, 0.15};
        for (int g = 0; g < 3; g++)
        {
            graph[g] = new TGraphErrors();
            for (int k = 0; k < 3; k++)
            {
                graph[g]->SetPoint(k, k + 0.5 + shift[g], fractions[g][k]);
                graph[g]->SetPointError(k, 0, errors[g][k]);
            }
        }
        noteGraph(graph[0], 0);
        noteGraph(graph[1], 2);
        graph[1]->SetMarkerStyle(24);
        noteGraph(graph[2], 3);
        graph[2]->SetMarkerStyle(25);
        for (int g = 0; g < 3; g++) graph[g]->Draw("PZ SAME");
        noteLabel("ZDCMB", "2-track vertex");
        TLegend *legend = noteLegend(0.50, 0.925 - 0.051 * 3, 0.93, 0.925);
        legend->AddEntry(graph[0], Form("coherent #rho^{0}, data: loss %.1f%%", 100 * (1 - fractions[0][0])), "lep");
        legend->AddEntry(graph[1], Form("coherent #phi, embedding: %.1f%%", 100 * (1 - fractions[1][0])), "lep");
        legend->AddEntry(graph[2], Form("incoherent #phi, embedding: %.1f%%", 100 * (1 - fractions[2][0])), "lep");
        legend->Draw();
        c->Print("nprim_data_vs_embedding.pdf");
    }
    fclose(out);
}
