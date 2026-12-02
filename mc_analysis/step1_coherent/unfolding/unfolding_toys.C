// From step1_coherent/unfolding/: root -l -b -q unfolding_toys.C
// A (even source entries) unfolds independent B (odd entries) at the data statistics.
// Output: toys/unfolding_toys.root, .txt, and one PDF/PNG for pT and one for y.
#include "unfolding.C"  // use the production unfoldWithJacobian exactly as run on data
#include "TRandom3.h"
#include "TParameter.h"
#include "TTree.h"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

void unfolding_toys(int nToys = 10000, int nIter = 3, unsigned seed = 42)
{
    // Fixed seed, fitted background ratio and A response. Each projection is a separate ensemble.
    if (nToys < 2 || nIter < 1 || seed == 0) {
        std::printf("Use at least two toys, one iteration, and a nonzero seed.\n");
        return;
    }
    const char *obs[] = {"pt", "y"};
    const char *model[] = {"rho_best", "phi_best"};
    const char *axis[] = {"Pair p_{T} (GeV/c)", "Pair rapidity"};
    TFile samples("../folding/folding_samples.root", "READ");
    TFile embedding("../../efficiencies/minitree/minitree.root", "READ");
    TFile data("../../../data_analysis/intime_coherent.root", "READ");
    TFile yields("../../../data_analysis/mass_fit_yield/output_2d/coherent/yield_2d_coherent.root", "READ");
    TTree *mc = embedding.Get<TTree>("mc");
    TTree *uls = data.Get<TTree>("uls");
    auto *ratio = yields.Get<TParameter<double>>("R_exppower");
    if (!mc || !uls || !ratio) { std::printf("Missing MC, ULS data, or mass-fit ratio.\n"); return; }
    const double R = ratio->GetVal();
    TRandom3 random(seed);

    // Saved split-sample histograms contain pairs inside truth acceptance.
    TH2D *response[2], *countsA[2];
    TH1D *priorA[2], *genB[2][2], *recB[2][2];
    double slopes[2];
    for (int m = 0; m < 2; ++m) {
        auto *slope = samples.Get<TParameter<double>>(Form("slopeB_%s", model[m]));
        if (!slope) { std::printf("Missing B slope %s.\n", model[m]); return; }
        slopes[m] = slope->GetVal();
    }
    for (int p = 0; p < 2; ++p) {
        TDirectory *dir = p == 0 ? static_cast<TDirectory *>(&samples) : samples.GetDirectory("rapidity");
        if (!dir) { std::printf("Missing split-sample %s directory.\n", obs[p]); return; }
        auto *slopeA = dir->Get<TParameter<double>>("slopeA");
        response[p] = dir->Get<TH2D>("hResponseA");
        countsA[p] = dir->Get<TH2D>("hCountsA");
        priorA[p] = dir->Get<TH1D>("hGenA");
        if (!slopeA || std::abs(slopeA->GetVal() - slopes[0]) > 1e-8 || !response[p] || !countsA[p] || !priorA[p]) {
            std::printf("Missing nominal rho response or inconsistent A slope for %s.\n", obs[p]); return;
        }
        for (int m = 0; m < 2; ++m) {
            genB[p][m] = dir->Get<TH1D>(Form("hGenB_%s", model[m]));
            recB[p][m] = dir->Get<TH1D>(Form("hRecB_%s", model[m]));
            if (!genB[p][m] || !recB[p][m]) { std::printf("Missing B histograms for %s %s.\n", obs[p], model[m]); return; }
        }
    }

    // Read selected feed-in directly from each MC half. These pairs are absent from hCountsA and hRecB.
    Long64_t sourceEntry;
    Int_t sample, both, same, vertexTracks, primaryTracks, vertices, stored, east, west, hitsPlus, hitsMinus;
    Float_t eventWeight, genPt, genY, genVz, rcPt, rcY, mass, vx, vy, vz;
    mc->SetBranchStatus("*", 0);
    for (const char *branch : {"entry","sample","w","mc_pt","mc_y","mc_vz","rc_pt","rc_y","rc_mass",
                               "rc_both","rc_same_vertex","rc_kp_vtx_nprim","n_prim_sum","n_prim_vertices",
                               "n_stored_vertices","bbc_east","bbc_west","rc_kp_nhits_fit","rc_km_nhits_fit",
                               "rc_kp_vx","rc_kp_vy","rc_kp_vz"}) mc->SetBranchStatus(branch, 1);
    mc->SetBranchAddress("entry", &sourceEntry);
    mc->SetBranchAddress("sample", &sample);
    mc->SetBranchAddress("w", &eventWeight);
    mc->SetBranchAddress("mc_pt", &genPt);
    mc->SetBranchAddress("mc_y", &genY);
    mc->SetBranchAddress("mc_vz", &genVz);
    mc->SetBranchAddress("rc_pt", &rcPt);
    mc->SetBranchAddress("rc_y", &rcY);
    mc->SetBranchAddress("rc_mass", &mass);
    mc->SetBranchAddress("rc_both", &both);
    mc->SetBranchAddress("rc_same_vertex", &same);
    mc->SetBranchAddress("rc_kp_vtx_nprim", &vertexTracks);
    mc->SetBranchAddress("n_prim_sum", &primaryTracks);
    mc->SetBranchAddress("n_prim_vertices", &vertices);
    mc->SetBranchAddress("n_stored_vertices", &stored);
    mc->SetBranchAddress("bbc_east", &east);
    mc->SetBranchAddress("bbc_west", &west);
    mc->SetBranchAddress("rc_kp_nhits_fit", &hitsPlus);
    mc->SetBranchAddress("rc_km_nhits_fit", &hitsMinus);
    mc->SetBranchAddress("rc_kp_vx", &vx);
    mc->SetBranchAddress("rc_kp_vy", &vy);
    mc->SetBranchAddress("rc_kp_vz", &vz);
    double feedA[2][10] = {}, feedB[2][2][10] = {};
    for (Long64_t entry = 0; entry < mc->GetEntries(); ++entry) {
        mc->GetEntry(entry);
        if (sample != 0 || !both || !same || vertexTracks != 2 || primaryTracks != 2 || vertices != stored) continue;
        if (east || west || std::abs(vz + 5) > 45 || std::hypot(vx,vy) > 5) continue;
        if (hitsPlus < 21 || hitsMinus < 21 || std::abs(rcY) >= 0.5 || rcPt > 0.1 || mass <= 1.00 || mass >= 1.04) continue;
        const double pt = genPt;
        const double common = eventWeight * pt * (1 - 0.914 * std::exp(-pt*pt / (2*0.02053*0.02053)));
        for (int p = 0; p < 2; ++p) {
            bool inside = std::abs(genVz + 5) <= 45 && (p == 0 ? std::abs(genY) < 0.5 : genPt <= 0.1);
            if (inside) continue;
            int i = response[p]->GetXaxis()->FindFixBin(p == 0 ? rcPt : rcY);
            if (i < 1 || i > response[p]->GetNbinsX()) continue;
            if (sourceEntry % 2 == 0) feedA[p][i] += common * std::exp(-slopes[0]*pt*pt);
            else for (int m = 0; m < 2; ++m) feedB[p][m][i] += common * std::exp(-slopes[m]*pt*pt);
        }
    }

    // Toy data draw their pileup weights from separate ULS window and sideband pools.
    Double_t pairPt, pairY, w;
    Int_t inWindow;
    uls->SetBranchAddress("pair_pt", &pairPt);
    uls->SetBranchAddress("pair_y", &pairY);
    uls->SetBranchAddress("w", &w);
    uls->SetBranchAddress("in_window", &inWindow);
    gSystem->mkdir("toys", true);
    TFile output("toys/unfolding_toys.root","RECREATE");
    std::ofstream report("toys/unfolding_toys.txt");
    if (output.IsZombie() || !report) return;
    TParameter<int>("nToys",nToys).Write();
    TParameter<int>("iterations",nIter).Write();
    TParameter<Long64_t>("seed",seed).Write();
    TParameter<double>("backgroundRatio",R).Write();
    TParameter<double>("slopeA",slopes[0]).Write();
    report << std::fixed << std::setprecision(4) << "Toys per case " << nToys << ", iterations " << nIter
           << ", seed " << seed << ", fixed R " << R << "\n"
           << "Fixed A response and feed-in, odd B inclusive reconstructed signal. Window and sideband weight pools come from ULS data.\n"
           << "Bias and RMS use successful toys. Coverage counts failures as uncovered. Errors on coverage are toy counting statistics.\n";

    for (int p = 0; p < 2; ++p) {
        // Match the observed data normalization and background in this reconstructed projection.
        const int nb = response[p]->GetNbinsX();
        const int fidStart = (p == 0 ? 1 : 2);
        const double *edges = response[p]->GetXaxis()->GetXbins()->GetArray();
        double winSum[10] = {}, outSum[10] = {}, signalTotal = 0;
        std::vector<double> winWeights[10], outWeights[10];
        for (Long64_t entry = 0; entry < uls->GetEntries(); ++entry) {
            uls->GetEntry(entry);
            int i = response[p]->GetXaxis()->FindFixBin(p == 0 ? pairPt : pairY);
            if (i < 1 || i > nb) continue;
            if (inWindow) { winWeights[i].push_back(w); winSum[i] += w; }
            else { outWeights[i].push_back(w); outSum[i] += w; }
        }
        for (int i = 1; i <= nb; ++i) {
            if (winSum[i] <= 0) { std::printf("No window weight pool in %s bin %d.\n",obs[p],i); return; }
            signalTotal += winSum[i] - R*outSum[i];
        }

        // Four panels compare mean bias, spread, pull width and interval coverage.
        TCanvas canvas(Form("c_%s",obs[p]),"Coherent data-sized closure",1100,790);
        canvas.Divide(2,2);
        TDirectory *projDir = output.mkdir(obs[p]);
        TH1D *plots[2][4];
        for (int m = 0; m < 2; ++m) {
            TDirectory *dir = projDir->mkdir(model[m]);
            dir->cd();
            double allB = recB[p][m]->Integral();
            for (int i = 1; i <= nb; ++i) allB += feedB[p][m][i];
            const double scale = signalTotal / allB;
            double truth[10] = {}, keep[10] = {}, muWin[10] = {};
            TH1D input("toyInput","",nb,edges);
            input.SetDirectory(nullptr);
            input.Sumw2();
            TH1D target("truth","Scaled B truth",nb,edges);
            TH1D retention("keepA","A in-acceptance fraction",nb,edges);
            TH1D expected("expectedReco","Inclusive reconstructed B signal",nb,edges);
            TH1D rawWindow("expectedWindowCount","Expected raw window count",nb,edges);
            TH1D rawOutside("expectedOutsideCount","Expected raw outside count",nb,edges);
            for (int i = 1; i <= nb; ++i) {
                // Set the truth and reco expectations with the SAME B normalization.
                truth[i] = scale * genB[p][m]->GetBinContent(fidStart+i-1);
                double signal = scale * (recB[p][m]->GetBinContent(i) + feedB[p][m][i]);
                double insideA = countsA[p]->Integral(i,i,1,countsA[p]->GetNbinsY());
                keep[i] = insideA / (insideA + feedA[p][i]);
                double meanWeight = winSum[i] / winWeights[i].size();
                muWin[i] = (signal + R*outSum[i]) / meanWeight;
                target.SetBinContent(i,truth[i]);
                retention.SetBinContent(i,keep[i]);
                expected.SetBinContent(i,signal);
                rawWindow.SetBinContent(i,muWin[i]);
                rawOutside.SetBinContent(i,outWeights[i].size());
            }
            target.Write(); retention.Write(); expected.Write(); rawWindow.Write(); rawOutside.Write();
            TParameter<double>("scaleB",scale).Write();
            TParameter<double>("slopeB",slopes[m]).Write();

            // Keep every draw. Status 0 = valid, 1 = negative input, 2 = invalid estimate/error.
            TTree toys("toys","Data-sized pseudo-experiments");
            int status, windowCount, outsideCount;
            double measured[10], measuredError[10], estimate[10], error[10];
            toys.Branch("status",&status);
            toys.Branch("windowCount",&windowCount);
            toys.Branch("outsideCount",&outsideCount);
            toys.Branch("input",&measured[1],Form("input[%d]/D",nb));
            toys.Branch("inputError",&measuredError[1],Form("inputError[%d]/D",nb));
            toys.Branch("unfolded",&estimate[1],Form("unfolded[%d]/D",nb));
            toys.Branch("error",&error[1],Form("error[%d]/D",nb));
            int used = 0, negative = 0, failed = 0, covered[10] = {};
            double sum[10] = {}, sum2[10] = {}, error2[10] = {}, pullSum[10] = {}, pull2[10] = {};
            for (int toy = 0; toy < nToys; ++toy) {
                status = 0; windowCount = 0; outsideCount = 0;
                for (int i = 1; i <= nb; ++i) {
                    // Independent Poisson pair counts; each sampled weight contributes w^2 to the variance.
                    int nw = random.Poisson(muWin[i]);
                    int no = random.Poisson(outWeights[i].size());
                    windowCount += nw; outsideCount += no;
                    double win = 0, out = 0, win2 = 0, out2 = 0;
                    for (int k = 0; k < nw; ++k) {
                        double weight = winWeights[i][random.Integer(winWeights[i].size())];
                        win += weight; win2 += weight*weight;
                    }
                    for (int k = 0; k < no; ++k) {
                        double weight = outWeights[i][random.Integer(outWeights[i].size())];
                        out += weight; out2 += weight*weight;
                    }
                    measured[i] = keep[i] * (win - R*out);
                    measuredError[i] = keep[i] * std::sqrt(win2 + R*R*out2);
                    input.SetBinContent(i,measured[i]);
                    input.SetBinError(i,measuredError[i]);
                    estimate[i] = error[i] = std::numeric_limits<double>::quiet_NaN();
                    if (measured[i] < 0) status = 1;
                }

                // Run the same iterative update and data Jacobian used by unfolding.C.
                if (status == 0) {
                    double folded[10] = {}, cov[10][10] = {};
                    unfoldWithJacobian(&input,response[p],priorA[p],fidStart,nIter,estimate,folded,cov);
                    for (int i = 1; i <= nb; ++i) {
                        error[i] = std::sqrt(cov[i][i]);
                        if (!std::isfinite(estimate[i]) || !std::isfinite(error[i]) || error[i] <= 0) status = 2;
                    }
                }
                toys.Fill();
                if (status == 1) { ++negative; continue; }
                if (status == 2) { ++failed; continue; }

                // Count whether the reported one-standard-error interval contains the fixed truth.
                ++used;
                for (int i = 1; i <= nb; ++i) {
                    double diff = estimate[i]-truth[i], pull = diff/error[i];
                    sum[i] += diff; sum2[i] += diff*diff; error2[i] += error[i]*error[i];
                    pullSum[i] += pull; pull2[i] += pull*pull;
                    if (std::abs(diff) <= error[i]) ++covered[i];
                }
            }
            toys.Write();
            if (used < 2) { std::printf("Too few valid toys in %s/%s.\n",obs[p],model[m]); return; }

            // Report the empirical standard deviation and the RMS of the Jacobian errors in pairs.
            const char *keys[] = {"biasOverSpread","errorOverSpread","pullWidth","coverage"};
            const char *titles[] = {"Mean bias / toy spread","RMS reported error / toy spread","Pull width","Coverage (%)"};
            for (int k = 0; k < 4; ++k) {
                plots[m][k] = new TH1D(keys[k],Form("%s;%s;%s",titles[k],axis[p],titles[k]),nb,edges);
                plots[m][k]->SetDirectory(nullptr);
                plots[m][k]->Sumw2();
            }
            report << "\n" << obs[p] << "  A=rho, B=" << model[m] << "  valid " << used
                   << "  negative " << negative << "  invalid " << failed << "\n"
                   << "Expected weighted signal " << expected.Integral() << ", expected raw window "
                   << rawWindow.Integral() << ", expected raw sideband " << rawOutside.Integral() << "\n"
                   << "bin_low bin_high  target  mean  bias  toy_spread  rms_reported_error  pull_mean  pull_width  coverage_all(%)  coverage_err(pp)\n";
            for (int i = 1; i <= nb; ++i) {
                double bias = sum[i]/used, pullMean = pullSum[i]/used;
                double spread = std::sqrt(std::max(0.,(sum2[i]-used*bias*bias)/(used-1)));
                if (spread <= 0) { std::printf("Zero toy spread in %s/%s bin %d.\n",obs[p],model[m],i); return; }
                double reported = std::sqrt(error2[i]/used);
                double pullWidth = std::sqrt(std::max(0.,(pull2[i]-used*pullMean*pullMean)/(used-1)));
                double coverage = double(covered[i])/nToys, coverageErr = std::sqrt(coverage*(1-coverage)/nToys);
                plots[m][0]->SetBinContent(i,bias/spread);
                plots[m][0]->SetBinError(i,1/std::sqrt(double(used)));
                plots[m][1]->SetBinContent(i,reported/spread);
                plots[m][2]->SetBinContent(i,pullWidth);
                plots[m][3]->SetBinContent(i,100*coverage);
                plots[m][3]->SetBinError(i,100*coverageErr);
                report << edges[i-1] << " " << edges[i] << "  " << truth[i] << "  " << truth[i]+bias
                       << "  " << bias << "  " << spread << "  " << reported << "  " << pullMean << "  "
                       << pullWidth << "  " << 100*coverage << "  " << 100*coverageErr << "\n";
            }
            for (int k = 0; k < 4; ++k) plots[m][k]->Write();
        }

        // Offset the two markers slightly within each bin. Dashed lines show the reference values.
        const double reference[] = {0,1,1,68.27};
        for (int k = 0; k < 4; ++k) {
            canvas.cd(k+1)->SetLeftMargin(0.15);
            TH1D *frame = plots[0][k];
            double low = reference[k], high = reference[k];
            for (int m = 0; m < 2; ++m) for (int i = 1; i <= nb; ++i) {
                low = std::min(low,plots[m][k]->GetBinContent(i)-plots[m][k]->GetBinError(i));
                high = std::max(high,plots[m][k]->GetBinContent(i)+plots[m][k]->GetBinError(i));
            }
            double margin = std::max(0.02,0.3*(high-low));
            frame->SetMinimum(k == 1 ? 0. : low-margin);
            frame->SetMaximum(k == 1 ? 1.4*high : high+2*margin);
            frame->SetStats(false);
            frame->DrawCopy("AXIS");
            TLine ref(edges[0],reference[k],edges[nb],reference[k]); ref.SetLineStyle(2); ref.DrawClone();
            TLegend legend(0.18,0.80,0.82,0.88);
            legend.SetNColumns(2); legend.SetBorderSize(0); legend.SetFillStyle(0); legend.SetTextSize(0.039);
            for (int m = 0; m < 2; ++m) {
                TGraphErrors points(nb);
                points.SetMarkerStyle(m == 0 ? 20 : 25);
                points.SetMarkerColor(m == 0 ? kBlue+2 : kRed+1);
                points.SetLineColor(points.GetMarkerColor());
                for (int i = 1; i <= nb; ++i) {
                    double dx = (m == 0 ? -0.06 : 0.06) * frame->GetBinWidth(i);
                    points.SetPoint(i-1,frame->GetBinCenter(i)+dx,plots[m][k]->GetBinContent(i));
                    points.SetPointError(i-1,0,plots[m][k]->GetBinError(i));
                }
                auto *drawn = points.DrawClone("P SAME");
                legend.AddEntry(drawn,m == 0 ? "B: #rho slope" : "B: #phi slope","p");
            }
            legend.DrawClone();
        }
        // Identify the observable and unfolding settings on the exported page.
        canvas.cd();
        TLatex heading;
        heading.SetNDC(); heading.SetTextAlign(22); heading.SetTextSize(0.025);
        heading.DrawLatex(0.5,0.982,Form("Coherent %s closure, #rho response, %d iterations",obs[p],nIter));
        canvas.Print(Form("toys/unfolding_toys_%s.pdf",obs[p]));
        canvas.Print(Form("toys/unfolding_toys_%s.png",obs[p]));
        for (int m = 0; m < 2; ++m) for (int k = 0; k < 4; ++k) delete plots[m][k];
    }
    output.Close();
    std::printf("Saved coherent data-sized closure results in toys/\n");
}
