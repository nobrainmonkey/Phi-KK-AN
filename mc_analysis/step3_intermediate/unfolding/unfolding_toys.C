// From unfolding/: root -l -b -q unfolding_toys.C
// Adapted from step1_coherent/unfolding/unfolding_toys.C. Pair pT only.
// Fixed step 5 R in the toys as in the reference. Use the stored PID-weighted
// feed-in of each half, so the full minitree does not need a second pass.
#include "unfolding.C"  // use the production unfoldWithJacobian exactly as run on data
#include "TRandom3.h"
#include "TParameter.h"
#include "TTree.h"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

void runPtToys(TString variation, int a, int nToys, int nIter, unsigned seed, bool bestB=false)
{
    // Fixed seed, fitted background ratio and A response. Each projection is a separate ensemble.
    if (nToys < 2 || nIter < 1 || seed == 0) {
        std::printf("Use at least two toys, one iteration, and a nonzero seed.\n");
        return;
    }
    const char *model[] = {"combined",bestB?"best_b":"flat"};
    TString path = variation == "nominal" ? "" : "equal_pt2/";
    TString targetDir = path + (bestB ? "toys/best_b_response/" : a ? "toys/flat_response/" : "toys/");
    TString inputDir = "../../../results/intermediate/output/"+variation+"/";
    TFile samples("../folding/"+path+(bestB?"folding_samples_best_b.root":"folding_samples.root"));
    TFile data(inputDir+"data_skim/skim.root");
    TFile yields(inputDir+"yield_2d/yield_2d.root");
    TTree *uls = data.Get<TTree>("uls");
    auto ratio = yields.Get<TParameter<double>>("R_nominal");
    if (!uls || !ratio) throw std::runtime_error("Missing ULS or ratio");
    const double R = ratio->GetVal();
    TRandom3 random(seed);
    auto dirA = a ? samples.GetDirectory(bestB?"best_b_response":"flat_response") : (TDirectory*)&samples;
    if(!dirA) throw std::runtime_error("Missing toy response");
    auto response = dirA->Get<TH2D>("hResponseA");
    auto countsA = dirA->Get<TH2D>("hCountsA");
    auto priorA = dirA->Get<TH1D>("hGenA");
    auto feedA = dirA->Get<TH1D>("hFeedA");
    TH1D *genB[2], *recB[2], *feedB[2];
    for(int m=0;m<2;m++) {
        genB[m]=samples.Get<TH1D>(Form("hGenB_%s",model[m]));
        recB[m]=samples.Get<TH1D>(Form("hRecB_%s",model[m]));
        feedB[m]=samples.Get<TH1D>(Form("hFeedB_%s",model[m]));
        if(!response || !countsA || !priorA || !feedA || !genB[m] || !recB[m] || !feedB[m])
            throw std::runtime_error("Missing split sample");
    }
    // Toy data draw their pileup weights from separate ULS window and sideband pools.
    Double_t pairPt, w;
    Int_t inWindow;
    uls->SetBranchAddress("pair_pt", &pairPt);
    uls->SetBranchAddress("w", &w);
    uls->SetBranchAddress("in_window", &inWindow);
    gSystem->mkdir(targetDir, true);
    TFile output(targetDir+"unfolding_toys.root","RECREATE");
    std::ofstream report((targetDir+"unfolding_toys.txt").Data());
    if (output.IsZombie() || !report) return;
    TParameter<int>("nToys",nToys).Write();
    TParameter<int>("iterations",nIter).Write();
    TParameter<Long64_t>("seed",seed).Write();
    TParameter<double>("backgroundRatio",R).Write();
    report << std::fixed << std::setprecision(4) << "Toys per case " << nToys << ", iterations " << nIter
           << ", seed " << seed << ", fixed R " << R << "\n"
           << "Fixed A response and feed-in, odd B inclusive reconstructed signal. Window and sideband weight pools come from ULS data.\n"
           << "Bias and RMS use successful toys. Coverage counts failures as uncovered. Errors on coverage are toy counting statistics.\n";

    {
        // Match the observed data normalization and background in this reconstructed projection.
        const int nb = response->GetNbinsX();
        const int fidStart = 2;
        const double *edges = response->GetXaxis()->GetXbins()->GetArray();
        double winSum[10] = {}, outSum[10] = {}, signalTotal = 0;
        std::vector<double> winWeights[10], outWeights[10];
        for (Long64_t entry = 0; entry < uls->GetEntries(); ++entry) {
            uls->GetEntry(entry);
            int i = response->GetXaxis()->FindFixBin(std::nextafter(pairPt,0.));
            if (i < 1 || i > nb) continue;
            if (inWindow) { winWeights[i].push_back(w); winSum[i] += w; }
            else { outWeights[i].push_back(w); outSum[i] += w; }
        }
        for (int i = 1; i <= nb; ++i) {
            if (winSum[i] <= 0) { std::printf("No window weight pool in %s bin %d.\n","pt",i); return; }
            signalTotal += winSum[i] - R*outSum[i];
        }

        // Four panels compare mean bias, spread, pull width and interval coverage.
        TCanvas canvas(Form("c_%s","pt"),"Intermediate data-sized closure",1100,790);
        canvas.Divide(2,2,.01,.027);
        TDirectory *projDir = output.mkdir("pt");
        TH1D *plots[2][4];
        for (int m = 0; m < 2; ++m) {
            TDirectory *dir = projDir->mkdir(model[m]);
            dir->cd();
            double allB = recB[m]->Integral();
            for (int i = 1; i <= nb; ++i) allB += feedB[m]->GetBinContent(i);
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
                truth[i] = scale * genB[m]->GetBinContent(fidStart+i-1);
                double signal = scale * (recB[m]->GetBinContent(i) + feedB[m]->GetBinContent(i));
                double insideA = countsA->Integral(i,i,1,countsA->GetNbinsY());
                keep[i] = insideA / (insideA + feedA->GetBinContent(i));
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
                    double folded[10] = {}, cov[12][12] = {};
                    unfoldWithJacobian(&input,response,priorA,fidStart,nIter,estimate,folded,cov);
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
            if (used < 2) { std::printf("Too few valid toys in %s/%s.\n","pt",model[m]); return; }

            // Report the empirical standard deviation and the RMS of the Jacobian errors in pairs.
            const char *keys[] = {"biasOverSpread","errorOverSpread","pullWidth","coverage"};
            const char *titles[] = {"Mean bias / toy spread","RMS reported error / toy spread","Pull width","Coverage (%)"};
            for (int k = 0; k < 4; ++k) {
                plots[m][k] = new TH1D(keys[k],Form("%s;%s;%s",titles[k],"Pair p_{T} (GeV/c)",titles[k]),nb,edges);
                plots[m][k]->SetDirectory(nullptr);
                plots[m][k]->Sumw2();
            }
            report << "\n" << "pt" << "  A=" << model[a] << ", B=" << model[m] << "  valid " << used
                   << "  negative " << negative << "  invalid " << failed << "\n"
                   << "Expected weighted signal " << expected.Integral() << ", expected raw window "
                   << rawWindow.Integral() << ", expected raw sideband " << rawOutside.Integral() << "\n"
                   << "bin_low bin_high  target  mean  bias  toy_spread  rms_reported_error  pull_mean  pull_width  coverage_all(%)  coverage_err(pp)\n";
            for (int i = 1; i <= nb; ++i) {
                double bias = sum[i]/used, pullMean = pullSum[i]/used;
                double spread = std::sqrt(std::max(0.,(sum2[i]-used*bias*bias)/(used-1)));
                if (spread <= 0) { std::printf("Zero toy spread in %s/%s bin %d.\n","pt",model[m],i); return; }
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
                legend.AddEntry(drawn,m == 0 ? "Test: combined" : bestB?"Test: scan minimum":"Test: flat p_{T}","p");
            }
            legend.DrawClone();
        }
        // Identify the observable and unfolding settings on the exported page.
        canvas.cd();
        TLatex heading;
        heading.SetNDC(); heading.SetTextAlign(22); heading.SetTextSize(0.025);
        heading.DrawLatex(0.5,0.986,Form("Pair p_{T} toys, %s response and prior, %d iteration%s", model[a],nIter,nIter==1?"":"s"));
        canvas.Print(targetDir+"unfolding_toys_pt.pdf");
        canvas.Print(targetDir+"unfolding_toys_pt.png");
        for (int m = 0; m < 2; ++m) for (int k = 0; k < 4; ++k) delete plots[m][k];
    }
    output.Close();
    std::printf("Saved data-sized closure results in %s\n",targetDir.Data());
}

void unfolding_toys(int nToys=10000, int nIter=Intermediate::iterations, unsigned seed=42, bool bestB=false)
{
    // Same pseudo-experiment draws for each A response at a given binning.
    for(TString v: {"nominal","equal_pt2"})
        for(int a=bestB?1:0;a<2;++a) runPtToys(v,a,nToys,nIter,seed,bestB);
}
