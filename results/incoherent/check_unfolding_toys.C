// Run from results/incoherent/, after check_unfolding_closure.C:   root -l -b -q 'check_unfolding_toys.C("nominal")'
//
// CHECK of the unfolding with toy experiments at the statistics of the data, incoherent sample.
// It changes nothing in the result. The question: if the experiment were repeated many times with
// as few pairs as we have, is the unfolded result right on average, and are the errors that the
// unfolding reports the right size?
//
// The two halves of the MC come from check_unfolding_closure.C: half A (even source entries) is the
// response matrix and the prior, as in the analysis; half B (odd entries) plays nature.
//
// One toy experiment, for pair pT and for pair rapidity separately:
//   1. Expected signal per reco bin: the selected pairs of B (including those generated outside the
//      truth acceptance), scaled so that their sum is the measured signal of the data,
//      sum over bins of (W_win - R W_out).
//   2. Expected pairs in the mass window of a bin: (signal + R W_out) / (mean weight of the data pairs
//      in the window of that bin). Expected pairs outside the window: the number found in data.
//   3. Both numbers are drawn from Poisson distributions. Every drawn pair gets a pileup weight drawn
//      at random from the data pairs of the same bin and the same side of the window. So the toy has
//      the weight spread of the data.
//   4. Yield and error as in step 5 with R fixed:  S = W_win - R W_out,  error = sqrt(sum w^2 (win) + R^2 sum w^2 (out)),
//      both times the fraction of selected A pairs generated inside the truth acceptance (the feed-in factor).
//   5. S is unfolded with the response and prior of A by the function of step 18 (the one used on
//      the data), for 1, 2, 3, 5 and 10 iterations.
//   A toy with a negative yield in any bin is not unfolded (counted, and counted as not covered).
// R is fixed to R_nominal of step 5 and its uncertainty is NOT part of the toy errors: the toys test
// the unfolding and its error propagation, not the yield extraction.
//
// Three truths are tested: B with the nominal generated slope (fitted to the phi data), and B with the
// lower and with the upper bound of that slope while A keeps the nominal one.
//
// For every bin, with truth = scaled generated B:
//   bias              mean of (unfolded - truth), in percent of the truth
//   spread            standard deviation of the unfolded values
//   reported error    root mean square of the errors the unfolding reports
//   pull width        standard deviation of (unfolded - truth) / (its own reported error)
//   pull width, fixed error    the same with ONE error for all toys of the bin (the reported error above).
//                     A toy that fluctuates low also reports a small error, which inflates its own
//                     pull; with a fixed error that effect is gone.
//   coverage          fraction of all toys with |unfolded - truth| <= its reported error (68.3% if right)
//   skewness, correlation(value, error)   shape of the toy distribution
//
// Reads
//   output/<variation>/unfolding_checks/unfolding_closure.root   split_<x>/ (check_unfolding_closure.C)
//   output/<variation>/data_skim/skim.root                       tree uls: pair_pt, pair_y, w, in_window (step 4)
//   output/<variation>/yield_2d/yield_2d.root                    R_nominal (step 5)
// Writes, in output/<variation>/unfolding_checks/
//   unfolding_toys.root   TH1D toys_<quantity>_<x>_<truth>_iter<k> in analysis bins; <quantity> = bias, spread, error, pull,
//                         pullfixed, coverage, skewness, correlation; <x> = pt, y; <truth> = phi, low, high; k = 1, 2, 3, 5, 10
//   unfolding_toys.txt    every number
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "TString.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include "step18_unfolding.C" // unfoldWithJacobian, exactly as it is run on the data; brings cuts.h and inputs.h

void check_unfolding_toys(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "unfolding_checks");
    TString base = "output/" + variation + "/";

    const int nToys = 10000;
    const int nIterations = 5;
    const int iterations[nIterations] = {1, 2, 3, 5, 10};
    TRandom3 random(42); // fixed seed: the same toys in every run

    const int nProj = 2;
    const char *projName[nProj] = {"pt", "y"};
    const int nReco[nProj] = {nPtBins, nYBins};
    const int fidStart[nProj] = {2, 2}; // first truth bin that is an analysis bin
    const double *recoEdges[nProj] = {ptEdges, yEdges};
    const int nTruths = 3;
    const char *truthName[nTruths] = {"phi", "low", "high"};
    const char *truthTitle[nTruths] = {"B generated with the nominal slope (fitted to the phi data)", "B generated with the LOWER bound of the phi slope, A with the nominal one",
                                       "B generated with the UPPER bound of the phi slope, A with the nominal one"};

    TFile *splitFile = TFile::Open(outDir + "unfolding_closure.root");
    if (!splitFile || splitFile->IsZombie())
    {
        printf("check_unfolding_toys.C: run check_unfolding_closure.C first\n");
        return;
    }
    TFile *yieldFile = TFile::Open(base + "yield_2d/yield_2d.root");
    const double R = ((TParameter<double> *)yieldFile->Get("R_nominal"))->GetVal();

    // data pairs: pileup weights of the pairs inside and outside the mass window
    TFile *skimFile = TFile::Open(base + "data_skim/skim.root");
    TTree *uls = (TTree *)skimFile->Get("uls");
    Double_t pairPt, pairY, w;
    Int_t inWindow;
    uls->SetBranchAddress("pair_pt", &pairPt);
    uls->SetBranchAddress("pair_y", &pairY);
    uls->SetBranchAddress("w", &w);
    uls->SetBranchAddress("in_window", &inWindow);

    FILE *summary = fopen(outDir + "unfolding_toys.txt", "w");
    FILE *streams[2] = {stdout, summary};
    for (FILE *out : streams)
    {
        fprintf(out, "# Toy test of the unfolding, %s, variation %s\n", sampleName, variation.Data());
        fprintf(out, "# %d toys per case, seed 42, R fixed to %.4f (its uncertainty is not in the toy errors)\n", nToys, R);
        fprintf(out, "# A (even entries): response and prior; B (odd entries): truth. Negative-yield toys are not unfolded and count as not covered.\n");
    }

    gROOT->cd();
    TFile *outFile = new TFile(outDir + "unfolding_toys.root", "RECREATE");
    TParameter<int>("nToys", nToys).Write();
    TParameter<double>("R", R).Write();

    for (int p = 0; p < nProj; p++)
    {
        const int nb = nReco[p];
        TH2D *responseA = (TH2D *)splitFile->Get(Form("split_%s/hResponseA", projName[p]));
        TH2D *countsA = (TH2D *)splitFile->Get(Form("split_%s/hCountsA", projName[p]));
        TH1D *genA = (TH1D *)splitFile->Get(Form("split_%s/hGenA", projName[p]));
        TH1D *feedA = (TH1D *)splitFile->Get(Form("split_%s/hFeedA", projName[p]));

        // pools of data weights per reco bin
        std::vector<double> winWeights[12], outWeights[12];
        double winSum[12] = {0}, outSum[12] = {0}, signalTotal = 0;
        for (Long64_t entry = 0; entry < uls->GetEntries(); entry++)
        {
            uls->GetEntry(entry);
            int bin = responseA->GetXaxis()->FindFixBin(p == 0 ? pairPt : pairY);
            if (bin < 1 || bin > nb) continue;
            if (inWindow)
            {
                winWeights[bin].push_back(w);
                winSum[bin] += w;
            }
            else
            {
                outWeights[bin].push_back(w);
                outSum[bin] += w;
            }
        }
        for (int i = 1; i <= nb; i++) signalTotal += winSum[i] - R * outSum[i];

        // fraction of the selected A pairs of a reco bin that were generated inside the truth acceptance
        double keep[12];
        for (int i = 1; i <= nb; i++)
        {
            double inside = countsA->Integral(i, i, 1, countsA->GetNbinsY());
            keep[i] = inside / (inside + feedA->GetBinContent(i));
        }

        for (int t = 0; t < nTruths; t++)
        {
            TH1D *genB = (TH1D *)splitFile->Get(Form("split_%s/hGenB_%s", projName[p], truthName[t]));
            TH1D *recB = (TH1D *)splitFile->Get(Form("split_%s/hRecB_%s", projName[p], truthName[t]));
            TH1D *feedB = (TH1D *)splitFile->Get(Form("split_%s/hFeedB_%s", projName[p], truthName[t]));

            // scale B to the measured signal; expected counts per bin
            double allB = 0;
            for (int i = 1; i <= nb; i++) allB += recB->GetBinContent(i) + feedB->GetBinContent(i);
            double scale = signalTotal / allB;
            double truth[12], expectedWindow[12];
            for (int i = 1; i <= nb; i++)
            {
                truth[i] = scale * genB->GetBinContent(fidStart[p] + i - 1);
                double signal = scale * (recB->GetBinContent(i) + feedB->GetBinContent(i));
                double meanWeight = winSum[i] / winWeights[i].size();
                expectedWindow[i] = (signal + R * outSum[i]) / meanWeight;
            }

            // unfolded value and reported error of every toy: [iteration][bin][toy]
            static std::vector<double> value[nIterations][12], error[nIterations][12];
            for (int k = 0; k < nIterations; k++)
                for (int i = 1; i <= nb; i++)
                {
                    value[k][i].clear();
                    error[k][i].clear();
                }
            int nNegative = 0;
            TH1D input("toy_input", "", nb, recoEdges[p]);
            input.SetDirectory(0);
            for (int toy = 0; toy < nToys; toy++)
            {
                bool negative = false;
                for (int i = 1; i <= nb; i++)
                {
                    int nWin = random.Poisson(expectedWindow[i]);
                    int nOut = random.Poisson(outWeights[i].size());
                    double win = 0, out = 0, win2 = 0, out2 = 0;
                    for (int k = 0; k < nWin; k++)
                    {
                        double weight = winWeights[i][random.Integer(winWeights[i].size())];
                        win += weight;
                        win2 += weight * weight;
                    }
                    for (int k = 0; k < nOut; k++)
                    {
                        double weight = outWeights[i][random.Integer(outWeights[i].size())];
                        out += weight;
                        out2 += weight * weight;
                    }
                    double measured = keep[i] * (win - R * out);
                    input.SetBinContent(i, measured);
                    input.SetBinError(i, keep[i] * std::sqrt(win2 + R * R * out2));
                    if (measured < 0) negative = true;
                }
                if (negative)
                {
                    nNegative++;
                    continue;
                }
                for (int k = 0; k < nIterations; k++)
                {
                    double unfolded[12] = {0}, folded[12] = {0}, covariance[12][12] = {{0}};
                    unfoldWithJacobian(&input, responseA, genA, fidStart[p], iterations[k], unfolded, folded, covariance);
                    for (int i = 1; i <= nb; i++)
                    {
                        value[k][i].push_back(unfolded[i]);
                        error[k][i].push_back(std::sqrt(covariance[i][i]));
                    }
                }
            }

            for (FILE *out : streams)
            {
                fprintf(out, "\n=== pair %s, %s ===\n", projName[p], truthTitle[t]);
                fprintf(out, "measured signal %.2f weighted pairs; toys with a negative yield in some bin: %d of %d\n", signalTotal, nNegative, nToys);
            }
            outFile->cd();
            const int nQuantities = 8;
            const char *quantity[nQuantities] = {"bias", "spread", "error", "pull", "pullfixed", "coverage", "skewness", "correlation"};
            for (int k = 0; k < nIterations; k++)
            {
                TH1D *result[nQuantities];
                for (int q = 0; q < nQuantities; q++)
                    result[q] = new TH1D(Form("toys_%s_%s_%s_iter%d", quantity[q], projName[p], truthName[t], iterations[k]), "", nb, recoEdges[p]);
                for (FILE *out : streams)
                    fprintf(out, "%d iteration%s\n  bin   truth    bias [%%]   spread [%%]   reported error [%%]   error/spread   pull width   pull width (fixed error)   coverage [%%]   skewness   corr(value, error)\n",
                            iterations[k], iterations[k] == 1 ? "" : "s");
                for (int i = 1; i <= nb; i++)
                {
                    int n = value[k][i].size();
                    double sum = 0, sumError2 = 0, sumError = 0;
                    for (int j = 0; j < n; j++)
                    {
                        sum += value[k][i][j];
                        sumError += error[k][i][j];
                        sumError2 += error[k][i][j] * error[k][i][j];
                    }
                    double mean = sum / n, meanError = sumError / n, rmsError = std::sqrt(sumError2 / n);
                    double m2 = 0, m3 = 0, covValueError = 0, varError = 0, pullSum = 0, pullSum2 = 0;
                    int covered = 0;
                    for (int j = 0; j < n; j++)
                    {
                        double d = value[k][i][j] - mean;
                        m2 += d * d;
                        m3 += d * d * d;
                        covValueError += d * (error[k][i][j] - meanError);
                        varError += (error[k][i][j] - meanError) * (error[k][i][j] - meanError);
                        double pull = (value[k][i][j] - truth[i]) / error[k][i][j];
                        pullSum += pull;
                        pullSum2 += pull * pull;
                        if (std::abs(value[k][i][j] - truth[i]) <= error[k][i][j]) covered++;
                    }
                    m2 /= n;
                    m3 /= n;
                    double spread = std::sqrt(m2);
                    double bias = mean - truth[i];
                    double pullWidth = std::sqrt(pullSum2 / n - (pullSum / n) * (pullSum / n));
                    double pullWidthFixed = spread / rmsError;
                    double coverage = 100.0 * covered / nToys; // negative-yield toys count as not covered
                    double skewness = m3 / std::pow(m2, 1.5);
                    double correlation = covValueError / std::sqrt(m2 * n * varError);
                    double values[nQuantities] = {100 * bias / truth[i], 100 * spread / truth[i], 100 * rmsError / truth[i], pullWidth, pullWidthFixed, coverage, skewness, correlation};
                    for (int q = 0; q < nQuantities; q++) result[q]->SetBinContent(i, values[q]);
                    // statistical error of the bias and of the coverage from the number of toys
                    result[0]->SetBinError(i, 100 * spread / truth[i] / std::sqrt(double(n)));
                    result[5]->SetBinError(i, 100 * std::sqrt(covered * (1.0 - double(covered) / nToys)) / nToys);
                    for (FILE *out : streams)
                        fprintf(out, "  %d   %7.1f   %+6.2f      %6.1f        %6.1f               %.3f          %.3f        %.3f                      %.1f           %+.2f      %+.2f\n", i, truth[i],
                                values[0], values[1], values[2], rmsError / spread, pullWidth, pullWidthFixed, coverage, skewness, correlation);
                }
                for (int q = 0; q < nQuantities; q++) result[q]->Write();
            }
        }
    }
    fclose(summary);
    outFile->Close();
    printf("wrote %sunfolding_toys.root and .txt\n", outDir.Data());
}
