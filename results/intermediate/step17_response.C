// root -l -b -q 'step17_response.C("nominal")'
// Step 17. x = reconstructed pair pT, y = generated pair pT.
// Include the full outer pT bins in the response. Feed-in refers only to
// selected events from outside generated y or Vz acceptance. Each selected
// pair contributes w*pid_p to its cell and w*(1-pid_p) to missed truth.
// The nominal response lives at the top level, flat in alt_response/,
// and the fixed step 15 scan minimum in best_b_response/.
#include "McPairs.h"
#include "CombinedPt.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TH3D.h"

void step17_response(TString variation = "nominal")
{
    setCuts(variation);
    TString outDir = outputDir(variation, "response");
    PhiPt::Spectra shapes(variation);
    const int models = PhiPt::models;
    const int nReco = nPtBins, nTruth = nReco + 2;
    const double *recoEdges = ptEdges;
    double truthEdges[nTruth+1] = {};
    for (int i=0; i<=nReco; ++i) truthEdges[i+1] = recoEdges[i];
    truthEdges[nTruth] = 1.;
    const TString recoAxis = "Reconstructed pair p_{T} (GeV/c)";
    const TString truthAxis = "Generated pair p_{T} (GeV/c)";
    TFile output(outDir + "response.root", "RECREATE");
    TDirectory *dirs[models];
    TH1D *hGen[models], *hRec[models], *hMiss[models], *hFeedIn[models], *hRecoAll[models];
    TH2D *hResponse[models], *crossGen[models];
    for (int m = 0; m < models; ++m) {
        dirs[m] = m ? output.mkdir(PhiPt::folder[m]) : &output;
        dirs[m]->cd();
        shapes.write(m);
        hGen[m]      = new TH1D("hPtGen", "Generated;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
        hRec[m]      = new TH1D("hPtRec", "Reconstructed;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
        hResponse[m] = new TH2D("hResponse", "Response;" + recoAxis + ";" + truthAxis, nReco, recoEdges, nTruth, truthEdges);
        hMiss[m]     = new TH1D("hMiss", "Generated in acceptance, missed;" + truthAxis + ";Weighted pairs", nTruth, truthEdges);
        hFeedIn[m]   = new TH1D("hFeedIn", "Selected from outside truth acceptance;" + recoAxis + ";Weighted pairs", nReco, recoEdges);
        hRecoAll[m]  = new TH1D("hRecoAll", "All selected pairs;" + recoAxis + ";Weighted pairs", nReco, recoEdges);

        // With fractional PID, Cov(selected cell, generated) = sum w^2 pid_p.
        crossGen[m] = (TH2D *)hResponse[m]->Clone("hResponseGenCov");
        crossGen[m]->SetTitle("Cell covariance with generated denominator");
        hGen[m]->Sumw2();
        hRec[m]->Sumw2();
        hResponse[m]->Sumw2();
        hMiss[m]->Sumw2();
        hFeedIn[m]->Sumw2();
        hRecoAll[m]->Sumw2();
    }

    forEachMcPair(variation, [&](const McPair &pair) {
        const double truthPt = pair.truthPt, recoPt = pair.recoPt, pidP = pair.pid;
        const bool selected = pair.selected, inTruthPt = pair.inside;
        for (int m = 0; m < models; ++m) {
            double wt = pair.weight * shapes.weight(m,pair.pt);
            double wtPass = wt * pidP;       // selected pair that passes the PID
            double wtFail = wt * (1 - pidP); // selected pair that fails the PID: counted as missed

            // pT projection (proj = 0)
            if (selected) hRecoAll[m]->Fill(recoPt, wtPass);
            if (!inTruthPt) {
                if (selected) hFeedIn[m]->Fill(recoPt, wtPass);
            } else {
                hGen[m]->Fill(truthPt, wt);
                if (!selected) {
                    hMiss[m]->Fill(truthPt, wt);
                } else {
                    hRec[m]->Fill(recoPt, wtPass);
                    hResponse[m]->Fill(recoPt, truthPt, wtPass);
                    crossGen[m]->Fill(recoPt, truthPt, wtPass * wt);
                    hMiss[m]->Fill(truthPt, wtFail);
                }
            }
        }
    });

    FILE *summary = fopen(outDir+"response.txt","w");
    FILE *streams[2] = {stdout,summary};
    for (FILE *out : streams)
        fprintf(out,"# Response matrices, %s, variation %s, PID weight on selected pairs\n",sampleName,variation.Data());
    gStyle->SetOptStat(0);
    for (int m = 0; m < models; ++m) {
        TString plotName = outDir + "response" + (m==1 ? "_alt" : PhiPt::tag[m]);
        dirs[m]->cd();
        TH2D *hRespNorm = (TH2D *)hResponse[m]->Clone("hResponseNorm");
        TH2D *hMig      = (TH2D *)hResponse[m]->Clone("hMigration");
        hRespNorm->SetTitle(Form("Response including efficiency (%s)", PhiPt::label(m)));
        hMig->SetTitle(Form("Migration among selected pairs (%s)", PhiPt::label(m)));
        hRespNorm->Reset();
        hMig->Reset();

        TH1D *hSelectedTruth = hResponse[m]->ProjectionY("hSelectedTruth", 1, nReco, "e");
        TH1D *hEfficiency = (TH1D *)hGen[m]->Clone("hEfficiency");
        hEfficiency->SetTitle("Selection efficiency;" + truthAxis + ";Efficiency");
        hEfficiency->Divide(hSelectedTruth, hGen[m], 1, 1, "B");

        TString covTitle = "MC statistical covariance;" + recoAxis + " i;" + recoAxis + " k;" + truthAxis;
        TH3D fullCov("hResponseNormCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);
        TH3D migrationCov("hMigrationCov", covTitle, nReco, recoEdges, nReco, recoEdges, nTruth, truthEdges);

        for (int j = 1; j <= nTruth; ++j) {
            double generated = hGen[m]->GetBinContent(j);
            double selected  = hSelectedTruth->GetBinContent(j);
            double genVar = std::pow(hGen[m]->GetBinError(j), 2);
            double selVar = std::pow(hSelectedTruth->GetBinError(j), 2);
            if (generated <= 0) continue;
            double e = selected / generated;
            double cross = crossGen[m]->Integral(1, nReco, j, j);
            double var = selVar - 2 * e * cross + e * e * genVar;
            hEfficiency->SetBinError(j, std::sqrt(std::max(0., var)) / generated);

            for (int i = 1; i <= nReco; ++i) {
                double cell = hResponse[m]->GetBinContent(i, j);
                hRespNorm->SetBinContent(i, j, cell / generated);
                if (selected > 0) hMig->SetBinContent(i, j, cell / selected);
            }

            for (int i = 1; i <= nReco; ++i) {
                double vi = std::pow(hResponse[m]->GetBinError(i, j), 2);
                double ri = hRespNorm->GetBinContent(i, j);
                double mi = hMig->GetBinContent(i, j);
                for (int k = 1; k <= nReco; ++k) {
                    double vk = std::pow(hResponse[m]->GetBinError(k, j), 2);
                    double diag = (i == k) ? vi : 0.;
                    double rk = hRespNorm->GetBinContent(k, j);
                    double ci = crossGen[m]->GetBinContent(i, j);
                    double ck = crossGen[m]->GetBinContent(k, j);
                    double covR = (diag - rk * ci - ri * ck + ri * rk * genVar) / (generated * generated);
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
        TH1D *hFolded = (TH1D *)hRec[m]->Clone("hFolded");
        hFolded->Reset("ICESM");
        for (int i = 1; i <= nReco; ++i) {
            double val = 0;
            for (int j = 1; j <= nTruth; ++j)
                val += hRespNorm->GetBinContent(i, j) * hGen[m]->GetBinContent(j);
            hFolded->SetBinContent(i, val);
            // Folding the same events recovers their direct weighted count and its error.
            hFolded->SetBinError(i, hRec[m]->GetBinError(i));
        }

        // Percent difference histogram: 100 * (Folded - hRec) / hRec.
        TH1D *hPctDiff = (TH1D *)hRec[m]->Clone("hPctDiff");
        hPctDiff->Reset("ICESM");
        double maxAbsPct = 0.0;
        for (int i = 1; i <= nReco; ++i) {
            double rec = hRec[m]->GetBinContent(i);
            double pct = (rec != 0) ? 100.0 * (hFolded->GetBinContent(i) - rec) / rec : 0.0;
            hPctDiff->SetBinContent(i, pct);
            hPctDiff->SetBinError(i, 0.0);
            maxAbsPct = std::max(maxAbsPct, std::abs(pct));
        }

        // Print and write the numbers of this response.
        for (FILE *out : streams)
        {
            fprintf(out, "\nIntermediate pair pT, %s response\n", PhiPt::label(m));
            fprintf(out, "truth bin              generated     selected   efficiency            hResponseNorm, reco bins 1..%d\n", nReco);
            for (int j = 1; j <= nTruth; ++j)
            {
                fprintf(out, "%d (%9.7f, %9.7f]  %11.2f  %11.3f   %.6f +- %.6f  ", j, truthEdges[j - 1], truthEdges[j], hGen[m]->GetBinContent(j),
                        hSelectedTruth->GetBinContent(j), hEfficiency->GetBinContent(j), hEfficiency->GetBinError(j));
                for (int i = 1; i <= nReco; ++i) fprintf(out, " %.6f", hRespNorm->GetBinContent(i, j));
                fprintf(out, "\n");
            }
            fprintf(out, "reco bin               selected (truth in acceptance)   all selected   feed-in fraction\n");
            for (int i = 1; i <= nReco; ++i)
                fprintf(out, "%d (%9.7f, %9.7f]  %11.3f                      %11.3f    %.5f\n", i, recoEdges[i - 1], recoEdges[i], hRec[m]->GetBinContent(i),
                        hRecoAll[m]->GetBinContent(i), hFeedIn[m]->GetBinContent(i) / hRecoAll[m]->GetBinContent(i));
            fprintf(out, "closure, largest |folded - direct| / direct: %.3g %%\n", maxAbsPct);
        }

        if (maxAbsPct > 1.e-7) throw std::runtime_error("Response folding closure failed");
        // Save the weighted counts, normalized matrices and their covariances.
        dirs[m]->cd();
        hFolded->Write();
        hPctDiff->Write();
        hGen[m]->Write();
        hRec[m]->Write();
        hResponse[m]->Write();
        hRespNorm->Write();
        hMig->Write();
        hSelectedTruth->Write();
        hEfficiency->Write();
        hMiss[m]->Write();
        hFeedIn[m]->Write();
        hRecoAll[m]->Write();
        crossGen[m]->Write();
        fullCov.Write();
        migrationCov.Write();

        // Plot response & migration matrices. Each panel has its own color scale.
        TCanvas canvas(Form("cMat_%d", m), "Intermediate pair pT", 1280, 560);
        canvas.Divide(2, 1);
        gStyle->SetPaintTextFormat(".3g");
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
            fprintf(out, "Intermediate pair pT (%s): diagonal migration =", PhiPt::label(m));
            for (int b = 1; b <= nReco; ++b) fprintf(out, " %.3f", hMig->GetBinContent(b, b + 1));
            fprintf(out, "\n");
        }
    }
    fclose(summary);
    output.Close();
}
