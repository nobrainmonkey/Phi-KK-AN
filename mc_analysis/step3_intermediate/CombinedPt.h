#ifndef INTERMEDIATE_COMBINED_PT_H
#define INTERMEDIATE_COMBINED_PT_H
// Reuse totalExponential without executing joint_fit(). The independent 11-point
// reference supplies the fixed coefficients, including interference. The slope
// scan changes only b_inc before normalizing the spectrum.
#include "../../results/combined/joint_fit.C"
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

struct CombinedPt {
    static constexpr int n = 20000; // 0.05 MeV/c spacing over the full generated range
    double par[6];
    std::vector<double> grid;
    double mean = 0;

    void load(TString scanFile = "", double split = 0)
    {
        // Resolve from this header for macros run either here or from folding/.
        const TString path = TString(gSystem->DirName(__FILE__)) +
                             "/../../results/combined/reference_11pt/prior_parameters.txt";
        std::ifstream input(path.Data());
        if (!input) throw std::runtime_error("Cannot read " + path);
        std::map<std::string,double> fit;
        std::string line, key, extra;
        while (std::getline(input, line)) {
            std::istringstream row(line);
            if (!(row >> key) || key[0] == '#') continue;
            double value;
            if (!(row >> value) || !std::isfinite(value) || (row >> extra) ||
                !fit.emplace(key,value).second)
                throw std::runtime_error("Invalid or duplicate reference parameter: " + key);
        }
        const char *keys[] = {"A_coh_exponential", "R_exponential", "suppression_c",
                              "suppression_s", "A_inc_exponential", "slope_exponential"};
        for (int i = 0; i < 6; ++i) {
            auto value = fit.find(keys[i]);
            if (value == fit.end())
                throw std::runtime_error(TString("Missing reference parameter: ") + keys[i]);
            par[i] = value->second;
        }
        if (scanFile.Length()) {
            TFile scan(scanFile, "READ");
            auto b = scan.Get<TParameter<double>>("best_b");
            auto reference = scan.Get<TParameter<double>>("combined_b");
            auto bins = scan.Get<TH1D>("data_pt");
            auto grid = scan.Get<TGraph>("chi2_vs_b");
            if (!b || !reference || !bins || !grid || grid->GetN()<3 ||
                bins->GetNbinsX()!=2 || std::abs(bins->GetBinLowEdge(2)-split)>1e-12 ||
                std::abs(reference->GetVal()-par[5])>1e-12 ||
                !(b->GetVal()>grid->GetPointX(0) && b->GetVal()<grid->GetPointX(grid->GetN()-1)))
                throw std::runtime_error("Missing, mismatched or boundary-limited best_b scan");
            par[5] = b->GetVal();
        }

        // Flat in generated pair pT. Convert d sigma/d(pT^2) to d sigma/dpT
        // BEFORE normalization, preserving the fitted relative amplitudes.
        grid.resize(n + 1);
        mean = 0;
        for (int i = 0; i <= n; ++i) {
            double pt = double(i) / n, pt2 = pt * pt;
            grid[i] = 2 * pt * totalExponential(&pt2, par);
            mean += (i == 0 || i == n ? 0.5 : 1.) * grid[i] / n;
        }
        if (!(mean > 0)) throw std::runtime_error("Invalid combined spectrum");
        for (double &v : grid) v /= mean;
    }

    double weight(double pt) const
    {
        if (pt < 0 || pt > 1) throw std::runtime_error("Generated pair pT outside [0,1]");
        const double x = pt * n;
        const int i = std::min(int(x), n - 1);
        return grid[i] + (x - i) * (grid[i + 1] - grid[i]);
    }
};
#endif
