#pragma once
#include "TFile.h"
#include "TGraph.h"
#include "TParameter.h"
#include "TH1D.h"
#include "cuts.h"
#include "inputs.h"
#include <vector>

// Exponential and dipole models from results/combined/joint_fit.C, kept local so
// future changes to the joint fit cannot change the intermediate prior.
namespace PhiPt {
const double hbarc = 0.197327;  // GeV fm
const double skinDepth = 0.535; // fm, fixed

// Woods-Saxon form factor F(q) = Int r rho(r) sin(q r) dr / (q Int r^2 rho(r) dr), q = sqrt(t) / hbar c.
// Simpson rule from 0 to 30 fm.
inline double woodsSaxonFormFactor(double t, double radius)
{
    if (t < 1e-12) return 1.0;
    double q = std::sqrt(t) / hbarc; // fm^-1
    const int nSteps = 600;          // even
    const double rMax = 30.0;        // fm
    const double step = rMax / nSteps;
    double numerator = 0, normalization = 0;
    for (int i = 0; i <= nSteps; i++)
    {
        double r = i * step;
        double density = 1.0 / (1.0 + std::exp((r - radius) / skinDepth));
        double simpson = (i == 0 || i == nSteps) ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        numerator += simpson * r * density * std::sin(q * r);
        normalization += simpson * r * r * density;
    }
    return numerator / (q * normalization);
}
// par: 0 A_coh, 1 R, 2 c, 3 s
inline double coherentShape(double *x, double *par)
{
    double formFactor = woodsSaxonFormFactor(x[0], par[1]);
    double suppression = 1 - par[2] * std::exp(-x[0] / (2 * par[3] * par[3])); // low pT, see the header
    return par[0] * formFactor * formFactor * suppression;
}
// par: 0 A_inc, 1 b
inline double incoherentExponential(double *x, double *par) { return par[0] * std::exp(-par[1] * x[0]); }
inline double incoherentDipole(double *x, double *par) { return par[0] / std::pow(1.0 + x[0] / par[1], 4); }
}

struct CombinedPt {
    static constexpr int n = 20000;
    static constexpr const char *keys[] = {"A_coh_exponential", "R_exponential", "suppression_c",
                                         "suppression_s", "A_inc_exponential", "slope_exponential"};
    static constexpr const char *dipoleKeys[] = {"A_coh_dipole", "R_dipole", "suppression_c",
                                                "suppression_s", "A_inc_dipole", "slope_dipole"};
    double par[6] = {};
    bool dipole = false;
    std::vector<double> grid;
    double mean = 0;

    double incoherent(double t)
    {
        return dipole ? PhiPt::incoherentDipole(&t, par + 4) : PhiPt::incoherentExponential(&t, par + 4);
    }

    void load(TString variation, bool bestB = false, bool useDipoleFit = false)
    {
        dipole = useDipoleFit;
        if (bestB && dipole) throw std::runtime_error("The b scan requires the exponential model");
        TString base = "output/" + variation + "/";
        TFile fit(base + "pt_shape_combined/pt_shape_combined.root", "READ");
        for (int i = 0; i < 6; ++i) {
            const char *key = dipole ? dipoleKeys[i] : keys[i];
            auto value = fit.Get<TParameter<double>>(key);
            if (!value || !std::isfinite(value->GetVal()))
                throw std::runtime_error(TString("Invalid joint fit parameter: ") + key);
            par[i] = value->GetVal();
        }
        if (bestB) {
            TFile scan(base + "pt_shape/pt_shape.root", "READ");
            auto b = scan.Get<TParameter<double>>("best_b");
            auto reference = scan.Get<TParameter<double>>("combined_b");
            auto bins = scan.Get<TH1D>("data_pt");
            auto grid = scan.Get<TGraph>("chi2_vs_b");
            if (!b || !reference || !bins || !grid || grid->GetN()<3 ||
                bins->GetNbinsX()!=2 || std::abs(bins->GetBinLowEdge(2)-ptEdges[1])>1e-12 ||
                std::abs(reference->GetVal()-par[5])>1e-12 ||
                !(b->GetVal()>grid->GetPointX(0) && b->GetVal()<grid->GetPointX(grid->GetN()-1)))
                throw std::runtime_error("Missing, mismatched or boundary-limited best_b scan");
            par[5] = b->GetVal();
        }

        build();
    }

    void build()
    {
        // Flat in generated pair pT. Convert d sigma/d(pT^2) to d sigma/dpT
        // BEFORE normalization, preserving the fitted relative amplitudes.
        grid.resize(n + 1);
        mean = 0;
        for (int i = 0; i <= n; ++i) {
            double pt = double(i) / n, pt2 = pt * pt;
            grid[i] = 2 * pt * (PhiPt::coherentShape(&pt2, par) + incoherent(pt2));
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

// Common ordering of the three matched responses and priors in steps 16-18.
namespace PhiPt {
constexpr int models = 3;
constexpr const char *tag[models] = {"", "_flat_pt", "_best_b"};
constexpr const char *folder[models] = {"", "alt_response", "best_b_response"};
inline const char *label(int m) {
    if (m == 0) return useDipole ? "Combined dipole" : "Combined";
    return m == 1 ? "Flat pT" : "Scan minimum";
}

struct Spectra {
    CombinedPt nominal, scan;
    Spectra(TString variation) {
        nominal.load(variation, false, useDipole);
        scan.load(variation, true);
    }

    double weight(int m, double pt) const {
        return m == 0 ? nominal.weight(pt) : m == 1 ? 1. : scan.weight(pt);
    }

    void write(int m) const {
        TNamed("ptShape", label(m)).Write();
        if (m == 1) return;
        const auto &shape = m == 0 ? nominal : scan;
        TParameter<double>(shape.dipole ? "Q0Squared" : "slopeB", shape.par[5]).Write();
    }
};
}
