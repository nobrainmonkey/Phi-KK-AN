// Boosted-Gaussian phi wave function for a given strange-quark mass (Kowalski, Motyka, Watt, hep-ph/0606272, Eqs. 24-27):
// R^2, N_T, N_L from the two normalisation conditions and the electronic width Gamma(phi -> e+e-) = 1.27 keV, as in arXiv:2612.29013, Eq. 9.
// Test: the published row m = 0.3648 GeV, R = 3.1754 GeV^-1, N_T = 0.7377, N_L = 0.7227 (Table 1).
#include <Math/GaussLegendreIntegrator.h>
#include <TMath.h>
#include <cstdio>
#include <vector>
const double M = 1.019461, Gee = 1.27e-6, alpha = 1 / 137.036, fV = sqrt(3 * M * Gee / (4 * M_PI * alpha * alpha));
std::vector<double> z, wz, r, wr;
void nodes(int n, double a, double b, std::vector<double> &x, std::vector<double> &w) { x.resize(n); w.resize(n); ROOT::Math::GaussLegendreIntegrator g(n); g.GetWeightVectors(x.data(), w.data()); for (int i = 0; i < n; ++i) { x[i] = a + (b - a) * (x[i] + 1) / 2; w[i] *= (b - a) / 2; } }
struct Wave { double m, R2; double at(double s, double y) const { double q = y * (1 - y); return q < 1e-9 ? 0 : q * exp(-m * m * R2 / (8 * q) - 2 * q * s * s / R2 + m * m * R2 / 2); } };
double longitudinal(const Wave &f, double s, double y) { double q = y * (1 - y), p = f.at(s, y), a = 4 * q / f.R2, laplace = (a * a * s * s - 2 * a) * p; return M * p + (f.m * f.m * p - laplace) / (M * q); }
double normT(const Wave &f) { double sum = 0; for (size_t i = 0; i < z.size(); ++i) for (size_t j = 0; j < r.size(); ++j) { double q = z[i] * (1 - z[i]), p = f.at(r[j], z[i]), d = -4 * q * r[j] / f.R2 * p; if (q > 1e-9) sum += wz[i] * wr[j] * r[j] * (f.m * f.m * p * p + (1 - 2 * q) * d * d) / (q * q); } return 1 / sqrt(3 * sum); }
double normL(const Wave &f) { double sum = 0; for (size_t i = 0; i < z.size(); ++i) for (size_t j = 0; j < r.size(); ++j) if (z[i] * (1 - z[i]) > 1e-9) sum += wz[i] * wr[j] * r[j] * pow(longitudinal(f, r[j], z[i]), 2); return 1 / sqrt(3 * sum); }
double width(const Wave &f) { double sum = 0; for (size_t i = 0; i < z.size(); ++i) if (z[i] * (1 - z[i]) > 1e-9) sum += wz[i] * longitudinal(f, 0, z[i]); return sum / M_PI * normL(f); }   // e_f N_c = 1
void wave()
{
    nodes(300, 0, 1, z, wz); nodes(300, 0, 45, r, wr); printf("# f_V = %.5f GeV\n", fV);
    for (double m : {.3648, .314}) { double lo = 4, hi = 25; for (int k = 0; k < 60; ++k) { double R2 = (lo + hi) / 2; (width({m, R2}) > fV ? lo : hi) = R2; } Wave f{m, (lo + hi) / 2}; printf("m %.4f  R2 %.5f  N_T %.5f  N_L %.5f   (R %.4f)\n", m, f.R2, normT(f), normL(f), sqrt(f.R2)); }
}
