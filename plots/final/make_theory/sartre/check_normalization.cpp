// ./coherent.sh check. Independent normalization test before the XnXn selection.
// Au+Au at y=0. Use a Gaussian amplitude A(q) = exp(-150 q^2) GeV^-2.
// Keep the hard B > 2R cut so both calculations use identical geometry.
#include "Table.h"
#include "TableCollection.h"
#include "CrossSection.h"
#include "EventGeneratorSettings.h"
#include "Constants.h"
#include "TH1.h"
#include "TROOT.h"
#include "TUUID.h"
#include <filesystem>
#include <cmath>
#include <iostream>
#include <vector>
#include <gsl/gsl_integration.h>
using namespace std;
namespace fs = std::filesystem;

struct Node { double x, w; };
vector<Node> quad(double lo, double hi, int n)
{
    auto *table = gsl_integration_glfixed_table_alloc(n);
    vector<Node> nodes(n);
    for (int i = 0; i < n; ++i)
        gsl_integration_glfixed_point(lo, hi, i, &nodes[i].x, &nodes[i].w, table);
    gsl_integration_glfixed_table_free(table);
    return nodes;
}

double amplitude(double q2) { return exp(-150 * q2); }

// Calculate the integral over all B by Parseval, then subtract the excluded
// disk by quadrature. Use the same Au electromagnetic form factor as Sartre.
double direct(double p, double mass)
{
    const double R = 6.38 / hbarc;
    const double mu = protonMass * hypot(mass, p) / 200.;
    auto field = [&](double k2) {
        const double s = k2 + mu * mu, qr = sqrt(s) * R;
        const double F = 4 * M_PI * .1693 / 197 * pow(hbarc / sqrt(s), 3)
                         * (sin(qr) - qr * cos(qr)) / (1 + .49 * s / hbarc2);
        return 2 * 79 * sqrt(alpha_em) * F / s;
    };

    // Integrate |F(k) A(p-k) + F(p-k) A(k)|^2 d^2k/(2 pi)^2.
    double all = 0;
    const auto angles = quad(0, M_PI, 128);
    for (auto range : {quad(0, p, 144), quad(p, .62, 144)})
    for (auto k : range)
    for (auto a : angles)
    {
        const double x = k.x * cos(a.x), y = k.x * sin(a.x);
        const double k2 = k.x * k.x, q2 = (p-x)*(p-x) + y*y;
        const double u = field(k2) * amplitude(q2), v = field(q2) * amplitude(k2);
        all += 2 * k.x * k.w * a.w * (pow(x*u + (p-x)*v, 2) + pow(y*(u-v), 2)) / (4*M_PI*M_PI);
    }

    // For equal sources, remove the common phase and use 2 cos[(k-p/2).B].
    // Fold k_y about zero, then integrate the four quadrants in B.
    struct Point { double kx, ky, fx, fy; };
    vector<Point> points;
    const auto halfCircle = quad(0, M_PI, 34);
    for (auto k : quad(0, .58, 80))
    for (auto a : halfCircle)
    {
        const double x = k.x * cos(a.x), y = k.x * sin(a.x);
        const double u = 4 * k.x * k.w * a.w * field(k.x*k.x) * amplitude((p-x)*(p-x) + y*y) / (4*M_PI*M_PI);
        points.push_back({x-p/2, y, x*u, y*u});
    }
    double disk = 0;
    const auto quadrant = quad(0, M_PI/2, 14);
    for (auto b : quad(0, 2*R, 18))
    for (auto a : quadrant)
    {
        const double bx = b.x*cos(a.x), by = b.x*sin(a.x);
        double x = 0, y = 0;
        for (const auto &k : points)
        {
            x += k.fx * cos(k.kx*bx) * cos(k.ky*by);
            y -= k.fy * sin(k.kx*bx) * sin(k.ky*by);
        }
        disk += 4 * a.w * b.x * b.w * (x*x + y*y);
    }
    return (all - disk) * hbarc2 * 10 / (16*M_PI);  // mb/GeV^2
}

int main()
{
    gROOT->SetBatch(true);
    TH1::AddDirectory(false);
    auto *card = EventGeneratorSettings::instance();
    if (!card->readSettingsFromFile("../upc.card")) return 1;
    card->setCorrectForRealAmplitude(false);
    card->setCorrectSkewedness(false);
    const double mass = card->lookupPDG(333)->Mass();
    const double pt[] = {.020, .050, .085};
    double reference[3];
    for (int j = 0; j < 3; ++j) reference[j] = direct(pt[j], mass);

    // Generate synthetic tables in a unique build directory for each extent.
    for (double limit : {.625, .90, 1.60})
    {
        const auto base = fs::absolute("normalization_test") / TUUID().AsString();
        const auto dir = base / "tables/197/bSat/333";
        fs::create_directories(dir);
        setenv("SARTRE_DIR", base.c_str(), 1);
        const int nt = lround(limit * 10000) + 1;
        for (auto kind : {mean_A, mean_A2, variance_A})
        {
            Table table;
            const auto path = dir / (to_string(kind) + ".root");
            table.create(5, .0025, .013, nt, -limit, 0., true, false, true,
                         kind, transverse, 197, 333, bSat, KMW, path.c_str(), 1, true);
            for (int k = 0; k < 5*nt; ++k)
            {
                const double a = hbarc2 * amplitude(.0001 * (k/5));
                table.fill(k, kind == mean_A ? a : (kind == mean_A2 ? 2 : 1) * a*a);
            }
            table.write();
        }
        TableCollection gold;
        if (!gold.init(197, bSat, KMW, 333) || abs(gold.minT()+limit) > 1.e-9) return 2;
        gold.setHasSubstructure(true);
        CrossSection xs(&gold, nullptr);
        for (int j = 0; j < 3; ++j)
        {
            const double x = hypot(mass, pt[j]) / 200.;
            const double rate = x * xs.dsigdtdxp_coherent(-pt[j]*pt[j], x, 512) * 1e-6;
            const double rel = rate / reference[j] - 1;
            printf("max |t| %.3f, pT %.3f, FFT %.8f, direct %.8f, difference %+.4f%%\n",
                   limit, pt[j], rate, reference[j], 100*rel);
            // A sharp disk is sampled on a Cartesian grid. Allow its edge error.
            if (!isfinite(rel) || abs(rel) > (limit == .90 ? .001 : .015)) return 3;
        }
    }
}
