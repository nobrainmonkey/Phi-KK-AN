// spectrum <hot|smooth> <number of blocks> <card> <photon flux>: incoherent phi in Au+Au, |y| < 0.5
// 1. average the blocks and write them as Sartre tables. 2. Sartre's d sigma/dt (gamma Au -> phi Au*). 3. times the photon flux.
#include "Constants.h"
#include "CrossSection.h"
#include "EventGeneratorSettings.h"
#include "Kinematics.h"
#include "Table.h"
#include "TableCollection.h"
#include <TH1.h>
#include <TROOT.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;
void demand(bool ok, const string &what) { if (!ok) { cerr << "failed: " << what << endl; exit(1); } }
struct Rates : public CrossSection { using CrossSection::CrossSection; using CrossSection::dsigdt_incoherent; };

int main(int argc, char **argv)
{
    demand(argc == 5, "arguments"); const string geometry = argv[1]; const int blocks = stoi(argv[2]); const bool hot = geometry == "hot";
    gROOT->SetBatch(true); TH1::AddDirectory(false);

    // ---- 1. tables of the mean amplitude, its variance and its mean square
    const int nx = 13, nt = 1441; const double xmin = .0025, xmax = .013;
    vector<vector<double>> mean(nx, vector<double>(nt)), square = mean;
    for (int b = 0; b < blocks; ++b)
    {
        ifstream f(geometry + "/" + to_string(b) + "/moments.txt"); double x, t, m, s;
        for (int i = 0; i < nx; ++i) for (int j = 0; j < nt; ++j) { demand(bool(f >> x >> t >> m >> s), "block"); mean[i][j] += m / blocks; square[i][j] += s / blocks; }
    }
    const string run = "tables_" + geometry, au = run + "/tables/197/bSat/333", p = run + "/tables/1/bSat/333";
    filesystem::create_directories(au); filesystem::create_directories(p);
    for (auto &e : filesystem::directory_iterator("proton/0")) { const string n = e.path().filename(); if (n.find("_T.root") != string::npos || n.find("_LambdaT") != string::npos) filesystem::copy_file(e.path(), p + "/" + n, filesystem::copy_options::overwrite_existing); }
    { ifstream in(argv[3]); ofstream out(run + "/card"); for (string l; getline(in, l);) out << (l.rfind("hasSubstructure", 0) == 0 ? string("hasSubstructure = ") + (hot ? "true" : "false") : l) << "\n"; }
    for (int k = 0; k < 3; ++k)
    {
        Table t; const string name = au + (k == 0 ? "/Au_T.root" : k == 1 ? "/Au_VarT.root" : "/Au_T2.root");
        t.create(nx, xmin, xmax, 9001, -.9, 0., true, false, true, k == 0 ? mean_A : k == 1 ? variance_A : mean_A2, transverse, 197, 333, bSat, KMW, name.c_str(), 1, hot);
        for (int j = 0; j <= 9000; ++j) for (int i = 0; i < nx; ++i)
        {
            int l = j < 600 ? j : 600 + (j - 600) / 10; double f = j < 600 ? 0 : ((j - 600) % 10) / 10., m = mean[i][l], s = square[i][l];   // the blocks have steps of 0.001 above 0.06
            if (f) { m = (1 - f) * m + f * mean[i][l + 1]; s = (1 - f) * s + f * square[i][l + 1]; }
            t.fill(j * nx + i, k == 0 ? m : k == 1 ? s - m * m : s);
        }
        t.write();
    }

    // ---- 2. Sartre with these tables
    setenv("SARTRE_DIR", filesystem::absolute(run).c_str(), 1);
    auto s = EventGeneratorSettings::instance(); demand(s->readSettingsFromFile((run + "/card").c_str()), "card");
    TableCollection gold, proton; for (auto t : {&gold, &proton}) { demand(t->init(t == &gold ? 197 : 1, s->dipoleModelType(), s->dipoleModelParameterSet(), 333), "tables"); t->setHasSubstructure(t == &gold && hot); }
    Rates sartre(&gold, &proton); const double mass = s->lookupPDG(333)->Mass();

    // ---- 3. photon flux. The trigger asks for a neutron on each side. The struck nucleus breaks up and emits its own,
    //         so only the photon emitter has to be excited by a further photon: XnXn + 1/2 (0nXn + Xn0n) of the photon flux
    vector<double> y, both, emitter; { ifstream f(argv[4]); for (string l; getline(f, l);) if (l[0] != '#') { double a, b, c; demand(sscanf(l.c_str(), "%lf %lf %lf", &a, &b, &c) == 3, "flux"); y.push_back(a); both.push_back(b); emitter.push_back(c); } }
    demand(y.size() == 100, "flux"); ofstream out(geometry + ".txt"); double total[2] = {};
    ofstream full(geometry + "_full.txt");
    full << setprecision(10);
    // Figure 2 covers the full spectrum. Figure 3(b) starts at 0.29 GeV/c.
    const double step = .0025;
    for (int i = 0; i < 360; ++i)
    {
        const double low = i * step, high = (i + 1) * step, pt = (i + .5) * step;
        const double width = high * high - low * low;
        double sum[2] = {};
        for (size_t j = 0; j < y.size(); ++j)
        {
            const double x = sqrt(mass * mass + pt * pt) / 200 * exp(-y[j]);
            if (!Kinematics::validUPC(100, 100, -pt * pt, x, mass, false)) continue;
            const double sigma = 1e-6 * sartre.dsigdt_incoherent(-pt * pt, x);   // mb
            sum[0] += 2 * sigma * both[j] / y.size(); sum[1] += 2 * sigma * (both[j] + emitter[j]) / y.size();   // 2: the photon comes from either nucleus
        }
        full << low * low << " " << high * high << " " << sum[0] << " " << sum[1] << "\n";
        if (pt > .29) out << low * low << " " << high * high << " " << sum[0] << " " << sum[1] << "\n";
        if (pt > .3) for (int k : {0, 1}) total[k] += sum[k] * width;
    }
    cout << geometry << " nucleons, 0.30 < pT < 0.90 GeV/c: XnXn " << total[0] << " mb, XnXn + 1/2 (0nXn + Xn0n) " << total[1] << " mb" << endl;
}
