// block <card>: mean and mean square of Sartre's amplitude over the gold nuclei of one block, on 13 values of x and 1441 of t
#include "Amplitudes.h"
#include "DglapEvolution.h"
#include "TableGeneratorSettings.h"
#include "TH1.h"
#include "TROOT.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;

int main(int argc, char **argv)
{
    gROOT->SetBatch(true); TH1::AddDirectory(false);
    auto s = TableGeneratorSettings::instance(); s->setStartBin(0); s->setEndBin(1);
    if (argc != 2 || !s->readSettingsFromFile(argv[1])) return 1;
    s->consolidateSettings();
    auto &d = DglapEvolution::instance(); d.generateLookupTable(1000, 1000); d.useLookupTable(true);
    Amplitudes amps; s->setSeed(s->seed()); amps.generateConfigurations();
    vector<double> t;   // steps of 0.0001 up to 0.06, then 0.001 up to 0.9 (GeV/c)^2
    for (int j = 0; j <= 9000; j += (j < 600 ? 1 : 10)) t.push_back(-max(1.e-9, j * 1.e-4));
    if (s->tbins() != t.size()) return 2;
    s->setCustomTGrid(t);
    ofstream out("moments.txt"); out << setprecision(17);
    for (int i = 0; i < int(s->xbins()); ++i)
    {
        const double x = s->xmin() * pow(s->xmax() / s->xmin(), double(i) / (s->xbins() - 1));
        amps.calculateForAllT(x);
        const auto &delta = amps.deltaGrid_allT(), &a = amps.amplitudeT_allT(), &a2 = amps.amplitudeT2_allT();   // entry 0 is t = 0
        if (delta.size() != t.size() + 1) return 3;
        for (size_t j = 0; j < t.size(); ++j)
        {
            if (fabs(delta[j + 1] * delta[j + 1] + t[j]) > 1e-12 || !(a2[j + 1] >= a[j + 1] * a[j + 1] * (1 - 1e-9))) return 4;
            out << x << ' ' << -t[j] << ' ' << a[j + 1] << ' ' << a2[j + 1] << '\n';
        }
    }
    out.close();
    return out ? 0 : 5;
}
