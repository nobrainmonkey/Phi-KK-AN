// straight-line fit of the rho0 veto efficiency against pT inside the incoherent region (linear background)
// input: work/rhopt_<mode>_<ymax>_0.txt from rhopt.C    output: work/lines.txt, drawn by figures_all.C
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include "TString.h"

void line_fit()
{
    FILE *out = fopen("work/lines.txt", "w");
    fprintf(out, "# mode ymax mean mean_err xmean slope slope_err (rho0, linear background, five pT bins 0.3-0.9)\n");
    for (int mode = 1; mode <= 2; mode++)
        for (const char *ymax : {"1.0", "0.5"}) {
            std::ifstream in(Form("work/rhopt_%d_%s_0.txt", mode, ymax));
            std::string line;
            std::vector<double> x, y, w;
            while (getline(in, line)) {
                if (line.rfind("PT ", 0) != 0) continue;
                std::stringstream ss(line.substr(3));
                std::vector<double> v;
                double a;
                while (ss >> a) v.push_back(a);
                double error = std::max(0.5 * (v[14] - v[13]), 0.008);
                x.push_back(v[5]);
                y.push_back(v[12]);
                w.push_back(1 / error / error);
            }
            double sw = 0, swx = 0, swy = 0, sxx = 0, sxy = 0;
            for (size_t i = 0; i < x.size(); i++) { sw += w[i]; swx += w[i] * x[i]; swy += w[i] * y[i]; }
            double xm = swx / sw, ym = swy / sw;
            for (size_t i = 0; i < x.size(); i++) { sxx += w[i] * pow(x[i] - xm, 2); sxy += w[i] * (x[i] - xm) * y[i]; }
            fprintf(out, "%d %s %.5f %.5f %.5f %.5f %.5f\n", mode, ymax, ym, 1 / sqrt(sw), xm, sxy / sxx, 1 / sqrt(sxx));
        }
    fclose(out);
}
