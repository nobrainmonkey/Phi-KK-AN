#pragma once

#include "TParameter.h"
#include <cmath>
#include <cstdio>

// Relative errors common to all bins and all three samples. Keep separate
// from the systematic boxes. Tracking is for the reconstructed kaon pair.
namespace CrossSectionScale {
constexpr double pairTracking = 0.05;
constexpr double luminosity = 0.10;
const double total = std::hypot(pairTracking, luminosity);

inline void writeParameters()
{
    TParameter<double>("rel_tracking_pair", pairTracking).Write();
    TParameter<double>("rel_luminosity", luminosity).Write();
    TParameter<double>("rel_scale", total).Write();
}

inline void print(FILE *out)
{
    std::fprintf(out, "Common scale (separate from syst): %.1f%% (pair tracking %.1f%%, luminosity %.1f%%)\n",
                 100 * total, 100 * pairTracking, 100 * luminosity);
}
}
