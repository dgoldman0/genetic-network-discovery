// Exact forward recursion over independent parental transmission bits.
// We divide by the unrelated emission at each site before calling this function.
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" double forward(int n, int states, int classes, const int* index,
                          const double* weights, const double* odds, const double* switches) {
    std::vector<double> p(states, 1. / states), emit(classes);
    double score = 0.;
    for (int t = 0; t < n; ++t) {
        const double q = switches[t];
        if (q == .5) { // chromosome boundary
            std::fill(p.begin(), p.end(), 1. / states);
        } else if (q > 0.) {
            for (int bit = 1; bit < states; bit *= 2) {
                for (int j = 0; j < states; j += 2*bit) {
                    for (int k = j; k < j + bit; ++k) {
                        double change = q * (p[k + bit] - p[k]);
                        p[k] += change;
                        p[k + bit] -= change;
                    }
                }
            }
        }
        for (int j = 0; j < classes; ++j) {
            double value = 0.;
            for (int k = 0; k < 5; ++k) value += weights[5*j+k]*odds[5*t+k];
            emit[j] = value;
        }
        double total = 0.;
        for (int j = 0; j < states; ++j) {
            p[j] *= emit[index[j]];
            total += p[j];
        }
        for (double& v : p) v /= total;
        score += std::log(total);
    }
    return score;
}
