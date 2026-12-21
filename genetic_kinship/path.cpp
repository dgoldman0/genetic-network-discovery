// Exact recursion over alternative inheritance patterns for one family path.
// A model's integer index selects a preintegrated emission per inheritance state.
// Chromosome scores stay separate so an omission needs no new fit.
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" void forward(int n, int models, int columns, const int* starts,
                        const int* index, const double* emissions,
                        const double* switches, const int* chrom, double* out) {
    for (int j = 0; j < models; ++j) {
        const int size = starts[j+1] - starts[j];
        const int* column = index + starts[j];
        std::vector<double> p(size, 1. / size);
        double* score = out + 22*j;
        for (int t = 0; t < n; ++t) {
            const double q = switches[t];
            if (!t || chrom[t-1] != chrom[t]) {
                std::fill(p.begin(), p.end(), 1. / size);
            } else {
                for (int bit = 1; bit < size; bit *= 2) {
                    for (int i = 0; i < size; i += 2*bit) {
                        for (int l = i; l < i + bit; ++l) {
                            double d = q * (p[l+bit] - p[l]);
                            p[l] += d;
                            p[l+bit] -= d;
                        }
                    }
                }
            }
            const double* e = emissions + t*columns;
            double total = 0.;
            for (int i = 0; i < size; ++i) {
                p[i] *= e[column[i]];
                total += p[i];
            }
            for (auto& value : p) value /= total;
            score[chrom[t]-1] += std::log(total);
        }
    }
}
