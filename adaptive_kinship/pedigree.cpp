// Half-centimorgan inheritance and maximum-score reconstruction on 22 autosomes.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

using Byte = uint8_t;
using RNG = std::mt19937_64;
constexpr int AUTOSOMES = 22, CONDITIONS = 7;

// A bin belongs to the best path ending in sharing if the next bin is shared
// and its surplus exceeds -cost, or if its surplus is positive regardless.
static void scan(const float *track, int n, double cost, int *summary, Byte *path) {
    double margin = -cost;
    for (int i=0; i<n; ++i) {
        margin = std::clamp(margin, -cost, 0.) + track[i] - .025;
        path[i] = margin > 0 ? 1 : margin <= -cost ? 0 : 2;
    }
    int end = n;
    for (int i=n-1; i>=-1; --i) {
        if (i >= 0) {
            if (path[i] == 2) path[i] = (end > i+1);
            if (path[i]) continue;
        }
        const int bins = end-i-1;
        if (bins >= 16) {
            summary[0] += bins;
            if (bins >= 24) {
                summary[1] += bins;
                ++summary[2];
            }
            summary[3] = std::max(summary[3], bins);
        } else {
            for (int j=i+1; j<end; ++j) path[j] = 0;
        }
        end = i;
    }
}

extern "C" void infer(const float *track, const int *edges, double cost, int *summary, Byte *path) {
    std::fill(summary, summary+4, 0);
    for (int i=0; i<AUTOSOMES; ++i) {
        const int a = edges[i];
        scan(track+a, edges[i+1]-a, cost, summary, path+a);
    }
}

extern "C" int thin(int n, const double *map, const int *chrom, double gap, int *idx) {
    int count = 0;
    for (int i=0; i<n; ++i) {
        if (!count || chrom[i]!=chrom[idx[count-1]] || map[i]-map[idx[count-1]] >= gap)
            idx[count++] = i;
    }
    return count;
}

// Each bit identifies a particular founder homolog. A zero denotes material
// from outside this ancestral connection. Crossovers switch parental copies.
static void transmit(RNG &rng, int n, Byte *out, const Byte *x, const Byte *y,
                     Byte f0=0, Byte f1=0) {
    std::exponential_distribution<double> distance(1./200.);
    bool first = rng() & 1;
    int pos = 0;
    double boundary = distance(rng);
    while (pos < n) {
        const int stop = std::min(n, int(boundary+.5));
        const Byte *source = first ? x : y;
        if (source) std::copy(source+pos, source+stop, out+pos);
        else std::fill(out+pos, out+stop, first ? f0 : f1);
        pos = stop;
        first = !first;
        boundary += distance(rng);
    }
}

struct Family {
    RNG &rng;
    std::vector<Byte> a, b, x, y, temp;
    Family(RNG &r, int n) : rng(r), a(n), b(n), x(n), y(n), temp(n) {}

    void descend(int n, int steps, Byte *out) {
        for (int i=0; i<steps; ++i) {
            transmit(rng, n, temp.data(), out, nullptr);
            std::copy_n(temp.data(), n, out);
        }
    }
    void branch(int n, int generations, bool full, Byte *out) {
        transmit(rng, n, x.data(), nullptr, nullptr, 1, 2);
        if (full) transmit(rng, n, y.data(), nullptr, nullptr, 4, 8);
        else std::fill_n(y.data(), n, 0);
        if (generations == 1) {
            for (int j=0; j<n; ++j) out[j] = x[j] | y[j];
        } else {
            transmit(rng, n, out, x.data(), y.data());
            descend(n, generations-2, out);
        }
    }
    void add(int n, int kind, int degree, Byte *copies) {
        if (kind == 0) return;
        if (kind == 1) {
            std::fill_n(a.data(), n, 1);
            descend(n, degree-1, a.data());
            for (int j=0; j<n; ++j) copies[j] += a[j];
            return;
        }
        const int length = degree + (kind == 2);
        branch(n, length/2, kind == 2, a.data());
        branch(n, length-length/2, kind == 2, b.data());
        for (int j=0; j<n; ++j) copies[j] += __builtin_popcount(int(a[j] & b[j]));
    }
};

// The four banks correspond to primary reads, lower error, transversions,
// and one allele. Each chromosome gets a fresh random profile for each state.
extern "C" int simulate(uint64_t seed, int kind, int degree, int second, int runs,
                        const int *edges, int size, const float *banks, int donors, int single_only,
                        const float *background, const Byte *proxy, int *out, int *truth) {
    RNG rng(seed);
    const int N = edges[AUTOSOMES];
    const int width = 3*size*N;
    Family family(rng, N);
    std::vector<Byte> copies(N), work(N);
    std::vector<float> score(5*N);
    std::uniform_int_distribution<int> local(0,donors-1), row(0,size-1);
    const int index[CONDITIONS] = {0, 1, 2, 3, 0, 0, 4};
    const double cost[CONDITIONS] = {10, 10, 10, 10, 8, 12, 10};
    for (int r=0; r<runs; ++r) {
        const int k = local(rng);
        int one = 0, two = 0;
        for (int c=0; c<AUTOSOMES; ++c) {
            const int start = edges[c], end = edges[c+1], n = end-start;
            std::fill_n(copies.data(), n, 0);
            family.add(n, kind, degree, copies.data());
            if (second) family.add(n, 2, second, copies.data());
            int base[3];
            for (int t=0; t<3; ++t) base[t] = (t*size+row(rng))*N;
            for (int j=start; j<end; ++j) {
                int count = copies[j-start];
                if (count > 2) return -1;
                one += count==1;
                two += count==2;
                int extra = std::min(2, count+proxy[k*N+j]);
                if (single_only) {
                    score[j] = count ? banks[base[extra]+j] : background[k*N+j];
                    continue;
                }
                score[j] = banks[base[extra]+j];
                score[N+j] = banks[base[count]+j];
                score[2*N+j] = banks[width+base[extra]+j];
                score[3*N+j] = banks[2*width+base[extra]+j];
                score[4*N+j] = count ? banks[3*width+base[extra]+j] : background[k*N+j];
            }
        }
        truth[2*r] = one;
        truth[2*r+1] = two;
        if (single_only) {
            infer(score.data(), edges, 10, out+4*r, work.data());
            continue;
        }
        for (int h=0; h<CONDITIONS; ++h)
            infer(score.data()+index[h]*N, edges, cost[h], out+4*(r*CONDITIONS+h), work.data());
    }
    return 0;
}
