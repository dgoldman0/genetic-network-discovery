// Conditional comparison on single-allele observations. The two parent
// matches in full siblings each switch with probability q over a map gap.
#include <array>
#include <cmath>
#include <cstdint>

using State = std::array<double, 3>;
static constexpr State prior{.25, .5, .25};

static State predict(const State &p, double distance_cm) {
    const double q = -.5 * std::expm1(-.04 * distance_cm);
    const double r = 1-q;
    return {p[0]*r*r + p[1]*r*q + p[2]*q*q,
            (p[0]+p[2])*2*q*r + p[1]*(r*r+q*q),
            p[0]*q*q + p[1]*r*q + p[2]*r*r};
}

static State emission(int obs, double background, double flip) {
    if (obs < 0) return {1., 1., 1.};  // grid point with no observation
    State e;
    for (int k=0; k<3; ++k) {
        double mismatch = flip + (1-2*flip)*background*(1-.25*k);
        e[k] = obs ? mismatch : 1-mismatch;
    }
    return e;
}

static double update(State &p, const State &e) {
    for (int k=0; k<3; ++k) p[k] *= e[k];
    const double sum = p[0]+p[1]+p[2];
    for (double &v : p) v /= sum;
    return sum;
}

// The caller supplies a zeroed 22 x 2 log likelihood matrix (parent-child,
// siblings) and an n x 3 workspace. All state is local to the call.
extern "C" int compare_copies(int n, const int32_t *chr, const double *cm,
                              const double *background, const int8_t *obs,
                              double error, double *ll, double *post) {
    const double flip = 2*error*(1-error);
    State left = prior;
    for (int i=0; i<n; ++i) {
        if (chr[i] < 1 || chr[i] > 22) return 1;
        left = i && chr[i]==chr[i-1] ? predict(left, cm[i]-cm[i-1]) : prior;
        if (obs[i]>=0) {
            State e = emission(obs[i], background[i], flip);
            double *l = ll + 2*(chr[i]-1);
            l[0] += std::log(e[1]);
            l[1] += std::log(update(left, e));
        }
        for (int k=0; k<3; ++k) post[3*i+k] = left[k];
    }

    // This chain is reversible. Combine the forward distribution with
    // observations strictly to the right, counting the prior only once.
    State right = prior;
    for (int i=n-1; i>=0; --i) {
        right = i+1<n && chr[i]==chr[i+1] ? predict(right, cm[i+1]-cm[i]) : prior;
        double total = 0;
        for (int k=0; k<3; ++k) {
            post[3*i+k] *= right[k]/prior[k];
            total += post[3*i+k];
        }
        if (!(total>0)) return 1;
        for (int k=0; k<3; ++k) post[3*i+k] /= total;
        if (obs[i]>=0) update(right, emission(obs[i], background[i], flip));
    }
    return 0;
}
