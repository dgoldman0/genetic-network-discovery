// Deterministic nearest pairs with two-way matching and disjoint inferred families.
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

static double ratio(int a, int b) {
    return static_cast<double>(std::min(a, b)) / std::max(a, b);
}

// All indices are into the ordered roster or the scorable upper triangle.
// The caller has already removed identity concerns and any recorded exclusions.
extern "C" void peers(int n, int nt, int np, int limit,
                       const int *targets, const int *pool, const int *left, const int *right,
                       const int *sites, const int *tv, const int *family, const double *sim,
                       int *out) {
    std::vector<std::pair<double, int>> heap;
    heap.reserve(np);
    std::vector<int> used(n, -1);
    for (int t = 0; t < nt; ++t) {
        const int k = targets[t], i = left[k], j = right[k];
        const double *a = sim + i * n, *b = sim + j * n;
        used[family[i]] = used[family[j]] = t;
        heap.clear();
        for (int p = 0; p < np; ++p) {
            const int q = pool[p], x = left[q], y = right[q];
            if (family[x] == family[y] || used[family[x]] == t || used[family[y]] == t)
                continue;
            double score = std::max(a[x] * b[y], a[y] * b[x]);
            if (score == 0) continue;
            const double all_ratio = ratio(sites[k], sites[q]), tv_ratio = ratio(tv[k], tv[q]);
            if (all_ratio < .5 || tv_ratio < .5) continue;
            heap.emplace_back(score * std::sqrt(all_ratio * tv_ratio), -q);
        }
        std::make_heap(heap.begin(), heap.end());
        int selected = 0;
        while (!heap.empty() && selected < limit) {
            const int q = -heap.front().second, x = family[left[q]], y = family[right[q]];
            std::pop_heap(heap.begin(), heap.end());
            heap.pop_back();
            if (used[x] == t || used[y] == t) continue;
            out[t * limit + selected++] = q;
            used[x] = used[y] = t;
        }
    }
}
