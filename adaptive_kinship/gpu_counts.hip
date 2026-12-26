// One bit per marker per plane. Row is the fast dimension so adjacent
// comparisons read adjacent words. Each ballot packs either 32 or 64 calls.
struct Calls {
    unsigned first;
    unsigned second;
};

#if defined(__CUDACC__) && !defined(__HIP__)
#define BALLOT(expr) __ballot_sync(0xffffffffu, (expr))
#else
#define BALLOT(expr) __ballot(expr)
#endif

extern "C" __global__ void pack(const unsigned char *g, Calls *out,
                               int rows, int sites) {
    int row = blockIdx.y;
    int col = blockIdx.x * blockDim.x + threadIdx.x;
#ifdef DIPLOID
    int value = col < sites ? g[(long long)row * sites + col] : 3;
    auto first = BALLOT(value & 1);
    auto second = BALLOT(value & 2);
#else
    int value = col < sites ? g[(long long)row * sites + col] : 2;
    auto first = BALLOT(value != 2);
    auto second = BALLOT(value == 1);
#endif
    if (col < sites && (col % 32) == 0) {
        int shift = threadIdx.x % warpSize;
        out[(col / 32) * rows + row] = {
            (unsigned)(first >> shift), (unsigned)(second >> shift)
        };
    }
}

// Each 16 x 16 block covers 64 x 64 pairs. For a self comparison only
// the lower triangle of blocks runs. Each block owns its transpose too.
extern "C" __global__ void count_pairs(const Calls *left, const Calls *right,
                                      float *overlap, float *mismatch,
                                      int q, int n, int words, int first) {
    bool mirror = left == right && blockIdx.x != blockIdx.y;
    if (mirror && blockIdx.x > blockIdx.y) return;
    int row = blockIdx.y * 64 + threadIdx.y;
    int col = blockIdx.x * 64 + threadIdx.x;
    unsigned ov[4][4] = {}, diff[4][4] = {};
    for (int k = 0; k < words; ++k) {
        Calls a[4], b[4];
        #pragma unroll
        for (int i = 0; i < 4; ++i) {
            a[i] = left[k*q + min(row + 16*i, q-1)];
            b[i] = right[k*n + min(col + 16*i, n-1)];
        }
        #pragma unroll
        for (int i = 0; i < 4; ++i) {
            #pragma unroll
            for (int j = 0; j < 4; ++j) {
                unsigned different = a[i].second ^ b[j].second;
#ifdef DIPLOID
                // Both bits set means missing. Within the shared calls, a
                // low bit means heterozygous. Even two heterozygotes give
                // half a mismatch under the random-allele comparison.
                unsigned shared = ~((a[i].first & a[i].second) |
                                    (b[j].first & b[j].second));
                unsigned het = shared & (a[i].first | b[j].first);
                diff[i][j] += __popc(het) + 2 * __popc(shared & ~het & different);
#else
                unsigned shared = a[i].first & b[j].first;
                diff[i][j] += __popc(shared & different);
#endif
                ov[i][j] += __popc(shared);
            }
        }
    }
    #pragma unroll
    for (int i = 0; i < 4; ++i) {
        #pragma unroll
        for (int j = 0; j < 4; ++j) {
            int r = row + 16*i, c = col + 16*j;
            if (r >= q || c >= n) continue;
            long long idx = (long long)r * n + c;
            float total = (first ? 0.f : overlap[idx]) + ov[i][j];
#ifdef DIPLOID
            float different = (first ? 0.f : mismatch[idx]) + .5f * diff[i][j];
#else
            float different = (first ? 0.f : mismatch[idx]) + diff[i][j];
#endif
            overlap[idx] = total;
            mismatch[idx] = different;
            if (mirror) {
                long long transposed = (long long)c * n + r;
                overlap[transposed] = total;
                mismatch[transposed] = different;
            }
        }
    }
}
