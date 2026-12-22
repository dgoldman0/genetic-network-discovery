/* Random priority thinning of a sorted map, and a subset of the forward indices
   with exactly the same cardinality. All state belongs to a single draw. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static uint64_t next64(uint64_t *state) {
    uint64_t z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static void shuffle(int *order, int n, uint64_t state) {
    for (int i = 0; i < n; ++i) order[i] = i;
    for (int i = n-1; i > 0; --i) {
        uint64_t width = (uint64_t)i+1, x;
        do { x = next64(&state); } while (x < (-width) % width);
        int j = (int)(x % width);
        int tmp = order[i];
        order[i] = order[j];
        order[j] = tmp;
    }
}

int marker_draw(int n, const double *cm, double gap, uint64_t seed,
                int nf, const int *forward, int *kept, int *control) {
    if (n <= 0 || nf <= 0 || nf > n || !(gap > 0)) return -1;
    for (int i = 0; i < n; i++)
        if (!isfinite(cm[i]) || (i && cm[i] < cm[i-1])) return -2;
    int *order = malloc((size_t)n * sizeof(int));
    unsigned char *status = calloc((size_t)n, 1);
    if (!order || !status) {
        free(order);
        free(status);
        return -3;
    }
    shuffle(order, n, seed);
    for (int k = 0; k < n; k++) {
        int i = order[k];
        if (status[i]) continue;
        status[i] = 2;
        for (int j = i-1; j >= 0 && cm[i]-cm[j] < gap; --j) status[j] = 1;
        for (int j = i+1; j < n && cm[j]-cm[i] < gap; ++j) status[j] = 1;
    }
    int count = 0;
    for (int i = 0; i < n; i++)
        if (status[i] == 2) kept[count++] = i;
    /* On a sorted map greedy forward selection has maximum cardinality. */
    if (count <= nf) {
        shuffle(order, nf, seed ^ UINT64_C(0x8000000000000000));
        memset(status, 0, (size_t)nf);
        for (int i = 0; i < count; i++) status[order[i]] = 1;
        int j = 0;
        for (int i = 0; i < nf; i++)
            if (status[i]) control[j++] = forward[i];
    } else {
        count = -4;
    }
    free(status);
    free(order);
    return count;
}
