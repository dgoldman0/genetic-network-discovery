/* Select disjoint comparison pairs from each endpoint's ranked components.
   Caller supplies int32 component numbers in [0,n) and validated indices. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

int regional_peers(int n, int count, int limit, const int32_t *a, const int32_t *b,
                   const int32_t *family, const int32_t *lookup,
                   const int32_t *order, const float *match,
                   int32_t *pairs, float *weights) {
    int *seen = calloc((size_t)n, sizeof *seen);
    if (!seen) return -1;
    for (int p=0; p<count; ++p) {
        int stamp=p+1, row[2]={lookup[a[p]], lookup[b[p]]}, cursor[2]={0,0};
        seen[family[a[p]]] = seen[family[b[p]]] = stamp;
        for (int j=0; j<limit; ++j) {
            int pick[2], ok=1;
            for (int k=0; k<2; ++k) {
                int side=(j+k)%2, x=-1;
                while (cursor[side]<n) {
                    int candidate=order[row[side]*n+cursor[side]++];
                    if (match[row[side]*n+candidate]<=0) break;
                    if (seen[family[candidate]]==stamp) continue;
                    x=candidate;
                    break;
                }
                if (x<0) { ok=0; break; }
                pick[side]=x;
                seen[family[x]]=stamp;
            }
            if (!ok) break;
            int u=pick[0], v=pick[1];
            pairs[p*limit+j] = u<v ? u*n+v : v*n+u;
            weights[p*limit+j] = sqrtf(match[row[0]*n+u]*match[row[1]*n+v]);
        }
    }
    free(seen);
    return 0;
}
