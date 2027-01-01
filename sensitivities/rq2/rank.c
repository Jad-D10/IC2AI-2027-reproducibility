/* Integer whole-scenario bootstrap. Sorted finite values with scenario indices.
 * Each value appears w[case] times in a draw. No interpolation of an odd median. */
#include <stdint.h>
#include <math.h>

void medians(int length, int draws, int cases, const double *sorted, const int32_t *id,
             const int16_t *weights, double *out)
{
    for (int b=0; b<draws; ++b) {
        const int16_t *w = weights + b*cases;
        int n=0, count=0, i=0;
        for (int j=0; j<length; ++j) n += w[id[j]];
        if (!n) {
            out[b] = NAN;
            continue;
        }
        while (count <= (n-1)/2) count += w[id[i++]];
        const double left = sorted[i-1];
        while (count <= n/2) count += w[id[i++]];
        out[b] = (left+sorted[i-1])*.5;
    }
}
