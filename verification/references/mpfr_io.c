/* Keep the MPFR object layout and the variadic formatting call on the C side. */
#include <stdlib.h>
#include <string.h>
#include <mpfr.h>

void allocate_numbers(void *x[], int n, int bits)
{
    mpfr_t *storage = malloc(n * sizeof *storage);
    if (!storage) abort();
    for (int i = 0; i < n; ++i) {
        x[i] = storage[i];
        mpfr_init2(x[i], bits);
    }
}

void release_numbers(void *x[], int n)
{
    for (int i = 0; i < n; ++i) mpfr_clear(x[i]);
    free(x[0]);
}

void format_number(const void *x, const char *fmt, char *out, size_t capacity)
{
    int n = mpfr_snprintf(out, capacity, fmt, (mpfr_srcptr)x);
    if (n < 0 || (size_t)n >= capacity) abort();
    memset(out + n, 0, capacity - (size_t)n);
}
