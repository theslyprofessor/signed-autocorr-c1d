/*
 * Standalone zero-float C99 3-prime 60-bit NTT/CRT verifier for C_1d.
 * Scans all 2*N - 1 = 26,214,399 interior knots of the patched N = 13,107,200
 * int64le witness (applying the 4-cell patch to [NW2026-1dB]) using three
 * 58..61-bit NTT primes whose product exceeds 2^178 (zero floating-point ops).
 *
 * Build: clang -O3 -o verify_c1d_ntt verify_c1d_ntt.c
 * Run:   ./verify_c1d_ntt /path/to/nw_1d.i64le
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

typedef __uint128_t u128;
typedef __int128_t i128;

static const uint64_t MODS[3] = {
    180143985094819841ULL,
    1261007895663738881ULL,
    2053641430080946177ULL
};
static const uint64_t ROOTS[3] = {6ULL, 6ULL, 7ULL};

static inline uint64_t mul_mod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)(((u128)a * b) % m);
}
static uint64_t pow_mod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1;
    while (e) {
        if (e & 1) r = mul_mod(r, a, m);
        a = mul_mod(a, a, m);
        e >>= 1;
    }
    return r;
}
static void ntt(uint64_t *a, size_t n, uint64_t mod, uint64_t root, int inv) {
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { uint64_t t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        uint64_t wlen = pow_mod(root, (mod - 1) / len, mod);
        if (inv) wlen = pow_mod(wlen, mod - 2, mod);
        size_t half = len >> 1;
        for (size_t i = 0; i < n; i += len) {
            uint64_t w = 1;
            for (size_t j = 0; j < half; j++) {
                uint64_t u = a[i + j];
                uint64_t v = mul_mod(a[i + j + half], w, mod);
                uint64_t x = u + v; if (x >= mod) x -= mod;
                uint64_t y = u >= v ? u - v : u + mod - v;
                a[i + j] = x;
                a[i + j + half] = y;
                w = mul_mod(w, wlen, mod);
            }
        }
    }
    if (inv) {
        uint64_t inv_n = pow_mod(n, mod - 2, mod);
        for (size_t i = 0; i < n; i++) a[i] = mul_mod(a[i], inv_n, mod);
    }
}
static void print_i128(i128 x) {
    if (x < 0) { putchar('-'); x = -x; }
    char buf[64]; int idx = 0;
    if (x == 0) buf[idx++] = '0';
    while (x > 0) { buf[idx++] = '0' + (int)(x % 10); x /= 10; }
    while (idx--) putchar(buf[idx]);
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <nw_1d.i64le>\n", argv[0]);
        return 2;
    }
    const size_t N = 13107200;
    const size_t L = 1ULL << 25;
    int64_t *w = malloc(N * sizeof(int64_t));
    if (!w) return 1;
    FILE *f = fopen(argv[1], "rb");
    if (!f || fread(w, sizeof(int64_t), N, f) != N) {
        fprintf(stderr, "Failed to read %zu int64le entries\n", N);
        return 1;
    }
    fclose(f);

    /* Apply the exact 4-cell integer patch */
    w[1894400] -= 2425;
    w[3532800] -= 9761;
    w[3840000] -= 1720;
    w[4147200] -= 1094;

    i128 S = 0;
    for (size_t i = 0; i < N; i++) S += w[i];

    uint64_t *res[3];
    for (int p = 0; p < 3; p++) {
        uint64_t m = MODS[p];
        uint64_t *a = calloc(L, sizeof(uint64_t));
        if (!a) return 1;
        for (size_t i = 0; i < N; i++) {
            int64_t v = w[i] % (int64_t)m;
            if (v < 0) v += (int64_t)m;
            a[i] = (uint64_t)v;
        }
        ntt(a, L, m, ROOTS[p], 0);
        for (size_t i = 0; i < L; i++) a[i] = mul_mod(a[i], a[i], m);
        ntt(a, L, m, ROOTS[p], 1);
        res[p] = a;
    }

    uint64_t m0 = MODS[0], m1 = MODS[1], m2 = MODS[2];
    uint64_t inv01 = pow_mod(m0 % m1, m1 - 2, m1);
    u128 m01 = (u128)m0 * m1;
    uint64_t inv012 = pow_mod((uint64_t)(m01 % m2), m2 - 2, m2);

    i128 M_max = 0;
    size_t k_max = 0;
    int sgn_max = 1;
    for (size_t k = 0; k < 2 * N - 1; k++) {
        uint64_t r0 = res[0][k], r1 = res[1][k], r2 = res[2][k];
        uint64_t x1 = mul_mod((r1 >= r0 % m1 ? r1 - r0 % m1 : r1 + m1 - r0 % m1), inv01, m1);
        u128 v01 = (u128)r0 + (u128)m0 * x1;
        uint64_t v01_m2 = (uint64_t)(v01 % m2);
        uint64_t x2 = mul_mod((r2 >= v01_m2 ? r2 - v01_m2 : r2 + m2 - v01_m2), inv012, m2);
        i128 val;
        if (x2 > m2 / 2) {
            u128 mag = (u128)(m2 - x2) * m01 - v01;
            val = -(i128)mag;
        } else {
            val = (i128)(v01 + (u128)x2 * m01);
        }
        i128 av = val < 0 ? -val : val;
        if (av > M_max) { M_max = av; k_max = k; sgn_max = (val >= 0 ? 1 : -1); }
    }
    printf("N=%zu\nS=", N); print_i128(S);
    printf("\nM="); print_i128(M_max);
    printf("\nk=%zu\nsgn=%d\n", k_max, sgn_max);
    return 0;
}
