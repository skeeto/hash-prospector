/* xmx64: evaluate and search 64-bit xorshift-multiply mixers
 *
 *   x ^= x >> s[0]; x *= m[0]; ... x ^= x >> s[R-1]; x *= m[R-1];
 *   x ^= x >> s[R];
 *
 * Instead of a sampled avalanche score, whose noise floor swamps the
 * differences between good 64-bit mixers, every mixer is measured with a
 * deterministic battery whose statistics are reported in standard
 * deviations (sigma) above what a random permutation would show:
 *
 *   bit   output differences for x ^ 2^j: each output bit, and the XOR of
 *         each pair of output bits (second order)
 *   add   the same for x + 2^j, how neighboring keys and counters differ
 *   two   each output bit for two-bit input differences x ^ 2^i ^ 2^j
 *   low   low-entropy inputs: rotated, reversed and complemented counters
 *         (Evensen's RRC streams), tested with Gap-16 and binary-rank tests
 *         like PractRand's; scored as the doublings by which the 256
 *         streams fall short of the test length. Calibrated against
 *         PractRand RRC runs on 14 mixers: Spearman 0.87 per subtest, 0.95
 *         on mixer means.
 *
 * Real flaws grow linearly with the number of samples while noise stays
 * near 1 sigma, so the search raises the sample count as it improves.
 * Exact linear relations among output differences (some output bits
 * always XOR to a constant) are found with GF(2) linear algebra. Those
 * under single-bit and additive differences rank ahead of everything
 * else by default.
 *
 * This is free and unencumbered software released into the public domain.
 */
#define _POSIX_C_SOURCE 200112L
#include <ctype.h>
#include <math.h>
#include <signal.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#  include <omp.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
#  define POPCNT(x) __builtin_popcountll(x)
#  define TOPBIT(x) (63 - __builtin_clzll(x))
#else
static int
POPCNT(uint64_t x)
{
    x -= (x >> 1) & 0x5555555555555555;
    x = (x & 0x3333333333333333) + ((x >> 2) & 0x3333333333333333);
    x = (x + (x >> 4)) & 0x0f0f0f0f0f0f0f0f;
    return (int)((x * 0x0101010101010101) >> 56);
}
static int
TOPBIT(uint64_t x)
{
    int b = 0;
    while (x >>= 1) b++;
    return b;
}
#endif

#define MAXR      4      // most rounds supported
#define RELSAMP   320    // samples for exact-relation detection
#define ZFAIL     6.5    // per-test threshold for low-entropy stream failure
#define TARGET    30.0   // search: double samples once total sigma drops below
#define DETECT    6.0    // sigma at which a family counts as "detected"
#define NTOP      5      // search: finalists to verify

enum {F_BIT1, F_BITP, F_ADD1, F_ADDP, F_TWO1, F_LOW, NFAM};
static const char *famname[NFAM] = {
    "bit", "bit-pairs", "add", "add-pairs", "two", "low"
};
static double weight[NFAM] = {1, 1, 1, 1, 1.0/64, 1};
static double relweight = -1;   // < 0: exact relations compare first
static volatile sig_atomic_t stop;

/* Mixers */

struct mixer {
    int r;
    int s[MAXR + 1];
    uint64_t m[MAXR];
};

static inline uint64_t
mix(const struct mixer *h, uint64_t x)
{
    switch (h->r) {
    case 2:
        x ^= x >> h->s[0]; x *= h->m[0];
        x ^= x >> h->s[1]; x *= h->m[1];
        return x ^ x >> h->s[2];
    case 3:
        x ^= x >> h->s[0]; x *= h->m[0];
        x ^= x >> h->s[1]; x *= h->m[1];
        x ^= x >> h->s[2]; x *= h->m[2];
        return x ^ x >> h->s[3];
    }
    for (int i = 0; i < h->r; i++) {
        x ^= x >> h->s[i];
        x *= h->m[i];
    }
    return x ^ x >> h->s[h->r];
}

// mx3 (Jon Maiga): passes Evensen's RRC test to 2^42 bytes
static uint64_t
strong(uint64_t x)
{
    x ^= x >> 32; x *= 0xbea225f9eb34556d;
    x ^= x >> 29; x *= 0xbea225f9eb34556d;
    x ^= x >> 32; x *= 0xbea225f9eb34556d;
    return x ^ x >> 29;
}

static uint64_t
rand64(uint64_t *s)
{
    *s += 0x9e3779b97f4a7c15;
    return strong(*s);
}

static int
mixer_parse(struct mixer *h, const char *str)
{
    // shift multiplier shift ... shift, in any of " ,[]"
    long v[2*MAXR + 2];
    uint64_t mv[MAXR + 1];
    int n = 0;
    const char *p = str;
    memset(h, 0, sizeof(*h));
    for (;;) {
        while (*p && strchr(" \t,[]", *p)) p++;
        if (!*p) break;
        if (n == 2*MAXR + 1) return 0;
        char *end;
        if (n % 2 == 0) {
            v[n] = strtol(p, &end, 10);
            if (end == p || v[n] < 1 || v[n] > 63) return 0;
        } else {
            mv[n/2] = strtoull(p, &end, 16);
            if (end == p || !(mv[n/2] & 1)) return 0;
        }
        if (*end && !strchr(" \t,[]", *end)) return 0;
        p = end;
        n++;
    }
    if (n < 3 || n % 2 == 0) return 0;
    h->r = n / 2;
    for (int i = 0; i <= h->r; i++) h->s[i] = (int)v[2*i];
    for (int i = 0; i < h->r; i++) h->m[i] = mv[i];
    return 1;
}

static char *
mixer_str(const struct mixer *h, char *buf)
{
    char *p = buf;
    p += sprintf(p, "[");
    for (int i = 0; i < h->r; i++)
        p += sprintf(p, "%d %016llx ", h->s[i], (unsigned long long)h->m[i]);
    sprintf(p, "%d]", h->s[h->r]);
    return buf;
}

static uint64_t
modinv64(uint64_t a)
{
    uint64_t x = a;   // correct to 3 bits, doubles each step
    for (int i = 0; i < 5; i++) x *= 2 - a*x;
    return x;
}

static uint64_t
unxorshift(uint64_t x, int s)
{
    uint64_t r = x;
    for (int i = s; i < 64; i += s) r ^= x >> i;
    return r;
}

static uint64_t
unmix(const struct mixer *h, uint64_t x)
{
    x = unxorshift(x, h->s[h->r]);
    for (int i = h->r - 1; i >= 0; i--) {
        x *= modinv64(h->m[i]);
        x = unxorshift(x, h->s[i]);
    }
    return x;
}

static void
print_xs(int s, int inverse)
{
    printf("    x ^=");
    for (int i = s; i < 64; i += s) {
        printf(" %sx >> %d", i == s ? "" : "^ ", i);
        if (!inverse) break;
    }
    printf(";\n");
}

static void
print_c(const struct mixer *h)
{
    char buf[256];
    printf("// %s\nuint64_t\nhash(uint64_t x)\n{\n", mixer_str(h, buf));
    for (int i = 0; i < h->r; i++) {
        print_xs(h->s[i], 0);
        printf("    x *= 0x%016llx;\n", (unsigned long long)h->m[i]);
    }
    print_xs(h->s[h->r], 0);
    printf("    return x;\n}\n\n// inverse\nuint64_t\nhash_r(uint64_t x)\n{\n");
    print_xs(h->s[h->r], 1);
    for (int i = h->r - 1; i >= 0; i--) {
        printf("    x *= 0x%016llx;\n", (unsigned long long)modinv64(h->m[i]));
        print_xs(h->s[i], 1);
    }
    printf("    return x;\n}\n");
}

/* Bit-sliced counting */

// Transpose a 64x64 bit matrix: bit j of a[i] <-> bit i of a[j].
static void
transpose64(uint64_t a[64])
{
    uint64_t m = 0x00000000ffffffff;
    for (int j = 32; j; j >>= 1, m ^= m << j) {
        for (int k = 0; k < 64; k = ((k | j) + 1) & ~j) {
            uint64_t t = (a[k] ^ (a[k | j] >> j)) & m;
            a[k] ^= t;
            a[k | j] ^= t << j;
        }
    }
}

// Count, for transposed words d, single bits and XORs of bit pairs.
static void
count12(const uint64_t d[64], uint32_t c1[64], uint32_t c2[2016])
{
    for (int k = 0; k < 64; k++) c1[k] += POPCNT(d[k]);
    for (int k = 0; k < 63; k++) {
        uint64_t dk = d[k];
        for (int l = k + 1; l < 64; l++) *c2++ += POPCNT(dk ^ d[l]);
    }
}

static double
zbin(double c, double n)
{
    return (c - n/2) / sqrt(n/4);
}

// Wilson-Hilferty: chi-square with df degrees of freedom to a z-score
static double
chi2z(double x, double df)
{
    double t = 2 / (9*df);
    return (cbrt(x/df) - (1 - t)) / sqrt(t);
}

/* Scores */

struct score {
    double chi[NFAM];   // sum of (z^2 - 1), i.e. chi-square excess
    double dof[NFAM];   // bins (degrees of freedom)
    double n[NFAM];     // samples per bin
    double wz[NFAM];    // largest |z|
    int wa[NFAM], wb[NFAM];   // its location
    int rel[4];         // exact relations: bit, add, two, xs (-1 unknown)
    double total;       // weighted sum of sigma
};

static double
sigma(const struct score *s, int f)
{
    if (f == F_LOW) return s->chi[f];   // shortfall in stream doublings
    return s->dof[f] > 0 ? s->chi[f] / sqrt(2*s->dof[f]) : 0;
}

static void
score_total(struct score *s)
{
    s->total = 0;
    for (int f = 0; f < NFAM; f++) s->total += weight[f] * sigma(s, f);
}

static void
score_bin(struct score *s, int f, double z, int a, int b)
{
    s->chi[f] += z*z - 1;
    s->dof[f] += 1;
    if (fabs(z) > s->wz[f]) {
        s->wz[f] = fabs(z);
        s->wa[f] = a;
        s->wb[f] = b;
    }
}

// Is a better than b? Exact relations under single-bit and additive
// differences first (unless weighted), then total sigma.
static int
better(const struct score *a, const struct score *b)
{
    double ra = a->rel[0] + a->rel[1], rb = b->rel[0] + b->rel[1];
    if (relweight < 0) {
        if (ra != rb) return ra < rb;
        return a->total < b->total;
    }
    return a->total + relweight*ra < b->total + relweight*rb;
}

/* Inputs: one shared array per input set ("common random numbers") */

#define NSETS 2
static uint64_t *inputs[NSETS];
static long ninputs[NSETS];

static const uint64_t *
get_inputs(int set, long n)
{
    if (ninputs[set] < n) {
        free(inputs[set]);
        inputs[set] = malloc(n * sizeof(uint64_t));
        if (!inputs[set]) {
            fprintf(stderr, "xmx64: out of memory\n");
            exit(EXIT_FAILURE);
        }
        uint64_t base = strong(strong(0x786d783634 + set));
        for (long i = 0; i < n; i++) inputs[set][i] = strong(base + i);
        ninputs[set] = n;
    }
    return inputs[set];
}

/* Differential families: bit, add, two */

#define TWOEVERY 4   // the two-bit family uses every 4th block of samples

struct dacc {
    long n, ntwo;
    uint32_t c1[2][64][64];
    uint32_t cp[2][64][2016];
    uint32_t ct[2016][64];
};

static void
pair_index(int p, int *i, int *j)
{
    int a = 0;
    while (p >= 63 - a) {
        p -= 63 - a;
        a++;
    }
    *i = a;
    *j = a + 1 + p;
}

static void
diff_block(const struct mixer *h, const uint64_t *x, int dotwo, struct dacc *a)
{
    uint64_t f0[64], d[64];
    for (int i = 0; i < 64; i++) f0[i] = mix(h, x[i]);
    for (int j = 0; j < 64; j++) {
        uint64_t b = (uint64_t)1 << j;
        for (int i = 0; i < 64; i++) d[i] = f0[i] ^ mix(h, x[i] ^ b);
        transpose64(d);
        count12(d, a->c1[0][j], a->cp[0][j]);
        for (int i = 0; i < 64; i++) d[i] = f0[i] ^ mix(h, x[i] + b);
        transpose64(d);
        count12(d, a->c1[1][j], a->cp[1][j]);
    }
    a->n += 64;
    if (!dotwo) return;
    int p = 0;
    for (int bi = 0; bi < 63; bi++) {
        for (int bj = bi + 1; bj < 64; bj++, p++) {
            uint64_t b = (uint64_t)1 << bi | (uint64_t)1 << bj;
            for (int i = 0; i < 64; i++) d[i] = f0[i] ^ mix(h, x[i] ^ b);
            transpose64(d);
            for (int k = 0; k < 64; k++) a->ct[p][k] += POPCNT(d[k]);
        }
    }
    a->ntwo += 64;
}

static void
dacc_merge(struct dacc *dst, const struct dacc *src)
{
    dst->n += src->n;
    dst->ntwo += src->ntwo;
    uint32_t *a = &dst->c1[0][0][0];
    const uint32_t *b = &src->c1[0][0][0];
    size_t n = (sizeof(*dst) - offsetof(struct dacc, c1)) / sizeof(uint32_t);
    for (size_t i = 0; i < n; i++) a[i] += b[i];
}

static void
dacc_score(const struct dacc *a, struct score *s)
{
    for (int kind = 0; kind < 2; kind++) {
        int f1 = kind ? F_ADD1 : F_BIT1, fp = kind ? F_ADDP : F_BITP;
        s->n[f1] = s->n[fp] = (double)a->n;
        for (int j = 0; j < 64; j++) {
            for (int k = 0; k < 64; k++)
                score_bin(s, f1, zbin(a->c1[kind][j][k], a->n), j, k);
            for (int p = 0; p < 2016; p++) {
                int k, l;
                pair_index(p, &k, &l);
                score_bin(s, fp, zbin(a->cp[kind][j][p], a->n), j, k*64 + l);
            }
        }
    }
    if (a->ntwo) {
        s->n[F_TWO1] = (double)a->ntwo;
        for (int p = 0; p < 2016; p++)
            for (int k = 0; k < 64; k++)
                score_bin(s, F_TWO1, zbin(a->ct[p][k], a->ntwo), p, k);
    }
}

/* Low-entropy streams: x_n = ror(T(n), r) */

static uint64_t
rev64(uint64_t x)
{
    x = (x & 0x5555555555555555) << 1 | ((x >> 1) & 0x5555555555555555);
    x = (x & 0x3333333333333333) << 2 | ((x >> 2) & 0x3333333333333333);
    x = (x & 0x0f0f0f0f0f0f0f0f) << 4 | ((x >> 4) & 0x0f0f0f0f0f0f0f0f);
    x = (x & 0x00ff00ff00ff00ff) << 8 | ((x >> 8) & 0x00ff00ff00ff00ff);
    x = (x & 0x0000ffff0000ffff) << 16 | ((x >> 16) & 0x0000ffff0000ffff);
    return x << 32 | x >> 32;
}

static uint64_t
rrc_input(int type, int rot, uint64_t n)
{
    uint64_t x = type & 1 ? rev64(n) : n;
    if (type & 2) x = ~x;
    return rot ? x >> rot | x << (64 - rot) : x;
}

/* Gap tests, after PractRand's Gap-16: the distance between repeats of
 * each 16-bit value, binned by log2, against the geometric distribution.
 * Applied to the raw 16-bit chunks and to low-bit extractions like
 * PractRand's [LowN/32] and [LowN/64] transforms.
 */
enum {
    G_RAW, G_LOW8_32, G_LOW4_32, G_LOW1_32, G_LOW1_64,
    G_LOW1_8, G_LOW1_16, G_LOW4_16, G_LOW8_64, NGAP
};
static const char *gapname[NGAP + 1] = {
    "gap16", "[Low8/32]gap16", "[Low4/32]gap16", "[Low1/32]gap16",
    "[Low1/64]gap16", "[Low1/8]gap16", "[Low1/16]gap16", "[Low4/16]gap16",
    "[Low8/64]gap16", "brank64"
};
#define GAPLOGMAX 28
#define GAPFINE   65536   // each gap below this has its own bin, like
#define GAPBINS   (GAPFINE + 64)   // PractRand; then quarter-octaves

static int
gap_bin(uint32_t g)
{
    if (g < GAPFINE) return (int)g;
    int t = TOPBIT(g);
    return GAPFINE + 4*(t - 16) + (int)((g >> (t - 2)) & 3);
}

struct gap {
    uint32_t last[65536];   // entries <= base belong to earlier streams
    uint32_t base, pos, acc, nacc;
    uint32_t bins[GAPBINS];
};

static void
gap_reset(struct gap *g)
{
    if (g->pos > 0xc0000000) {
        memset(g->last, 0, sizeof(g->last));
        g->pos = 0;
    }
    g->base = g->pos;
    g->acc = g->nacc = 0;
    memset(g->bins, 0, sizeof(g->bins));
}

static void
gap_push(struct gap *g, uint32_t v)
{
    uint32_t pos = ++g->pos, l = g->last[v];
    if (l > g->base) g->bins[gap_bin(pos - l)]++;
    g->last[v] = pos;
}

static void
gap_bits(struct gap *g, uint32_t bits, int nbits)
{
    g->acc |= bits << g->nacc;
    g->nacc += nbits;
    if (g->nacc == 16) {
        gap_push(g, g->acc);
        g->acc = g->nacc = 0;
    }
}

// Expected gap counts per log2 bin among n values of 16 bits.
static const double *
gap_expected(int logn)
{
    static double *table[GAPLOGMAX + 1];
    static volatile int ready[GAPLOGMAX + 1];
    if (!ready[logn]) {
        #pragma omp critical(gapexp)
        if (!ready[logn]) {
            double p = 1.0 / 65536, q = 1 - p, n = ldexp(1, logn), w = p;
            double *e = calloc(GAPBINS, sizeof(double));
            for (uint64_t g = 1; g < (uint64_t)1 << logn; g++) {
                e[gap_bin((uint32_t)g)] += w * (n - (double)g);
                w *= q;
            }
            table[logn] = e;
            ready[logn] = 1;
        }
    }
    return table[logn];
}

// Chi-square of a gap tracker; adds to chi/dof and returns its z-score.
static double
gap_score(const struct gap *g, double *chi, double *dof)
{
    uint32_t n = g->pos - g->base;
    if (n < 4096 || (n & (n - 1))) return 0;
    const double *e = gap_expected(TOPBIT(n));
    double c = 0, ee = 0, oo = 0;
    int groups = 0;
    for (int b = 0; b < GAPBINS; b++) {
        ee += e[b];
        oo += g->bins[b];
        if (ee >= 10) {
            c += (oo - ee) * (oo - ee) / ee;
            groups++;
            ee = oo = 0;
        }
    }
    if (ee > 0 && groups) {   // remainder: fold into a final group
        c += (oo - ee) * (oo - ee) / (ee > 1 ? ee : 1);
        groups++;
    }
    if (!groups) return 0;
    *chi += c - groups;
    *dof += groups;
    return chi2z(c, groups);
}

// Which low-entropy tests run (calibrated against PractRand)
enum {LT_BIT = 1, LT_PAIR = 2, LT_LAG = 4, LT_BYTE = 8, LT_GAP = 16};
static int lowtests = LT_BIT | LT_GAP;   // agree best with PractRand
static int lowcap = 16;   // longest stream in scores, log2 outputs
// Gap tests in use. [Low4/16] added nothing in calibration; raw gap16
// looked redundant there too, but it is what PractRand failed first on
// counters with the strongest search result, so it stays.
static int gapmask = ~(1 << 7);

static int rank_insert(uint64_t basis[64], uint64_t v);

struct lacc {
    long n;
    uint64_t prevt[64], prevy;
    uint32_t c1[64], cp[2016], lag[64][64];
    uint32_t hy[8][256], hx[8][256], hd[8][256];
    struct gap gap[NGAP];
    uint32_t brank[4];
};

static void
low_block(const struct mixer *h, int type, int rot, struct lacc *a)
{
    uint64_t y[64], t[64];
    for (int i = 0; i < 64; i++) y[i] = mix(h, rrc_input(type, rot, a->n + i));
    if (lowtests & LT_GAP) {
        for (int i = 0; i < 64; i++) {
            uint64_t v = y[i];
            if (gapmask >> G_RAW & 1)
                for (int k = 0; k < 64; k += 16) gap_push(&a->gap[G_RAW], (v >> k) & 0xffff);
            gap_push(&a->gap[G_LOW8_32], (v & 0xff) | ((v >> 24) & 0xff00));
            gap_bits(&a->gap[G_LOW4_32], (v & 0xf) | ((v >> 28) & 0xf0), 8);
            gap_bits(&a->gap[G_LOW1_32], (v & 1) | ((v >> 31) & 2), 2);
            gap_bits(&a->gap[G_LOW1_64], v & 1, 1);
            uint32_t b8 = 0;   // bit 0 of each byte
            for (int k = 0; k < 8; k++) b8 |= (uint32_t)(v >> 8*k & 1) << k;
            gap_bits(&a->gap[G_LOW1_8], b8, 8);
            gap_bits(&a->gap[G_LOW1_16],
                     (uint32_t)((v & 1) | (v >> 15 & 2) | (v >> 30 & 4) | (v >> 45 & 8)), 4);
            if (gapmask >> G_LOW4_16 & 1)
                gap_push(&a->gap[G_LOW4_16],
                     (uint32_t)((v & 0xf) | (v >> 12 & 0xf0) | (v >> 24 & 0xf00) |
                                (v >> 36 & 0xf000)));
            gap_bits(&a->gap[G_LOW8_64], (uint32_t)(v & 0xff), 8);
        }
        // binary rank of every 4th 64x64 block of outputs
        if (!(a->n & 255)) {
            uint64_t basis[64] = {0};
            int rank = 0;
            for (int i = 0; i < 64; i++) rank += rank_insert(basis, y[i]);
            a->brank[64 - rank > 3 ? 3 : 64 - rank]++;
        }
    }
    for (int i = 0; i < 64 && (lowtests & LT_BYTE); i++) {
        for (int b = 0; b < 8; b++) a->hy[b][(y[i] >> 8*b) & 255]++;
        if (i || a->n) {
            uint64_t p = i ? y[i-1] : a->prevy;
            uint64_t dx = y[i] ^ p, dd = y[i] - p;
            for (int b = 0; b < 8; b++) {
                a->hx[b][(dx >> 8*b) & 255]++;
                a->hd[b][(dd >> 8*b) & 255]++;
            }
        }
    }
    if (lowtests & (LT_BIT | LT_PAIR | LT_LAG)) {
        memcpy(t, y, sizeof(t));
        transpose64(t);   // t[k] bit i = bit k of y[i]
        if (lowtests & LT_PAIR) count12(t, a->c1, a->cp);
        else for (int k = 0; k < 64; k++) a->c1[k] += POPCNT(t[k]);
    }
    if (lowtests & LT_LAG) {
        // lag 1: bit k of y[i-1] XOR bit l of y[i]
        uint64_t valid = a->n ? ~(uint64_t)0 : ~(uint64_t)1;
        for (int k = 0; k < 64; k++) {
            uint64_t sk = (t[k] << 1 | a->prevt[k] >> 63) & valid;
            for (int l = 0; l < 64; l++)
                a->lag[k][l] += POPCNT((sk ^ t[l]) & valid);
        }
    }
    memcpy(a->prevt, t, sizeof(t));
    a->prevy = y[63];
    a->n += 64;
}

// Statistics of a stream so far, into family F_LOW of s; returns max |z|.
static double
low_score(const struct lacc *a, struct score *s, int stream)
{
    double n = (double)a->n, m = n - 1, worst = 0;
    struct score t;
    memset(&t, 0, sizeof(t));
    if (lowtests & LT_BIT)
        for (int k = 0; k < 64; k++)
            score_bin(&t, F_LOW, zbin(a->c1[k], n), stream, k);
    if (lowtests & LT_PAIR)
        for (int p = 0; p < 2016; p++)
            score_bin(&t, F_LOW, zbin(a->cp[p], n), stream, 64 + p);
    if (lowtests & LT_LAG)
        for (int k = 0; k < 64; k++)
            for (int l = 0; l < 64; l++)   // n-1 adjacent pairs
                score_bin(&t, F_LOW, zbin(a->lag[k][l], m), stream, 4096 + k*64 + l);
    worst = t.wz[F_LOW];
    if (lowtests & LT_GAP) {
        for (int g = 0; g < NGAP; g++) {
            if (!(gapmask >> g & 1)) continue;
            double z = gap_score(&a->gap[g], &t.chi[F_LOW], &t.dof[F_LOW]);
            if (z > worst) {
                worst = z;
                t.wz[F_LOW] = z;
                t.wa[F_LOW] = stream;
                t.wb[F_LOW] = 8192 + g;
            }
        }
    }
    if ((lowtests & LT_GAP) && n >= 256*64) {
        // P(rank deficiency 0, 1, 2, 3+) of a random 64x64 GF(2) matrix
        static const double pr[4] = {0.288788, 0.577576, 0.128350, 0.005286};
        double blocks = n / 256, c = 0;
        for (int d = 0; d < 4; d++) {
            double e = blocks * pr[d], o = a->brank[d] - e;
            c += o*o / e;
        }
        t.chi[F_LOW] += c - 3;
        t.dof[F_LOW] += 3;
        double z = chi2z(c, 3);
        if (z > worst) {
            worst = z;
            t.wz[F_LOW] = z;
            t.wa[F_LOW] = stream;
            t.wb[F_LOW] = 8192 + NGAP;
        }
    }
    if ((lowtests & LT_BYTE) && n >= 256*16) {
        const uint32_t (*hs[3])[256] = {a->hy, a->hx, a->hd};
        for (int w = 0; w < 3; w++) {
            double cnt = w ? m : n, e = cnt / 256;
            for (int b = 0; b < 8; b++) {
                double c = 0;
                for (int v = 0; v < 256; v++) {
                    double d = hs[w][b][v] - e;
                    c += d*d / e;
                }
                t.chi[F_LOW] += c - 255;
                t.dof[F_LOW] += 255;
                double z = chi2z(c, 255);
                if (z > worst) worst = z;
            }
        }
    }
    double zs = t.dof[F_LOW] > 0 ? t.chi[F_LOW] / sqrt(2*t.dof[F_LOW]) : 0;
    if (zs > worst) worst = zs;
    if (s) {
        s->chi[F_LOW] += t.chi[F_LOW];
        s->dof[F_LOW] += t.dof[F_LOW];
        s->n[F_LOW] = n;
        if (t.wz[F_LOW] > s->wz[F_LOW]) {
            s->wz[F_LOW] = t.wz[F_LOW];
            s->wa[F_LOW] = t.wa[F_LOW];
            s->wb[F_LOW] = t.wb[F_LOW];
        }
    }
    return worst;
}

// Failure exponent of one stream (log2 bytes, as PractRand reports it),
// doubling from 2^8 outputs; 3 + maxlog + 1 means it passed.
static int
low_failure(const struct mixer *h, int stream, int maxlog, double *z, int *where)
{
    static struct lacc *a;   // one per thread, reused: it's large
    #pragma omp threadprivate(a)
    if (!a) {
        a = calloc(1, sizeof(*a));
        if (!a) {
            fprintf(stderr, "xmx64: out of memory\n");
            exit(EXIT_FAILURE);
        }
    }
    for (int g = 0; g < NGAP; g++) gap_reset(&a->gap[g]);
    memset(a, 0, offsetof(struct lacc, gap));
    memset(a->brank, 0, sizeof(a->brank));
    int result = maxlog + 4;
    for (int c = 8; c <= maxlog; c++) {
        while (a->n < (1L << c)) low_block(h, stream >> 6, stream & 63, a);
        struct score t;
        memset(&t, 0, sizeof(t));
        double w = low_score(a, &t, stream);
        if (w > ZFAIL) {
            *z = w;
            *where = t.wz[F_LOW] >= w ? t.wb[F_LOW] : -1;
            result = c + 3;
            break;
        }
    }
    return result;
}

/* Exact relations: affine GF(2) null space of output differences */

// Reduce v against a basis indexed by highest set bit; returns residue.
static int
rank_insert(uint64_t basis[64], uint64_t v)
{
    while (v) {
        int b = TOPBIT(v);
        if (!basis[b]) {
            basis[b] = v;
            return 1;
        }
        v ^= basis[b];
    }
    return 0;
}

// Number of independent affine relations among output differences for
// input difference delta (kind 0: XOR, 1: add). Optionally one example.
static int
relations(const struct mixer *h, uint64_t delta, int kind, uint64_t *example)
{
    const uint64_t *x = get_inputs(0, RELSAMP);
    uint64_t basis[64] = {0}, v0 = 0;
    int rank = 0;
    for (int i = 0; i < RELSAMP; i++) {
        uint64_t v = mix(h, x[i]) ^ mix(h, kind ? x[i] + delta : x[i] ^ delta);
        if (!i) v0 = v;
        else rank += rank_insert(basis, v ^ v0);
        if (rank == 64) return 0;
    }
    if (example) {
        // reduced row echelon form, then one null-space vector
        uint64_t rows[64];
        int piv[64], nr = 0;
        for (int b = 63; b >= 0; b--)
            if (basis[b]) {
                rows[nr] = basis[b];
                piv[nr++] = b;
            }
        for (int i = 0; i < nr; i++)
            for (int k = 0; k < nr; k++)
                if (k != i && (rows[k] >> piv[i] & 1)) rows[k] ^= rows[i];
        for (int c = 0; c < 64; c++) {
            int isp = 0;
            for (int i = 0; i < nr; i++) isp |= piv[i] == c;
            if (isp) continue;
            uint64_t a = (uint64_t)1 << c;
            for (int i = 0; i < nr; i++)
                if (rows[i] >> c & 1) a |= (uint64_t)1 << piv[i];
            *example = a;
            break;
        }
    }
    return 64 - rank;
}

// Relations summed over a family: 0 bit, 1 add, 2 two, 3 xs
static int
rel_family(const struct mixer *h, int fam, uint64_t *delta, uint64_t *ex)
{
    int total = 0, n = fam == 2 ? 2016 : 64;
    for (int i = 0; i < n; i++) {
        uint64_t d;
        int kind = fam == 1;
        if (fam == 2) {
            int a, b;
            pair_index(i, &a, &b);
            d = (uint64_t)1 << a | (uint64_t)1 << b;
        } else if (fam == 3) {
            d = unxorshift((uint64_t)1 << i, h->s[0]);
        } else {
            d = (uint64_t)1 << i;
        }
        uint64_t e;
        int r = relations(h, d, kind, ex && !total ? &e : 0);
        if (r && ex && !total) {
            *ex = e;
            *delta = d;
        }
        total += r;
    }
    return total;
}

/* Full evaluation */

struct eval {
    int logn;      // samples per difference, log2
    int set;       // input set
    int two;       // compute two-bit relations (slow)
    int par;       // parallelize inside (single-candidate mode)
    int relmax;    // skip statistics above this many scored relations (-1 never)
};

static void
evaluate(const struct mixer *h, const struct eval *e, struct score *s)
{
    memset(s, 0, sizeof(*s));
    long n = 1L << e->logn, nb = n / 64;
    const uint64_t *x = get_inputs(e->set, n);

    s->rel[0] = rel_family(h, 0, 0, 0);
    s->rel[1] = rel_family(h, 1, 0, 0);
    s->rel[2] = e->two ? rel_family(h, 2, 0, 0) : -1;
    s->rel[3] = e->two ? rel_family(h, 3, 0, 0) : -1;
    if (e->relmax >= 0 && s->rel[0] + s->rel[1] > e->relmax) {
        s->total = HUGE_VAL;   // pruned: loses on relations anyway
        return;
    }

    struct dacc *a = calloc(1, sizeof(*a));
    if (!a) {
        fprintf(stderr, "xmx64: out of memory\n");
        exit(EXIT_FAILURE);
    }
    if (e->par) {
        #pragma omp parallel
        {
            struct dacc *t = calloc(1, sizeof(*t));
            #pragma omp for schedule(dynamic, 1)
            for (long b = 0; b < nb; b++)
                diff_block(h, x + 64*b, b % TWOEVERY == 0, t);
            #pragma omp critical
            dacc_merge(a, t);
            free(t);
        }
    } else {
        for (long b = 0; b < nb; b++)
            diff_block(h, x + 64*b, b % TWOEVERY == 0, a);
    }
    dacc_score(a, s);
    free(a);

    // Low-entropy streams: how many doublings each stream falls short of
    // 2^cap outputs, as PractRand would see it (calibrated against RRC).
    int cap = e->logn + 2 < lowcap ? e->logn + 2 : lowcap;
    int fail[256], where[256];
    double fz[256];
    if (e->par) {
        #pragma omp parallel for schedule(dynamic, 1)
        for (int st = 0; st < 256; st++)
            fail[st] = low_failure(h, st, cap, &fz[st], &where[st]);
    } else {
        for (int st = 0; st < 256; st++)
            fail[st] = low_failure(h, st, cap, &fz[st], &where[st]);
    }
    s->n[F_LOW] = ldexp(1, cap);
    s->dof[F_LOW] = 256;
    s->wz[F_LOW] = cap + 4;
    for (int st = 0; st < 256; st++) {
        s->chi[F_LOW] += cap + 4 - fail[st];
        if (fail[st] < s->wz[F_LOW]) {
            s->wz[F_LOW] = fail[st];
            s->wa[F_LOW] = st;
            s->wb[F_LOW] = where[st];
        }
    }
    score_total(s);
}

// Estimated log2 samples until a sigma excess reaches DETECT.
static void
print_detect(double sig, double n)
{
    if (sig < 3)
        printf("  > %4.1f", log2(n));
    else
        printf("    %4.1f", log2(n * DETECT / sig));
}

static const char *rrcname[4] = {"fwd", "rev", "cmp", "rcmp"};

static void
print_bits(uint64_t v)
{
    int first = 1;
    for (int b = 0; b < 64; b++)
        if (v >> b & 1) {
            printf("%s%d", first ? "" : "^", b);
            first = 0;
        }
}

static void
report(const struct mixer *h, int logn, int set, int maxlog)
{
    char buf[256];
    struct eval e = {logn, set, 1, 1, -1};
    struct score s;
    evaluate(h, &e, &s);

    printf("mixer %s\n", mixer_str(h, buf));
    printf("input set %d, 2^%d samples per input difference\n\n", set, logn);
    printf("%-10s %7s %6s %9s %10s %8s  %s\n", "family", "bins", "log2n",
           "sigma", "sum r^2", "detect", "largest bin");
    for (int f = 0; f < F_LOW; f++) {
        double sig = sigma(&s, f);
        printf("%-10s %7.0f %6.1f %9.1f %10.3g", famname[f], s.dof[f],
               log2(s.n[f]), sig, s.chi[f] / s.n[f]);
        print_detect(sig, s.n[f]);
        int a = s.wa[f], b = s.wb[f];
        printf("  z=%.1f ", s.wz[f]);
        switch (f) {
        case F_BIT1: printf("flip %d -> out %d", a, b); break;
        case F_ADD1: printf("+2^%d -> out %d", a, b); break;
        case F_BITP: printf("flip %d -> out %d^%d", a, b/64, b%64); break;
        case F_ADDP: printf("+2^%d -> out %d^%d", a, b/64, b%64); break;
        case F_TWO1: {
            int i, j;
            pair_index(a, &i, &j);
            printf("flip %d,%d -> out %d", i, j, b);
        } break;
        }
        printf("\n");
    }
    {
        int a = s.wa[F_LOW], b = s.wb[F_LOW];
        printf("%-10s %7d %6.0f %9.1f %10s %8s  first failure 2^%.0f bytes: %s r=%d ",
               famname[F_LOW], 256, log2(s.n[F_LOW]), sigma(&s, F_LOW), "-", "-",
               s.wz[F_LOW], rrcname[a >> 6], a & 63);
        if (s.wz[F_LOW] > log2(s.n[F_LOW]) + 3) printf("(none)");
        else if (b >= 8192) printf("%s", gapname[b - 8192]);
        else if (b >= 0 && b < 64) printf("bit %d", b);
        else printf("stream chi-square");
        printf("\n  (low: total doublings by which the 256 counter streams fall short\n"
               "   of 2^%.0f bytes, as PractRand's RRC test would see them)\n",
               log2(s.n[F_LOW]) + 3);
    }
    printf("weighted total sigma %.1f", s.total);
    if (s.total >= 3)
        printf(" (detect at ~2^%.1f samples)\n", log2(ldexp(1, logn) * DETECT / s.total));
    else
        printf(" (nothing detected at 2^%d)\n", logn);

    printf("\nexact relations among output differences (%d samples each):\n", RELSAMP);
    static const char *rn[4] = {
        "x ^ 2^j", "x + 2^j", "x ^ 2^i ^ 2^j", "x ^ unxorshift(2^t)"
    };
    for (int f = 0; f < 4; f++) {
        uint64_t d = 0, ex = 0;
        int r = rel_family(h, f, &d, &ex);
        printf("  %-20s %5d%s", rn[f], r, f < 2 ? " (scored)" : "         ");
        if (r) {
            printf("  e.g. delta %016llx: out ", (unsigned long long)d);
            print_bits(ex);
            printf(" constant");
        }
        printf("\n");
    }

    if (maxlog <= 0) return;
    int fail[256];
    double fz[256];
    int fw[256];
    #pragma omp parallel for schedule(dynamic, 1)
    for (int st = 0; st < 256; st++)
        fail[st] = low_failure(h, st, maxlog, &fz[st], &fw[st]);
    printf("\nlow-entropy streams: failure at log2 bytes (%d = passed 2^%d)\n",
           maxlog + 4, maxlog + 3);
    int worst = 99, pass = 0;
    double sum = 0;
    for (int t = 0; t < 4; t++) {
        printf("  %-5s", rrcname[t]);
        for (int r = 0; r < 64; r++) {
            int v = fail[t*64 + r];
            printf("%s%d", r ? " " : "", v);
            sum += v;
            if (v < worst) worst = v;
            pass += v > maxlog + 3;
        }
        printf("\n");
    }
    printf("  worst 2^%d, mean %.2f, passed %d/256\n", worst, sum / 256, pass);
}

/* Self-test */

static int
selftest(void)
{
    int fails = 0;
    char buf[256];
    uint64_t rng = 1;

    // inverse round trip, rounds 2 and 3
    for (int r = 2; r <= 3; r++) {
        for (int t = 0; t < 100; t++) {
            struct mixer h = {r, {0}, {0}};
            for (int i = 0; i <= r; i++) h.s[i] = 1 + rand64(&rng) % 63;
            for (int i = 0; i < r; i++) h.m[i] = rand64(&rng) | 1;
            struct mixer g;
            if (!mixer_parse(&g, mixer_str(&h, buf)) || memcmp(&g, &h, sizeof(g))) {
                printf("FAIL parse round trip %s\n", buf);
                fails++;
            }
            for (int i = 0; i < 1000; i++) {
                uint64_t x = rand64(&rng);
                if (unmix(&h, mix(&h, x)) != x) {
                    printf("FAIL inverse %s\n", mixer_str(&h, buf));
                    fails++;
                    break;
                }
            }
        }
    }
    printf("inverses ok\n");

    // known exact relation counts
    static const struct {
        const char *name, *p;
        int bit, add;
    } known[] = {
        {"fmix64",  "[33 ff51afd7ed558ccd 33 c4ceb9fe1a85ec53 33]",  0,  0},
        {"mix13",   "[30 bf58476d1ce4e5b9 27 94d049bb133111eb 31]", 34, 28},
        {"moremur", "[27 3c79ac492ba7b653 33 1c69b3f74ac4ae35 27]", 10, 10},
        {"maiga",   "[32 0e9846af9b1a615d 32 0e9846af9b1a615d 28]",  0,  0},
    };
    struct score ks[4];
    for (int i = 0; i < 4; i++) {
        struct mixer h;
        mixer_parse(&h, known[i].p);
        int b = rel_family(&h, 0, 0, 0), a = rel_family(&h, 1, 0, 0);
        printf("%-8s relations bit %2d add %2d", known[i].name, b, a);
        if (b != known[i].bit || a != known[i].add) {
            printf("  FAIL (want %d %d)", known[i].bit, known[i].add);
            fails++;
        }
        printf("\n");
        struct eval e = {16, 0, 0, 1, -1};
        evaluate(&h, &e, &ks[i]);
    }

    // null calibration: a 4-round mixer should look random
    struct mixer ideal;
    mixer_parse(&ideal, "[32 bea225f9eb34556d 29 bea225f9eb34556d 32 "
                        "bea225f9eb34556d 29 d6e8feb86659fd93 32]");
    struct score is;
    struct eval e = {16, 0, 0, 1, -1};
    evaluate(&ideal, &e, &is);
    printf("reference sigma:");
    for (int f = 0; f < NFAM; f++) {
        double sg = sigma(&is, f);
        printf(" %s %.1f", famname[f], sg);
        if (fabs(sg) > 4) {
            printf(" FAIL");
            fails++;
        }
    }
    printf("\n");
    int lowfails = 0;
    #pragma omp parallel for reduction(+:lowfails) schedule(dynamic, 1)
    for (int st = 0; st < 256; st++) {
        double z;
        int w;
        lowfails += low_failure(&ideal, st, 16, &z, &w) <= 19;
    }
    printf("reference low-entropy streams failing by 2^19 bytes: %d/256%s\n",
           lowfails, lowfails > 2 ? " FAIL" : "");
    fails += lowfails > 2;

    // ordering: fmix64 and mix13 statistically worse than moremur
    printf("total sigma at 2^16: fmix64 %.1f, mix13 %.1f, moremur %.1f, maiga %.1f\n",
           ks[0].total, ks[1].total, ks[2].total, ks[3].total);
    if (!(ks[0].total > ks[2].total && ks[1].total > ks[2].total)) {
        printf("FAIL ordering\n");
        fails++;
    }
    printf(fails ? "%d FAILURES\n" : "all tests passed\n", fails);
    return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}

/* RRC stream output for PractRand */

static int
stream_out(const struct mixer *h, int type, int rot)
{
    static uint64_t buf[4096];
    for (uint64_t n = 0;; ) {
        for (int i = 0; i < 4096; i++, n++) buf[i] = mix(h, rrc_input(type, rot, n));
        if (!fwrite(buf, sizeof(buf), 1, stdout)) return EXIT_SUCCESS;
    }
}

/* Search */

struct cand {
    struct mixer h;
    struct score s;
    int logn;
};

struct cache_entry {
    struct mixer h;
    int logn, used;
    struct score s;
};
#define CACHE_BITS 16
static struct cache_entry *cache;

static uint64_t
mixer_hash(const struct mixer *h, int logn)
{
    uint64_t k = (uint64_t)logn << 56 ^ (uint64_t)h->r << 48;
    for (int i = 0; i <= h->r; i++) k = strong(k ^ (uint64_t)h->s[i]);
    for (int i = 0; i < h->r; i++) k = strong(k ^ h->m[i]);
    return k;
}

static struct cache_entry *
cache_slot(const struct mixer *h, int logn)
{
    uint64_t k = mixer_hash(h, logn);
    size_t mask = ((size_t)1 << CACHE_BITS) - 1;
    for (size_t i = k & mask;; i = (i + 1) & mask) {
        struct cache_entry *c = cache + i;
        if (!c->used) return c;
        if (c->logn == logn && !memcmp(&c->h, h, sizeof(*h))) return c;
    }
}

static double
now(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

static void
sigint(int sig)
{
    (void)sig;
    stop = 1;
}

static long ncache;

// Evaluate candidates in parallel, using the cache.
static void
eval_many(struct cand *c, int n, int logn, int relmax)
{
    if (ncache > (3L << CACHE_BITS) / 4) {   // full: start over
        memset(cache, 0, sizeof(*cache) << CACHE_BITS);
        ncache = 0;
    }
    int *todo = malloc(n * sizeof(int)), nt = 0;
    for (int i = 0; i < n; i++) {
        struct cache_entry *e = cache_slot(&c[i].h, logn);
        c[i].logn = logn;
        if (e->used) c[i].s = e->s;
        else todo[nt++] = i;
    }
    struct eval ev = {logn, 0, 0, 0, relweight < 0 ? relmax : -1};
    #pragma omp parallel for schedule(dynamic, 1)
    for (int t = 0; t < nt; t++) evaluate(&c[todo[t]].h, &ev, &c[todo[t]].s);
    for (int t = 0; t < nt; t++) {
        if (c[todo[t]].s.total == HUGE_VAL) continue;   // pruned, not cached
        struct cache_entry *e = cache_slot(&c[todo[t]].h, logn);
        if (!e->used) ncache++;
        e->h = c[todo[t]].h;
        e->logn = logn;
        e->used = 1;
        e->s = c[todo[t]].s;
    }
    free(todo);
}

static void
print_cand(const struct cand *c, double t0)
{
    char buf[256];
    printf("%8.1fs %s rel %d sigma %.1f @2^%d", now() - t0, mixer_str(&c->h, buf),
           c->s.rel[0] + c->s.rel[1], c->s.total, c->logn);
    if (c->s.total >= 3)
        printf(" D %.1f", log2(ldexp(1, c->logn) * DETECT / c->s.total));
    printf("\n");
    fflush(stdout);
}

static void
random_mixer(struct mixer *h, int r, const int *fixed, int lo, int hi, uint64_t *rng)
{
    memset(h, 0, sizeof(*h));
    h->r = r;
    for (int i = 0; i <= r; i++)
        h->s[i] = fixed ? fixed[i] : lo + (int)(rand64(rng) % (hi - lo + 1));
    for (int i = 0; i < r; i++) h->m[i] = rand64(rng) | 1;
}

static int
search(struct mixer *start, int r, const int *fixed, int lo, int hi,
       int logn, int maxlogn, double limit, uint64_t seed)
{
    uint64_t rng = seed;
    cache = calloc((size_t)1 << CACHE_BITS, sizeof(*cache));
    double t0 = now();
    struct cand cur, best, top[NTOP];
    int ntop = 0;
    if (start) cur.h = *start;
    else random_mixer(&cur.h, r, fixed, lo, hi, &rng);
    r = cur.h.r;
    eval_many(&cur, 1, logn, -1);
    best = cur;
    print_cand(&cur, t0);

    int nn = r*63 + (fixed ? 0 : 2*(r + 1));
    struct cand *nb = malloc(nn * sizeof(*nb));
    signal(SIGINT, sigint);
    while (!stop && (limit <= 0 || now() - t0 < limit)) {
        // full neighborhood, best improvement
        int k = 0;
        for (int i = 0; i < r; i++)
            for (int b = 1; b < 64; b++) {
                nb[k].h = cur.h;
                nb[k++].h.m[i] ^= (uint64_t)1 << b;
            }
        if (!fixed)
            for (int i = 0; i <= r; i++)
                for (int d = -1; d <= 1; d += 2) {
                    nb[k].h = cur.h;
                    nb[k].h.s[i] += d;
                    if (nb[k].h.s[i] >= 1 && nb[k].h.s[i] <= 63) k++;
                }
        eval_many(nb, k, logn, cur.s.rel[0] + cur.s.rel[1]);
        int bi = -1;
        for (int i = 0; i < k; i++)
            if (better(&nb[i].s, bi < 0 ? &cur.s : &nb[bi].s)) bi = i;
        if (bi >= 0) {
            cur = nb[bi];
            if (better(&cur.s, &best.s)) {
                best = cur;
                print_cand(&best, t0);
            }
            continue;
        }

        // local optimum: remember it
        int dup = 0;
        for (int i = 0; i < ntop; i++)
            dup |= !memcmp(&top[i].h, &cur.h, sizeof(cur.h));
        if (!dup) {
            if (ntop < NTOP) top[ntop++] = cur;
            else {
                int w = 0;
                for (int i = 1; i < ntop; i++)
                    if (top[i].logn < top[w].logn ||
                        (top[i].logn == top[w].logn && better(&top[w].s, &top[i].s)))
                        w = i;
                if (cur.logn > top[w].logn || better(&cur.s, &top[w].s)) top[w] = cur;
            }
        }

        // resolution too coarse to compare? double the samples
        if (best.s.total < TARGET && logn < maxlogn) {
            logn++;
            eval_many(&best, 1, logn, -1);
            cur = best;
            printf("%8.1fs resolution 2^%d\n", now() - t0, logn);
            print_cand(&best, t0);
            continue;
        }

        // kick the best: flip a few random multiplier bits
        cur = best;
        int flips = 2 + (int)(rand64(&rng) % 3);
        for (int i = 0; i < flips; i++)
            cur.h.m[rand64(&rng) % r] ^= (uint64_t)1 << (1 + rand64(&rng) % 63);
        eval_many(&cur, 1, logn, -1);
    }
    signal(SIGINT, SIG_DFL);

    // verify finalists on fresh inputs at the final resolution
    int dup = 0;
    for (int i = 0; i < ntop; i++) dup |= !memcmp(&top[i].h, &best.h, sizeof(best.h));
    if (!dup) {
        if (ntop < NTOP) top[ntop++] = best;
        else top[NTOP - 1] = best;
    }
    printf("\nfinalists on the verification input set at 2^%d:\n", logn);
    struct eval ev = {logn, 1, 0, 0, -1};
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < ntop; i++) {
        evaluate(&top[i].h, &ev, &top[i].s);
        top[i].logn = logn;
    }
    for (int i = 0; i < ntop; i++)
        for (int j = i + 1; j < ntop; j++)
            if (better(&top[j].s, &top[i].s)) {
                struct cand t = top[i];
                top[i] = top[j];
                top[j] = t;
            }
    for (int i = 0; i < ntop; i++) print_cand(&top[i], t0);
    free(nb);
    free(cache);
    return EXIT_SUCCESS;
}

/* Shift map */

struct mapent {
    int s[MAXR + 1];
    int rel[4];
    double total;
};

static int
mapcmp(const void *pa, const void *pb)
{
    const struct mapent *a = pa, *b = pb;
    int ra = a->rel[0] + a->rel[1], rb = b->rel[0] + b->rel[1];
    if (ra != rb) return ra - rb;
    return (a->total > b->total) - (a->total < b->total);
}

static int
shiftmap(int r, int lo, int hi, int logn, int show)
{
    long span = hi - lo + 1, n = 1;
    for (int i = 0; i <= r; i++) n *= span;
    struct mapent *m = calloc(n, sizeof(*m));
    struct mixer base;
    uint64_t rng = 0x6d6170;
    random_mixer(&base, r, 0, lo, hi, &rng);
    struct eval ev = {logn, 0, 1, 0, -1};
    #pragma omp parallel for schedule(dynamic, 1)
    for (long i = 0; i < n; i++) {
        struct mixer h = base;
        long v = i;
        for (int k = 0; k <= r; k++) {
            h.s[k] = lo + (int)(v % span);
            v /= span;
        }
        struct score s;
        evaluate(&h, &ev, &s);
        memcpy(m[i].s, h.s, sizeof(h.s));
        memcpy(m[i].rel, s.rel, sizeof(s.rel));
        m[i].total = s.total;
    }
    qsort(m, n, sizeof(*m), mapcmp);
    printf("shifts%*s rel(bit add two xs)  sigma@2^%d  (multipliers %016llx...)\n",
           3*r - 2, "", logn, (unsigned long long)base.m[0]);
    for (long i = 0; i < n && i < show; i++) {
        for (int k = 0; k <= r; k++) printf("%3d", m[i].s[k]);
        printf("   %4d %4d %5d %4d  %9.1f\n", m[i].rel[0], m[i].rel[1],
               m[i].rel[2], m[i].rel[3], m[i].total);
    }
    free(m);
    return EXIT_SUCCESS;
}

/* Command line */

static int optind = 1;
static int opterr = 1;
static int optopt;
static char *optarg;

static int
getopt(int argc, char * const argv[], const char *optstring)
{
    static int optpos = 1;
    const char *arg;
    (void)argc;
    if (optind == 0) {
        optind = 1;
        optpos = 1;
    }
    arg = argv[optind];
    if (arg && strcmp(arg, "--") == 0) {
        optind++;
        return -1;
    } else if (!arg || arg[0] != '-' || !isalnum(arg[1])) {
        return -1;
    } else {
        const char *opt = strchr(optstring, arg[optpos]);
        optopt = arg[optpos];
        if (!opt) {
            if (opterr && *optstring != ':')
                fprintf(stderr, "%s: illegal option: %c\n", argv[0], optopt);
            return '?';
        } else if (opt[1] == ':') {
            if (arg[optpos + 1]) {
                optarg = (char *)arg + optpos + 1;
                optind++;
                optpos = 1;
                return optopt;
            } else if (argv[optind + 1]) {
                optarg = (char *)argv[optind + 1];
                optind += 2;
                optpos = 1;
                return optopt;
            } else {
                if (opterr && *optstring != ':')
                    fprintf(stderr,
                            "%s: option requires an argument: %c\n",
                            argv[0], optopt);
                return *optstring == ':' ? ':' : '?';
            }
        } else {
            if (!arg[++optpos]) {
                optind++;
                optpos = 1;
            }
            return optopt;
        }
    }
}

static void
usage(FILE *f)
{
    fprintf(f,
"usage: xmx64 [-EhIMTV] [-p MIXER] [-r ROUNDS] [-s SHIFTS] [-a LO,HI]\n"
"             [-n LOGN] [-N LOGN] [-K LOGN] [-L MASK] [-l LOGN] [-t SECONDS] [-w WEIGHTS]\n"
"             [-x SEED] [-O TYPE,ROT]\n"
"Searches by default; the best mixers are printed as they are found.\n"
"  -E          evaluate -p MIXER: full report\n"
"  -h          print this message and exit\n"
"  -I          print C code for -p MIXER and its inverse\n"
"  -M          map shift tuples in the -a range, best first\n"
"  -O T,R      write RRC stream for -p MIXER to stdout (for PractRand):\n"
"              T 0 counter, 1 reversed, 2 complemented, 3 both; R rotation\n"
"  -T          run self-tests\n"
"  -V          -E: use the verification input set\n"
"  -a LO,HI    shift range for -M and random starts [16,48]\n"
"  -K LOGN     -E: longest low-entropy stream, log2 outputs [20]\n"
"  -L MASK     low-entropy tests: 1 bit, 2 pairs, 4 lag-1, 8 bytes, 16 gap [17]\n"
"  -l LOGN     low-entropy streams in scores, at most 2^LOGN outputs [16]\n"
"  -n LOGN     samples per input difference, log2 [search 12, -E 16, -M 12]\n"
"  -N LOGN     search: largest sample count, log2 [20]\n"
"  -p MIXER    e.g. \"[27 3c79ac492ba7b653 33 1c69b3f74ac4ae35 27]\"\n"
"  -r ROUNDS   multiplications per mixer [2]\n"
"  -s SHIFTS   search: fixed shifts, e.g. 32,32,28\n"
"  -t SECONDS  search: time limit [none; interrupt to stop]\n"
"  -w WEIGHTS  e.g. two=0.015625,low=1,rel=-1 (rel < 0: relations first)\n"
"  -x SEED     search: random seed [from the clock]\n");
}

static int
parse_ints(const char *s, int *v, int max)
{
    int n = 0;
    while (*s && n < max) {
        char *end;
        long x = strtol(s, &end, 10);
        if (end == s) return -1;
        v[n++] = (int)x;
        s = end;
        if (*s == ',') s++;
        else if (*s) return -1;
    }
    return *s ? -1 : n;
}

static int
parse_weights(char *s)
{
    for (char *tok = strtok(s, ","); tok; tok = strtok(0, ",")) {
        char *eq = strchr(tok, '=');
        if (!eq) return 0;
        *eq = 0;
        double v = atof(eq + 1);
        if (!strcmp(tok, "rel")) {
            relweight = v;
            continue;
        }
        int f;
        for (f = 0; f < NFAM; f++) if (!strcmp(tok, famname[f])) break;
        if (f == NFAM) return 0;
        weight[f] = v;
    }
    return 1;
}

int
main(int argc, char **argv)
{
    int mode = 0, verify = 0, r = 2, logn = -1, maxlogn = 20, maxlog = 20;
    int lo = 16, hi = 48, fixed[MAXR + 1], nfixed = 0, otype = 0, orot = 0;
    double limit = 0;
    uint64_t seed = (uint64_t)time(0) ^ (uint64_t)clock() << 32;
    struct mixer h;
    int have = 0;

    int option;
    while ((option = getopt(argc, argv, "a:EhIK:L:l:MN:n:O:p:r:s:Tt:Vw:x:")) != -1) {
        int v[MAXR + 1];
        switch (option) {
        case 'a':
            if (parse_ints(optarg, v, 2) != 2 || v[0] < 1 || v[1] > 63 || v[0] > v[1]) {
                fprintf(stderr, "xmx64: invalid range: %s\n", optarg);
                return EXIT_FAILURE;
            }
            lo = v[0];
            hi = v[1];
            break;
        case 'E': case 'I': case 'M': case 'T':
            mode = option;
            break;
        case 'h':
            usage(stdout);
            return EXIT_SUCCESS;
        case 'K': maxlog = atoi(optarg); break;
        case 'L': lowtests = atoi(optarg); break;
        case 'l': lowcap = atoi(optarg); break;
        case 'N': maxlogn = atoi(optarg); break;
        case 'n': logn = atoi(optarg); break;
        case 'O':
            if (parse_ints(optarg, v, 2) != 2 || v[0] < 0 || v[0] > 3 ||
                v[1] < 0 || v[1] > 63) {
                fprintf(stderr, "xmx64: invalid stream: %s\n", optarg);
                return EXIT_FAILURE;
            }
            mode = 'O';
            otype = v[0];
            orot = v[1];
            break;
        case 'p':
            if (!mixer_parse(&h, optarg)) {
                fprintf(stderr, "xmx64: invalid mixer: %s\n", optarg);
                return EXIT_FAILURE;
            }
            have = 1;
            break;
        case 'r':
            r = atoi(optarg);
            if (r < 1 || r > MAXR) {
                fprintf(stderr, "xmx64: rounds must be 1 to %d\n", MAXR);
                return EXIT_FAILURE;
            }
            break;
        case 's':
            nfixed = parse_ints(optarg, fixed, MAXR + 1);
            if (nfixed < 2) {
                fprintf(stderr, "xmx64: invalid shifts: %s\n", optarg);
                return EXIT_FAILURE;
            }
            for (int i = 0; i < nfixed; i++)
                if (fixed[i] < 1 || fixed[i] > 63) {
                    fprintf(stderr, "xmx64: invalid shifts: %s\n", optarg);
                    return EXIT_FAILURE;
                }
            break;
        case 't': limit = atof(optarg); break;
        case 'V': verify = 1; break;
        case 'w':
            if (!parse_weights(optarg)) {
                fprintf(stderr, "xmx64: invalid weights\n");
                return EXIT_FAILURE;
            }
            break;
        case 'x': {
            uint64_t s = 0xcbf29ce484222325;
            for (const char *p = optarg; *p; p++) s = (s ^ (unsigned char)*p) * 0x100000001b3;
            seed = strong(s);
        } break;
        default:
            usage(stderr);
            return EXIT_FAILURE;
        }
    }

    if ((mode == 'E' || mode == 'I' || mode == 'O') && !have) {
        fprintf(stderr, "xmx64: -%c requires -p\n", mode);
        return EXIT_FAILURE;
    }
    if (nfixed && nfixed != r + 1) {
        fprintf(stderr, "xmx64: -s needs %d shifts for %d rounds\n", r + 1, r);
        return EXIT_FAILURE;
    }
    if (logn >= 0 && (logn < 8 || logn > 30)) {
        fprintf(stderr, "xmx64: -n must be 8 to 30\n");
        return EXIT_FAILURE;
    }

    switch (mode) {
    case 'T': return selftest();
    case 'I': print_c(&h); return EXIT_SUCCESS;
    case 'O': return stream_out(&h, otype, orot);
    case 'E': report(&h, logn < 0 ? 16 : logn, verify, maxlog); return EXIT_SUCCESS;
    case 'M': return shiftmap(r, lo, hi, logn < 0 ? 12 : logn, 60);
    }
    if (have && nfixed) {
        fprintf(stderr, "xmx64: use either -p or -s\n");
        return EXIT_FAILURE;
    }
    printf("seed %016llx\n", (unsigned long long)seed);
    return search(have ? &h : 0, r, nfixed ? fixed : 0, lo, hi,
                  logn < 0 ? 12 : logn, maxlogn, limit, seed);
}
