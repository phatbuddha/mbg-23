// Exact broadcast feasibility in the telephone model.
// Graph: n <= 32 vertices, adjacency as uint32 bitmasks.
// ok(src): can src inform all n vertices within T rounds?
// maxinf(src): max number informed after T rounds (graded score).
#include <stdint.h>
#include <string.h>
#include <stdlib.h>

#define HBITS 22
#define HSIZE (1u << HBITS)
static uint64_t *htab = 0;   // key = (I << 8) | t ; value stored in low bits of separate array
static uint8_t  *hval = 0;
static uint32_t *hgen = 0;
static uint32_t gen = 1;

static int N, T;
static long nodes_left = -1; static int aborted = 0;
static const uint32_t *ADJ;
static uint32_t FULL;
// schedule capture
static int rec_on = 0;
static int8_t sched[8][32]; // sched[round][caller] = callee or -1

static void hinit(void) {
    if (!htab) {
        htab = malloc(sizeof(uint64_t) * HSIZE);
        hval = malloc(HSIZE);
        hgen = calloc(HSIZE, sizeof(uint32_t));
    }
    gen++;
    if (gen == 0) { memset(hgen, 0, sizeof(uint32_t) * HSIZE); gen = 1; }
}
static inline uint32_t hh(uint64_t k) {
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL; k ^= k >> 33;
    return (uint32_t)k & (HSIZE - 1);
}
static int hget(uint64_t k, int *v) {
    uint32_t h = hh(k);
    for (int p = 0; p < 64; p++) {
        uint32_t i = (h + p) & (HSIZE - 1);
        if (hgen[i] != gen) return 0;
        if (htab[i] == k) { *v = hval[i]; return 1; }
    }
    return 0;
}
static void hput(uint64_t k, int v) {
    uint32_t h = hh(k);
    for (int p = 0; p < 64; p++) {
        uint32_t i = (h + p) & (HSIZE - 1);
        if (hgen[i] != gen || htab[i] == k) { hgen[i] = gen; htab[i] = k; hval[i] = (uint8_t)v; return; }
    }
}

// ---------- feasibility ----------
static int callers[32], ncallers;
static int feas(uint32_t I, int t);

// enumerate maximal matchings from callers[idx..] into uninformed, building J
static int rec_match(uint32_t I, int t, int idx, uint32_t claimed, uint32_t J, int *cl, int ncl) {
    if (idx == ncl) {
        // maximality: no idle caller has an unclaimed uninformed neighbor
        return feas(I | J, t + 1);
    }
    int u = cl[idx];
    uint32_t avail = ADJ[u] & ~I & ~claimed;
    // pruning on capacity: even if all remaining callers call, enough?
    int cur = __builtin_popcount(I | J) + (ncl - idx);
    if ((long)cur << (T - t - 1) < N) return 0;
    while (avail) {
        int v = __builtin_ctz(avail); avail &= avail - 1;
        if (rec_on) sched[t][u] = v;
        if (rec_match(I, t, idx + 1, claimed | (1u << v), J | (1u << v), cl, ncl)) return 1;
    }
    // idle: only allowed if no unclaimed neighbour remains (maximal matching)
    if ((ADJ[u] & ~I & ~claimed) == 0) {
        if (rec_on) sched[t][u] = -1;
        if (rec_match(I, t, idx + 1, claimed, J, cl, ncl)) return 1;
    }
    return 0;
}

static int feas(uint32_t I, int t) {
    if (nodes_left >= 0 && --nodes_left < 0) { aborted = 1; return 1; }
    if (aborted) return 1;
    int c = __builtin_popcount(I);
    if (I == FULL) return 1;
    if (t == T) return 0;
    if ((long)c << (T - t) < N) return 0;
    // every uninformed vertex must be within distance T-t of I
    {
        uint32_t R = I; int r = T - t;
        for (int k = 0; k < r && R != FULL; k++) {
            uint32_t nr = R, x = R;
            while (x) { int v = __builtin_ctz(x); x &= x - 1; nr |= ADJ[v]; }
            if (nr == R) break;
            R = nr;
        }
        if (R != FULL) return 0;
    }
    uint64_t key = ((uint64_t)I << 8) | (uint64_t)t;
    int v;
    if (hget(key, &v)) { if (!rec_on || v == 0) return v; }
    int cl[32], ncl = 0;
    uint32_t x = I;
    while (x) { int u = __builtin_ctz(x); x &= x - 1; if (ADJ[u] & ~I) cl[ncl++] = u; }
    // order callers by fewest uninformed neighbours first (fail-first)
    for (int i = 1; i < ncl; i++) {
        int a = cl[i], ka = __builtin_popcount(ADJ[a] & ~I), j = i - 1;
        while (j >= 0 && __builtin_popcount(ADJ[cl[j]] & ~I) > ka) { cl[j + 1] = cl[j]; j--; }
        cl[j + 1] = a;
    }
    if (rec_on) for (int i = 0; i < 32; i++) sched[t][i] = -1;
    int r = rec_match(I, t, 0, 0, 0, cl, ncl);
    if (!rec_on && !aborted) hput(key, r);
    return r;
}

int bc_ok(int n, const uint32_t *adj, int src, int Trounds) {
    N = n; T = Trounds; ADJ = adj; FULL = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    hinit(); rec_on = 0;
    return feas(1u << src, 0);
}

// returns 1 and fills out[T*32] (callee or -1) if feasible
int bc_schedule(int n, const uint32_t *adj, int src, int Trounds, int8_t *out) {
    N = n; T = Trounds; ADJ = adj; FULL = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    hinit(); rec_on = 0;
    if (!feas(1u << src, 0)) return 0;
    // replay with recording; memo of failures is still valid (gen kept), use it to steer
    rec_on = 1;
    int r = feas(1u << src, 0);
    rec_on = 0;
    memcpy(out, sched, (size_t)Trounds * 32);
    return r;
}

// number of failing sources (0 => broadcast graph); stops early after `limit` failures
int bc_fails(int n, const uint32_t *adj, int Trounds, int limit, uint32_t *failmask) {
    int f = 0; uint32_t m = 0;
    for (int s = 0; s < n; s++) {
        if (!bc_ok(n, adj, s, Trounds)) { f++; m |= 1u << s; if (f >= limit) break; }
    }
    if (failmask) *failmask = m;
    return f;
}

// ---------- graded score: max informed after T rounds ----------
static int best;
static int mx(uint32_t I, int t);
static int rec_mx(uint32_t I, int t, int idx, uint32_t claimed, uint32_t J, int *cl, int ncl) {
    if (idx == ncl) return mx(I | J, t + 1);
    int u = cl[idx], b = 0;
    uint32_t avail = ADJ[u] & ~I & ~claimed;
    while (avail) {
        int v = __builtin_ctz(avail); avail &= avail - 1;
        int r = rec_mx(I, t, idx + 1, claimed | (1u << v), J | (1u << v), cl, ncl);
        if (r > b) b = r;
        if (b == N) return b;
    }
    if ((ADJ[u] & ~I & ~claimed) == 0) {
        int r = rec_mx(I, t, idx + 1, claimed, J, cl, ncl);
        if (r > b) b = r;
    }
    return b;
}
static int mx(uint32_t I, int t) {
    int c = __builtin_popcount(I);
    if (t == T || I == FULL) return c;
    uint64_t key = ((uint64_t)I << 8) | (uint64_t)t | 0x80;
    int v;
    if (hget(key, &v)) return v;
    int cl[32], ncl = 0;
    uint32_t x = I;
    while (x) { int u = __builtin_ctz(x); x &= x - 1; if (ADJ[u] & ~I) cl[ncl++] = u; }
    int r = rec_mx(I, t, 0, 0, 0, cl, ncl);
    hput(key, r);
    return r;
}
int bc_maxinf(int n, const uint32_t *adj, int src, int Trounds) {
    N = n; T = Trounds; ADJ = adj; FULL = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    hinit(); rec_on = 0;
    return mx(1u << src, 0);
}

// 1 = can broadcast, 0 = proven cannot, -1 = gave up after `limit` search nodes
int bc_ok_lim(int n, const uint32_t *adj, int src, int Trounds, long limit) {
    N = n; T = Trounds; ADJ = adj; FULL = (n == 32) ? 0xffffffffu : ((1u << n) - 1);
    hinit(); rec_on = 0; nodes_left = limit; aborted = 0;
    int r = feas(1u << src, 0);
    nodes_left = -1;
    if (aborted) { aborted = 0; return -1; }
    return r;
}
