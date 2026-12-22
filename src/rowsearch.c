/* Exhaustive row-by-row search for m x n 0/1 grids with exactly T ones, no 3x3 of ones, every row >= rmin, every column >= cmin.
   Own implementation. The idea (rows in non-increasing weight, canonical removal of a least-weight row) follows McKay's canonical
   augmentation as used for this problem by J. Amaro (github.com/joaoamaro70/zarankiewicz); no code of theirs is used.

   COMPLETENESS (written argument). In a grid X with k rows let the removable row be one of least weight whose key is largest among
   the least-weight rows; the key only depends on X up to row/column order. Removing it repeatedly gives prefixes X_k. A child M+r is
   kept iff r has least weight and a largest key (ties are all kept), so by induction some copy of every X_k is visited, as long as
     - r is tried up to exchanging identical columns of M (only patterns 1..10..0 inside a class of identical columns), and
     - every pruning rule below is a necessary condition for a valid final grid.
   No nauty: exact duplicates are removed only on the first S levels, by an explicit canonical form.
   PRUNING, s = rows still to come, y_c = ones still to come in column c, lo_c <= y_c <= hi_c, sum y_c = R:
     pairs a,b of old rows: sum over common columns of y_c <= 2s (a new row meets two old rows in at most 2 common columns)
     one old row a: sum over its columns of C(y_c,2) <= s(s-1);   new rows only: sum C(y_c,3) <= 2C(s,3);
     and sums of these with weights (function bound()).
   prof=1 (14x20, T=134 only): column counts restricted to the six cases not already certified:
     {6,7,8} with at most four 8s, or one 9 with no 8. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <immintrin.h>
typedef uint32_t u32; typedef uint64_t u64;
#define MM 16
#define NN 24
static int m, n, T, rmin, cmin, prof, S;
static u32 *all; static int allw[NN + 2];               /* all masks by weight, heavy first: weight w is all[allw[w]..allw[w-1]) */
static u64 G1[NN + 1][NN + 1], G2[NN + 1], H1[MM + 1];
static u64 cnt[MM + 1], kept[MM + 1], ngrid; static FILE *out;
static int shuf[256][8] __attribute__((aligned(32)));
typedef struct { int k, e; u32 r[MM]; int w[MM], cur[NN]; u32 t[MM][MM]; } Node;
static u32 *Lbuf[MM + 1];
static double now(void) { struct timespec a; clock_gettime(CLOCK_MONOTONIC, &a); return a.tv_sec + 1e-9 * a.tv_nsec; }
static u64 rs = 88172645463325252ull; static u64 rn(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs * 2685821657736338717ull; }
static u64 mix(u64 x) { x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ull; return x ^ (x >> 32); }
#define pc __builtin_popcount

static int filter(const u32 *a, int len, const u32 *I, int q, u32 must, u32 full, u32 *o) {
    int j = 0, i = 0; __m256i one = _mm256_set1_epi32(-1), M = _mm256_set1_epi32(must), F = _mm256_set1_epi32(full), z = _mm256_setzero_si256();
    for (; i + 8 <= len; i += 8) {
        __m256i x = _mm256_loadu_si256((const __m256i *)(a + i)), acc = _mm256_or_si256(_mm256_and_si256(x, F), _mm256_andnot_si256(x, M));
        for (int b = 0; b < q; b++) {
            __m256i v = _mm256_and_si256(x, _mm256_set1_epi32(I[b])); v = _mm256_and_si256(v, _mm256_add_epi32(v, one));
            acc = _mm256_or_si256(acc, _mm256_and_si256(v, _mm256_add_epi32(v, one)));
        }
        int k = _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(acc, z)));
        _mm256_storeu_si256((__m256i *)(o + j), _mm256_permutevar8x32_epi32(x, _mm256_load_si256((const __m256i *)shuf[k]))); j += pc(k);
    }
    for (; i < len; i++) {
        u32 x = a[i], acc = (x & full) | (~x & must);
        for (int b = 0; b < q; b++) { u32 v = x & I[b]; v &= v - 1; acc |= v & (v - 1); }
        if (!acc) o[j++] = x;
    }
    return j;
}

/* limits for the ones still to come; returns 0 if the node is dead */
static int limits(const Node *N, int *lo, int *hi, u32 *must, u32 *full) {
    int s = m - N->k, R = T - N->e, sl = 0, sh = 0, n8 = 0, n9 = 0, n7 = 0; *must = *full = 0;
    if (prof) { for (int c = 0; c < n; c++) { int x = N->cur[c]; n7 += x >= 7; n8 += x >= 8; n9 += x >= 9; if (x > 9) return 0; } if (n8 > 4 || n9 > 1 || (n9 && n8 > 1) || n7 > 14) return 0; }
    for (int c = 0; c < n; c++) {
        int x = N->cur[c], cap = m;
        if (prof) { if (n9) cap = x == 9 ? 9 : 7; else if (n8 >= 4) cap = x >= 8 ? 8 : 7; else if (n8 >= 2) cap = 8; else if (n8 == 1) cap = x == 8 ? 9 : 8; else cap = 9; if (n7 >= 14 && x < 7) cap = 6; }
        lo[c] = x < cmin ? cmin - x : 0; hi[c] = cap - x < s ? cap - x : s; if (lo[c] > hi[c]) return 0;
        sl += lo[c]; sh += hi[c]; if (lo[c] == s && s) *must |= 1u << c; if (!hi[c]) *full |= 1u << c;
    }
    return sl <= R && R <= sh;
}
/* smallest possible sum over columns of A*C(cur,2)*y + B*cur*C(y,2) + C*C(y,3), against the largest allowed value */
static int bound(const Node *N, const int *lo, const int *hi, long cap21, int A, int B, int C) {
    int s = m - N->k, R = T - N->e, y[NN], d[NN]; long tot = 0, cap = A * cap21 + (long)B * N->k * s * (s - 1) + (long)C * s * (s - 1) * (s - 2) / 3;
    for (int c = 0; c < n; c++) { int x = N->cur[c]; y[c] = lo[c]; R -= lo[c]; tot += (long)A * x * (x - 1) / 2 * y[c] + (long)B * x * y[c] * (y[c] - 1) / 2 + (long)C * y[c] * (y[c] - 1) * (y[c] - 2) / 6; }
    if (tot > cap) return 0;
#define COST(c) (y[c] >= hi[c] ? 1 << 28 : A * N->cur[c] * (N->cur[c] - 1) / 2 + B * N->cur[c] * y[c] + C * y[c] * (y[c] - 1) / 2)
    for (int c = 0; c < n; c++) d[c] = COST(c);
    while (R-- > 0) { int b = 0; for (int c = 1; c < n; c++) if (d[c] < d[b]) b = c; tot += d[b]; if (tot > cap) return 0; y[b]++; d[b] = COST(b); }
    return 1;
}
static int alive(const Node *N, u32 *must, u32 *full) {
    int lo[NN], hi[NN], s = m - N->k, k = N->k; if (!limits(N, lo, hi, must, full)) return 0;
    if (!s) return 1;
    long cap21 = 0;
    for (int a = 0; a < k; a++) {
        int p = 0; for (u32 x = N->r[a]; x; x &= x - 1) { int c = __builtin_ctz(x); p += lo[c] * (lo[c] - 1) / 2; } if (p > s * (s - 1)) return 0;
        for (int b = 0; b < a; b++) { int l = 0, h = 0; for (u32 x = N->r[a] & N->r[b]; x; x &= x - 1) { int c = __builtin_ctz(x); l += lo[c]; h += hi[c]; } if (l > 2 * s) return 0; cap21 += h < 2 * s ? h : 2 * s; }
    }
    return bound(N, lo, hi, cap21, 1, 0, 0) && bound(N, lo, hi, cap21, 1, 1, 1) && bound(N, lo, hi, cap21, 0, 1, 1) && bound(N, lo, hi, cap21, 2, 1, 1);
}
/* add row r; returns 1 iff r is a legal canonical removal of the new grid */
static int extend(const Node *P, u32 r, int w, Node *Q) {
    int k = P->k; u64 key[MM]; *Q = *P; Q->k = k + 1; Q->e += w; Q->r[k] = r; Q->w[k] = w;
    for (u32 x = r; x; x &= x - 1) Q->cur[__builtin_ctz(x)]++;
    for (int b = 0; b < k; b++) Q->t[k][b] = Q->t[b][k] = pc(r & P->r[b]);
    if (k == 0 || P->w[k - 1] > w) return 1;
    int f = k; while (f && P->w[f - 1] == w) f--;                       /* rows f..k have the least weight */
    int tie = 0;
    for (int a = k; a >= f; a--) {
        u64 h = 0; for (int b = 0; b <= k; b++) if (b != a) h += G1[Q->w[b]][Q->t[a][b]];
        for (u32 x = Q->r[a]; x; x &= x - 1) h += H1[Q->cur[__builtin_ctz(x)]];
        key[a] = h; if (a < k) { if (h > key[k]) return 0; tie |= h == key[k]; }
    }
    if (!tie) return 1;
    for (int a = f - 1; a >= 0; a--) { u64 h = 0; for (int b = 0; b <= k; b++) if (b != a) h += G1[Q->w[b]][Q->t[a][b]]; key[a] = h + Q->w[a]; }
    u64 top = 0;
    for (int a = k; a >= f; a--) if (key[a] == key[k]) { u64 h = 0; for (int b = 0; b <= k; b++) if (b != a) h += mix(key[b] + G2[Q->t[a][b]]); if (a == k) top = h; else if (h > top) return 0; }
    return 1;
}
static int twins(const Node *N, int (*tw)[2]) {                          /* neighbouring identical columns */
    int q = 0; u32 col[NN] = {0};
    for (int a = 0; a < N->k; a++) for (u32 x = N->r[a]; x; x &= x - 1) col[__builtin_ctz(x)] |= 1u << a;
    for (int c = 1; c < n; c++) for (int b = c - 1; b >= 0; b--) if (col[b] == col[c]) { tw[q][0] = b; tw[q++][1] = c; break; }
    return q;
}
static void emit(const Node *N, u32 last) { ngrid++; if (out) { for (int i = 0; i < N->k; i++) fprintf(out, "%x ", N->r[i]); fprintf(out, "%x\n", last); fflush(out); } }

typedef void (*Sink)(const Node *);
/* children of N from the full candidate list L (weights non-increasing inside L) */
static void children(const Node *N, const u32 *L, int len, Sink sink) {
    int s = m - N->k, R = T - N->e, d = N->k ? N->w[N->k - 1] : n, tw[NN][2], q = twins(N, tw);
    int hiw = R - rmin * (s - 1); if (hiw > d) hiw = d; int low = (R + s - 1) / s; if (low < rmin) low = rmin;
    int st = 0, stw = -1;                                                /* st = first list entry of the current weight */
    for (int i = 0; i < len; i++) {
        u32 r = L[i]; int w = pc(r); if (w != stw) { stw = w; st = i; } if (w > hiw) continue; if (w < low) break;
        int ok = 1; for (int j = 0; j < q; j++) if ((r >> tw[j][1] & 1) && !(r >> tw[j][0] & 1)) { ok = 0; break; } if (!ok) continue;
        Node Q; cnt[N->k + 1]++;
        if (s == 1) { extend(N, r, w, &Q); u32 a, b; if (alive(&Q, &a, &b)) emit(N, r); continue; }
        if (!extend(N, r, w, &Q)) continue;
        u32 must, full; if (!alive(&Q, &must, &full)) continue;
        kept[Q.k]++;
        if (sink) { sink(&Q); continue; }
        u32 I[MM]; int p = 0; for (int b = 0; b < N->k; b++) if (Q.t[N->k][b] >= 3) I[p++] = r & N->r[b];
        int l2 = filter(L + st, len - st, I, p, must, full, Lbuf[Q.k]);
        if (l2 >= 1) children(&Q, Lbuf[Q.k], l2, NULL);
    }
}
static int fulllist(const Node *N, u32 *o) {
    u32 I[MM * MM], must, full; int p = 0; if (!alive(N, &must, &full)) return 0;
    for (int a = 0; a < N->k; a++) for (int b = 0; b < a; b++) if (N->t[a][b] >= 3) I[p++] = N->r[a] & N->r[b];
    int d = N->k ? N->w[N->k - 1] : n, st = allw[d]; return filter(all + st, allw[rmin - 1] - st, I, p, must, full, o);
}
/* exact canonical form for few rows: sorted column types, least over row orders that keep weights non-increasing */
static u32 canon(const Node *N, unsigned char *best, Node *C) {
    int k = N->k, perm[MM], used[MM] = {0}; memset(best, 255, NN); static unsigned char bc[NN]; int have = 0; int bp[MM] = {0};
    unsigned char ct[NN]; for (int c = 0; c < n; c++) { ct[c] = 0; for (int a = 0; a < k; a++) ct[c] |= (N->r[a] >> c & 1) << a; }
    int i = 0, it[MM]; it[0] = -1;
    while (i >= 0) {
        if (it[i] >= 0) used[it[i]] = 0;
        int a = it[i] + 1; while (a < k && (used[a] || N->w[a] != N->w[i])) a++;
        if (a >= k) { i--; continue; }
        it[i] = a; used[a] = 1; perm[i] = a;
        if (i < k - 1) { it[++i] = -1; continue; }
        unsigned char h[256] = {0}, o[NN]; int j = 0, K = 1 << k;
        for (int c = 0; c < n; c++) { int x = 0; for (int b = 0; b < k; b++) x |= (ct[c] >> perm[b] & 1) << b; h[x]++; }
        for (int x = K - 1; x >= 0; x--) for (int y = h[x]; y--;) o[j++] = x;
        if (!have || memcmp(o, bc, n) < 0) { memcpy(bc, o, n); memcpy(bp, perm, sizeof bp); have = 1; }
    }
    memcpy(best, bc, n); C->k = k; C->e = N->e; for (int b = 0; b < k; b++) { C->w[b] = N->w[bp[b]]; C->r[b] = 0; for (int c = 0; c < n; c++) C->r[b] |= (u32)(bc[c] >> b & 1) << c; }
    return 0;
}
static u32 *lev, *nx; static long nlev, nnx, capx; static int curk;
static void push(const Node *Q) { unsigned char b[NN]; Node C; canon(Q, b, &C); if (nnx == capx) { capx = capx ? 2 * capx : 1 << 16; nx = realloc(nx, capx * MM * 4); } memset(nx + nnx * MM, 0, MM * 4); memcpy(nx + nnx++ * MM, C.r, Q->k * 4); }
static int cmp(const void *a, const void *b) { return memcmp(a, b, MM * 4); }
static void build(const u32 *r, int k, Node *N) { Node A; memset(&A, 0, sizeof A); for (int a = 0; a < k; a++) { Node B; extend(&A, r[a], pc(r[a]), &B); A = B; } *N = A; }

int main(int ac, char **av) {
    if (ac < 10) { puts("rowsearch m n T rmin cmin prof S nodes.bin gen | run <worker> <of> <seed> <end epoch> <max nodes> <out prefix>"); return 1; }
    m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin = atoi(av[4]); cmin = atoi(av[5]); prof = atoi(av[6]); S = atoi(av[7]);
    for (int i = 0; i < 256; i++) { int j = 0; for (int b = 0; b < 8; b++) if (i >> b & 1) shuf[i][j++] = b; }
    for (int i = 0; i <= NN; i++) { G2[i] = rn(); for (int j = 0; j <= NN; j++) G1[i][j] = rn() >> 8; } for (int i = 0; i <= MM; i++) H1[i] = rn() >> 8;
    int na = 0; all = malloc(4u * (1u << n)); if (rmin < 1) return 1;
    for (int w = n; w >= rmin; w--) { allw[w] = na; for (u32 x = 0; x < 1u << n; x++) if (pc(x) == w) all[na++] = x; } allw[rmin - 1] = na;
    for (int i = 0; i <= m; i++) Lbuf[i] = malloc(4u * (na + 8));
    double t0 = now();
    if (!strcmp(av[9], "gen")) {
        lev = calloc(MM, 4); nlev = 1;
        for (curk = 0; curk < S; curk++) {
            nnx = 0; for (long i = 0; i < nlev; i++) { Node N; build(lev + i * MM, curk, &N); int l = fulllist(&N, Lbuf[curk]); children(&N, Lbuf[curk], l, push); }
            qsort(nx, nnx, MM * 4, cmp); long u = 0; for (long i = 0; i < nnx; i++) if (!i || memcmp(nx + i * MM, nx + (u - 1) * MM, MM * 4)) { memmove(nx + u * MM, nx + i * MM, MM * 4); u++; }
            printf("level %d: %ld kept, %ld different, %.1f s\n", curk + 1, nnx, u, now() - t0); fflush(stdout);
            lev = realloc(lev, (u + 1) * MM * 4); memcpy(lev, nx, u * MM * 4); nlev = u;
        }
        FILE *f = fopen(av[8], "wb"); fwrite(lev, MM * 4, nlev, f); fclose(f); return 0;
    }
    if (!strcmp(av[9], "path")) {                                       /* grids on stdin (m hex rows each): follow the canonical removals of each one */
        long g = 0, bad = 0; u32 r[MM];
        for (;; g++) {
            for (int i = 0; i < m; i++) if (scanf("%x", &r[i]) != 1) { printf("%ld grids followed, %ld lost\n", g, bad); return 0; }
            for (int k = m; k > 0; k--) {                                /* choose the removable row of r[0..k-1], keep it last */
                int w = 99; for (int i = 0; i < k; i++) if (pc(r[i]) < w) w = pc(r[i]);
                int hit = 0;
                for (int i = 0; i < k && !hit; i++) if (pc(r[i]) == w) {
                    u32 q[MM]; int j = 0; for (int W = n; W >= 0; W--) for (int a = 0; a < k; a++) if (a != i && pc(r[a]) == W) q[j++] = r[a];
                    Node A, B; build(q, k - 1, &A); u32 x, y; if (!extend(&A, r[i], w, &B)) continue; hit = 1;
                    if (!alive(&B, &x, &y) || (k < m && !alive(&A, &x, &y))) { bad++; k = 1; }
                    q[j] = r[i]; memcpy(r, q, k * 4);
                }
                if (!hit) { bad++; break; }
            }
        }
    }
    if (!strcmp(av[9], "prof")) {                                       /* random prefixes of the six column cases must be allowed */
        static const int P[6][3] = {{0,0,14},{0,1,12},{0,2,10},{0,3,8},{0,4,6},{1,0,11}}; long bad = 0, N0 = 3000000;
        for (long i = 0; i < N0; i++) {
            const int *q = P[rn() % 6]; int d[NN]; Node N; memset(&N, 0, sizeof N); N.k = 1 + rn() % m; int s = m - N.k, lo[NN], hi[NN]; u32 a, b;
            for (int c = 0; c < n; c++) d[c] = c < q[0] ? 9 : c < q[0] + q[1] ? 8 : c < q[0] + q[1] + q[2] ? 7 : 6;
            for (int c = 0; c < n; c++) { int l = d[c] > s ? d[c] - s : 0, h = d[c] < N.k ? d[c] : N.k; N.cur[c] = l + rn() % (h - l + 1); N.e += N.cur[c]; }
            int ok = limits(&N, lo, hi, &a, &b); for (int c = 0; ok && c < n; c++) ok = lo[c] <= d[c] - N.cur[c] && d[c] - N.cur[c] <= hi[c]; bad += !ok;
        }
        printf("%ld random prefixes of the six column cases, %ld wrongly refused\n", N0, bad); return 0;
    }
    int W = atoi(av[10]), of = atoi(av[11]); u64 seed = strtoull(av[12], 0, 10); double end = atof(av[13]); long maxn = atol(av[14]); char p[600];
    FILE *f = fopen(av[8], "rb"); fseek(f, 0, SEEK_END); nlev = ftell(f) / (MM * 4); rewind(f); lev = malloc(nlev * MM * 4); if (fread(lev, MM * 4, nlev, f) != (size_t)nlev) return 1; fclose(f);
    u32 *o = malloc(4 * nlev); for (long i = 0; i < nlev; i++) o[i] = i; rs = seed * 2 + 1; for (int i = 0; i < 20; i++) rn();
    for (long i = nlev - 1; i > 0; i--) { long j = rn() % (i + 1); u32 x = o[i]; o[i] = o[j]; o[j] = x; }
    snprintf(p, 600, "%s.found%d.txt", av[15], W); out = fopen(p, "a"); snprintf(p, 600, "%s.done%d.csv", av[15], W); FILE *g = fopen(p, "a");
    for (long i = W, c = 0; i < nlev && c < maxn && time(0) < end; i += of, c++) {
        Node N; build(lev + (long)o[i] * MM, S, &N); u64 a = 0, b = 0, g0 = ngrid; memset(kept, 0, sizeof kept); memset(cnt, 0, sizeof cnt); double t = now();
        { int l = fulllist(&N, Lbuf[S]); children(&N, Lbuf[S], l, NULL); }
        for (int k = 0; k <= m; k++) { a += kept[k]; b += cnt[k]; }
        fprintf(g, "%u,%.4f,%llu,%llu,%llu", o[i], now() - t, (unsigned long long)b, (unsigned long long)a, (unsigned long long)(ngrid - g0)); for (int k = S + 1; k <= m; k++) fprintf(g, ",%llu", (unsigned long long)kept[k]); fprintf(g, "\n"); fflush(g);
    }
    fclose(g); return 0;
}
