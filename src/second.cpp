// Second, separately written search: m x n 0/1 grids, exactly T ones, no 3x3 of ones, rows >= rmin, columns >= cmin.
// Differences from rowsearch.c: written without reusing its code; usable row by row or on the transposed grid; lines enter heaviest first, and the removable line is a
// lightest one, picked by plain integer sums (no hashing);
// starting shapes are compared through a set of canonical strings; no vector code; fewer pruning rules; column cases are not used.
// Rules used (s rows to come, need_c = ones column c still lacks to reach cmin, R ones to come):
//   A need_c <= s and sum need <= R.            B old rows a,b: a later row has at most 2 ones in their common columns: sum need <= 2s there.
//   C count (old pair, later row) and (old row, later pair) and (later triple) incidences: each kind of row triple has at most 2 common columns.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <chrono>
#include <vector>
#include <set>
#include <string>
#include <algorithm>
#include <random>
using namespace std;
typedef unsigned U;
int m, n, T, rmin, cmin, S; long long visited, tried, found; FILE* gout;
template <class X, int Z> struct Arr { X v[Z]; int len = 0; int size() const { return len; } X& operator[](int i) { return v[i]; } const X& operator[](int i) const { return v[i]; } void push_back(X x) { v[len++] = x; } const X& back() const { return v[len - 1]; } const X* begin() const { return v; } const X* end() const { return v + len; } };
struct Grid { Arr<U, 24> row; Arr<int, 24> wt; int col[24] = {0}; int ones = 0; };
static int bits(U x) { return __builtin_popcount(x); }
static Grid with(const Grid& g, U r) { Grid h = g; h.row.push_back(r); h.wt.push_back(bits(r)); h.ones += bits(r); for (int c = 0; c < n; c++) h.col[c] += r >> c & 1; return h; }

static bool possible(const Grid& g) {
    int k = g.row.size(), s = m - k, R = T - g.ones, needAll = 0; int need[24];
    for (int c = 0; c < n; c++) { need[c] = max(0, cmin - g.col[c]); if (need[c] > s) return false; needAll += need[c]; }
    if (needAll > R || (long)n * s < R) return false;
    if (s == 0) return R == 0;
    long room2 = 0;                                                     // rule B, and room for (old pair, later row)
    for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) {
        U c = g.row[a] & g.row[b]; int q = 0; room2 += min(2, bits(c)) * s; for (; c; c &= c - 1) q += need[__builtin_ctz(c)];
        if (q > 2 * s) return false;
    }
    long room = room2 + (long)k * s * (s - 1) + (long)s * (s - 1) * (s - 2) / 3, used2 = 0, used = 0;
    // cost of the i-th later one of a column with u old ones: u(u-1)/2 old pairs, u*(i-1) mixed pairs, (i-1)(i-2)/2 later pairs. Costs grow with i.
    int c2[256] = {0}, call[1024] = {0}, left = R - needAll;                // c2[x] = how many optional ones cost x
    for (int c = 0; c < n; c++) { int u = g.col[c]; for (int i = 1; i <= s; i++) { int x = u * (u - 1) / 2, y = x + u * (i - 1) + (i - 1) * (i - 2) / 2; if (i <= need[c]) { used2 += x; used += y; } else { c2[x]++; call[y]++; } } }
    for (int x = 0, l = left; l > 0; x++) { int q = min(l, c2[x]); used2 += (long)q * x; l -= q; }
    if (used2 > room2) return false;
    for (int x = 0, l = left; l > 0; x++) { int q = min(l, call[x]); used += (long)q * x; l -= q; }
    return used <= room;
}
// is the last row a lightest row whose (sum of squares, sum of cubes of overlaps, sum of squared column counts) is largest among the lightest?
static bool lastIsRemovable(const Grid& g) {
    int k = g.row.size(), w = g.wt.back(); long long best = -1;
    auto key = [&](int a) { long long p = 0, q = 0, z = 0; for (int b = 0; b < k; b++) if (b != a) { long long t = bits(g.row[a] & g.row[b]); p += t * t; q += t * t * t; } for (int c = 0; c < n; c++) if (g.row[a] >> c & 1) z += g.col[c] * g.col[c]; return (p << 40) + (q << 20) + z; };
    best = key(k - 1); for (int a = 0; a < k - 1; a++) if (g.wt[a] == w && key(a) > best) return false; return true;
}
static string canonical(const Grid& g) {                               // columns as numbers, sorted; least over all row orders respecting weight
    int k = g.row.size(); vector<int> p(k); for (int i = 0; i < k; i++) p[i] = i; string best;
    vector<vector<int>> blocks; for (int i = 0; i < k;) { int j = i; while (j < k && g.wt[j] == g.wt[i]) j++; blocks.push_back({i, j}); i = j; }
    while (true) {
        string s(n, 0); for (int c = 0; c < n; c++) { int x = 0; for (int i = 0; i < k; i++) x = 2 * x + (g.row[p[i]] >> c & 1); s[c] = (char)(x + 1); } sort(s.begin(), s.end());
        if (best.empty() || s < best) best = s;
        size_t b = 0; while (b < blocks.size() && !next_permutation(p.begin() + blocks[b][0], p.begin() + blocks[b][1])) b++; if (b == blocks.size()) break;
    }
    return best;
}
static Grid fromString(const string& s, int k) { Grid g; for (int i = 0; i < k; i++) { U r = 0; for (int c = 0; c < n; c++) if ((s[c] - 1) >> (k - 1 - i) & 1) r |= 1u << c; g = with(g, r); } return g; }
struct Same { int a[300], b[300], len = 0; };                            // pairs of identical columns a < b
static Same same(const Grid& g) { Same z; U cc[24] = {0}; for (int a = 0; a < g.row.size(); a++) for (int c = 0; c < n; c++) cc[c] |= (g.row[a] >> c & 1) << a; for (int c = 0; c < n; c++) for (int d = c + 1; d < n; d++) if (cc[c] == cc[d]) { z.a[z.len] = c; z.b[z.len++] = d; } return z; }
static bool swapsOk(const Same& z, U r) { for (int i = 0; i < z.len; i++) if ((r >> z.a[i] & 1) && !(r >> z.b[i] & 1)) return false; return true; }   // ones come last
static bool fits(const Grid& g, U r) { int k = g.row.size(); for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) if (bits(r & g.row[a] & g.row[b]) > 2) return false; return true; }
template <class F> static void grow(const Grid& g, const vector<U>& cand, F keep) {
    int k = g.row.size(), s = m - k, R = T - g.ones, last = k ? g.wt.back() : n; Same z = same(g);
    for (U r : cand) {
        int w = bits(r); if (w < rmin || w > last || w * s < R) continue;      // all later rows have at most w ones
        if ((s == 1 && w != R) || !swapsOk(z, r)) continue;
        tried++; Grid h = with(g, r); if (!lastIsRemovable(h) || !possible(h)) continue; visited++; keep(h, r);
    }
}
static void report(const Grid& g) { found++; for (U r : g.row) fprintf(gout, "%x ", r); fprintf(gout, "\n"); fflush(gout); }
static void deep(const Grid& g, const vector<U>& cand) {
    if ((int)g.row.size() == m) { report(g); return; }
    grow(g, cand, [&](const Grid& h, U r) {
        int k = g.row.size(), w = h.wt.back(), s = m - k - 1, R = T - h.ones; if (!s) { report(h); return; }
        U must = 0; for (int c = 0; c < n; c++) if (cmin - h.col[c] == s) must |= 1u << c;
        vector<U> com; for (int a = 0; a < k; a++) if (bits(r & g.row[a]) > 2) com.push_back(r & g.row[a]);
        sort(com.begin(), com.end(), [](U a, U b) { return bits(a) > bits(b); });
        vector<U> next; next.reserve(cand.size() / 2 + 1); int top = min(w, R - rmin * (s - 1));
        for (U x : cand) { int q = bits(x); if (q > top || (x & must) != must) continue; bool ok = true; for (U c : com) if (bits(x & c) > 2) { ok = false; break; } if (ok) next.push_back(x); }
        deep(h, next);
    });
}
static vector<U> allRows(const Grid& g) { vector<U> v; int hi = T - rmin * (m - 1); for (U x = 0; x < (1u << n); x++) { int w = bits(x); if (w >= rmin && w <= hi && fits(g, x)) v.push_back(x); } return v; }
int main(int ac, char** av) {
    if (ac < 9) { puts("second m n T rmin cmin S shapes.txt gen | run worker of seed endepoch outprefix"); return 1; }
    m = atoi(av[1]); n = atoi(av[2]); T = atoi(av[3]); rmin = atoi(av[4]); cmin = atoi(av[5]); S = atoi(av[6]);
    if (!strcmp(av[8], "gen")) {
        set<string> level{string(n, (char)1)};
        for (int k = 0; k < S; k++) { set<string> up; for (auto& t : level) { Grid g = fromString(t, k); grow(g, allRows(g), [&](const Grid& h, U) { up.insert(canonical(h)); }); } level.swap(up); printf("level %d: %zu different\n", k + 1, level.size()); fflush(stdout); }
        FILE* f = fopen(av[7], "w"); for (auto& t : level) { for (char c : t) fprintf(f, "%02x", (unsigned char)c); fprintf(f, "\n"); } fclose(f); return 0;
    }
    vector<string> sh; { FILE* f = fopen(av[7], "r"); char b[256]; while (fscanf(f, "%255s", b) == 1) { string t; for (int c = 0; c < n; c++) { unsigned x; sscanf(b + 2 * c, "%2x", &x); t += (char)x; } sh.push_back(t); } fclose(f); }
    int W = atoi(av[9]), of = atoi(av[10]); vector<int> ord(sh.size()); for (size_t i = 0; i < ord.size(); i++) ord[i] = i; mt19937_64 rng(atoi(av[11])); shuffle(ord.begin(), ord.end(), rng); double end = atof(av[12]); string p = av[13];
    gout = fopen((p + ".found" + to_string(W) + ".txt").c_str(), "a"); FILE* d = fopen((p + ".done" + to_string(W) + ".csv").c_str(), "a");
    for (size_t i = W; i < ord.size() && time(0) < end; i += of) { auto t0 = chrono::steady_clock::now(); long long a = tried, b = visited, c = found; Grid g = fromString(sh[ord[i]], S); deep(g, allRows(g));
        fprintf(d, "%d,%.4f,%lld,%lld,%lld\n", ord[i], chrono::duration<double>(chrono::steady_clock::now() - t0).count(), tried - a, visited - b, found - c); fflush(d); }
    fclose(d); return 0;
}
