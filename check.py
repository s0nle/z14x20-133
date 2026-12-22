"""Checks of the search programs.
(1) small sizes: the same classes of grids as a plain brute force written separately;
(2) known values; every reported grid is checked with zcheck.py.

  python run.py build
  python check.py               program 1 (rowsearch.c)
  python check.py --program 2   program 2 (second.cpp)
"""
import argparse, glob, itertools, os, subprocess, sys, tempfile, time
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import zcheck

EXT = ".exe" if os.name == "nt" else ""


def search(program, m, n, T, rmin, cmin, S=2):
    """All grids reported by one program, and the number of partial grids it kept."""
    exe = os.path.join(ROOT, "bin", ("rowsearch" if program == 1 else "second") + EXT)
    with tempfile.TemporaryDirectory() as d:
        shapes, out = os.path.join(d, "shapes"), os.path.join(d, "o")
        dims = [str(x) for x in (m, n, T, rmin, cmin)]
        a = [exe] + dims + (["0"] if program == 1 else []) + [str(S), shapes]
        subprocess.run(a + ["gen"], check=True, capture_output=True)
        tail = ["1000000000"] if program == 1 else []
        subprocess.run(a + ["run", "0", "1", "1", "1e18"] + tail + [out], check=True)
        with open(out + ".done0.csv") as f:
            done = [line.split(",") for line in f]
        if program == 1:
            total = os.path.getsize(shapes) // 64
        else:
            with open(shapes) as f:
                total = sum(1 for _ in f)
        assert sorted(int(x[0]) for x in done) == list(range(total)), "not every shape was finished"
        grids = []
        for name in glob.glob(out + ".found*"):
            with open(name) as f:
                grids += [tuple(int(t, 16) for t in line.split()) for line in f]
        return grids, sum(int(x[3 if program == 1 else 2]) for x in done)


def canon_small(rows, n):
    best = None
    for p in itertools.permutations(rows):
        c = tuple(sorted(sum((p[i] >> j & 1) << i for i in range(len(p))) for j in range(n)))
        if best is None or c < best:
            best = c
    return best


def brute(m, n, T, rmin, cmin):
    masks = [x for x in range(1 << n) if bin(x).count("1") >= rmin]
    out = set()

    def go(rows, i, e):
        if len(rows) == m:
            if e == T and all(sum(r >> j & 1 for r in rows) >= cmin for j in range(n)):
                out.add(canon_small(rows, n))
            return
        for j in range(i, len(masks)):
            x = masks[j]
            w = bin(x).count("1")
            if e + w + rmin * (m - len(rows) - 1) > T:
                continue
            if any(bin(x & a & b).count("1") > 2 for a, b in itertools.combinations(rows, 2)):
                continue
            go(rows + [x], j, e + w)

    go([], 0, 0)
    return out


def small(program, case):
    grids, _ = search(program, *case)
    A = {canon_small(x, case[1]) for x in grids}
    B = brute(*case)
    return case, len(A), len(B), A == B


def invariant(R):
    """Equal for equivalent grids, so the number of different values is a lower bound for the number of classes."""
    m = len(R)
    t = [[bin(x & y).count("1") for y in R] for x in R]
    k = [hash(tuple(sorted(q))) for q in t]
    for _ in range(3):
        k = [hash((k[i], tuple(sorted((k[j], t[i][j]) for j in range(m))))) for i in range(m)]
    triples = sorted(bin(x & y & z).count("1") for x, y, z in itertools.combinations(R, 3))
    return hash((tuple(sorted(k)), tuple(triples)))


def known(program, case, S):
    m, n, T, rmin, cmin = case
    grids, kept = search(program, *case, S=S)
    valid = True
    for R in grids:
        M = [[x >> j & 1 for j in range(n)] for x in R]
        valid = valid and len(M) == m and zcheck.ones(M) == T and zcheck.is_valid(M)
    return case, len(grids), len({invariant(R) for R in grids}), valid, kept


SMALL = [(4, 4, 12, 1, 1), (4, 5, 14, 2, 1), (4, 6, 17, 2, 2), (5, 5, 17, 2, 2), (5, 5, 18, 3, 3), (5, 5, 19, 3, 3),
         (5, 5, 20, 3, 3), (6, 5, 20, 2, 3), (5, 6, 21, 3, 2), (5, 6, 22, 3, 3), (5, 6, 19, 3, 2), (5, 7, 24, 3, 2),
         (5, 7, 25, 4, 2), (6, 6, 25, 3, 3), (6, 6, 26, 3, 3), (6, 6, 24, 4, 4)]
# (m, n, ones, row minimum, column minimum), rows in a starting shape, should grids exist?
KNOWN = [((8, 9, 45, 3, 3), 3, True), ((8, 9, 46, 4, 4), 3, False),
         ((10, 11, 64, 4, 4), 3, True), ((10, 11, 65, 5, 5), 3, False),
         ((11, 17, 97, 7, 4), 4, False),
         ((12, 17, 103, 7, 4), 4, True), ((12, 17, 104, 8, 5), 4, False),
         ((12, 18, 109, 6, 6), 4, False)]
SLOW = (12, 17, 103, 7, 4)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--program", type=int, choices=[1, 2], default=1)
    ap.add_argument("--jobs", type=int, default=2, help="number of processes (default 2)")
    ap.add_argument("--skip-slow", action="store_true", help="skip the slowest case, 12x17 with 103 ones")
    a = ap.parse_args()
    exe = os.path.join(ROOT, "bin", ("rowsearch" if a.program == 1 else "second") + EXT)
    if not os.path.exists(exe):
        sys.exit("binary not found in bin/; run: python run.py build")
    t0 = time.time()
    failed = 0
    cases = [k for k in KNOWN if not (a.skip_slow and k[0] == SLOW)]
    with ProcessPoolExecutor(a.jobs) as ex:
        A = [ex.submit(small, a.program, c) for c in SMALL]
        B = [ex.submit(known, a.program, c, S) for c, S, _ in cases]
        for f in A:
            case, x, y, same = f.result()
            failed += not same
            print(f"small {case}: program {x} classes, brute force {y}, same: {same}", flush=True)
        for f, (_, _, expected) in zip(B, cases):
            case, count, kinds, valid, kept = f.result()
            ok = valid and (count > 0) == expected and (case != SLOW or kinds == 1)
            failed += not ok
            print(f"known {case}: {count} grids, {kinds} kinds, all valid: {valid}, kept {kept}, "
                  f"as expected: {ok} ({time.time() - t0:.0f} s)", flush=True)
    if a.skip_slow:
        print(f"skipped: {SLOW}")
    print(f"program {a.program}: {'ALL CHECKS PASSED' if not failed else f'{failed} CHECKS FAILED'} "
          f"({time.time() - t0:.0f} s)")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
