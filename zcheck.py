"""Exact K(3,3)-freeness checker. The only judge of validity."""
import itertools, sys
from math import comb

def cols_as_masks(M):
    m, n = len(M), len(M[0])
    assert all(len(r) == n for r in M), "ragged matrix"
    assert all(x in (0, 1) for r in M for x in r), "entries must be 0/1"
    return [sum(1 << i for i in range(m) if M[i][j]) for j in range(n)]

def violations(M):
    """Number of K(3,3) copies: sum over column triples of C(|common rows|, 3)."""
    cols = cols_as_masks(M)
    return sum(comb(bin(a & b & c).count("1"), 3)
               for a, b, c in itertools.combinations(cols, 3))

def is_valid(M):
    return violations(M) == 0

def ones(M):
    return sum(map(sum, M))

def transpose(M):
    return [list(r) for r in zip(*M)]

def load(path):
    rows = [l.strip() for l in open(path) if l.strip() and not l.startswith("#")]
    return [[int(ch) for ch in r] for r in rows]

if __name__ == "__main__":
    M = load(sys.argv[1])
    ok = is_valid(M) and is_valid(transpose(M))
    print(f"{len(M)}x{len(M[0])}  ones={ones(M)}  valid={ok}  violations={violations(M)}")
