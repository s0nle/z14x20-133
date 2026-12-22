"""Portable driver: builds the two programs and runs one of them on 14x20 (134 ones) or 13x20 (126 ones).

  python run.py build [--program 1|2]     (default: both)
  python run.py 13x20 [--program 1|2] [--jobs N]
  python run.py 14x20 [--program 1|2] [--jobs N]

Binaries go to bin/, output to results/. Program 1 needs a processor with AVX2."""
import argparse, glob, gzip, os, shutil, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import zcheck

EXT = ".exe" if os.name == "nt" else ""
SPLIT = 5                                       # rows in a starting shape
SEED = "2026"
CASES = {"14x20": (14, 20, 134, 9, 6), "13x20": (13, 20, 126, 6, 6)}   # m, n, ones, row minimum, column minimum


def binary(program):
    return os.path.join(ROOT, "bin", ("rowsearch" if program == 1 else "second") + EXT)


def build(program):
    names = ("CC", "gcc", "clang") if program == 1 else ("CXX", "g++", "clang++")
    wanted = os.environ.get(names[0])
    compiler = next((c for c in ([wanted] if wanted else names[1:]) if shutil.which(c)), None)
    if not compiler:
        sys.exit(f"no compiler found (tried {wanted or ', '.join(names[1:])}); set {names[0]}")
    source = os.path.join(ROOT, "src", "rowsearch.c" if program == 1 else "second.cpp")
    flags = ["-O3", "-march=native"] + ([] if program == 1 else ["-std=c++17"]) + (["-static"] if os.name == "nt" else [])
    os.makedirs(os.path.join(ROOT, "bin"), exist_ok=True)
    command = [compiler] + flags + ["-o", binary(program), source]
    print(" ".join([compiler] + flags), os.path.basename(source), flush=True)
    subprocess.run(command, check=True)


def commands(program, case, shapes):
    """The command that writes the starting shapes, and a function giving the command of one worker."""
    exe, dims = binary(program), [str(x) for x in CASES[case]]
    if program == 1:
        base = [exe] + dims + ["0", str(SPLIT), shapes]          # "0": the unused option prof is off
        return base + ["gen"], lambda w, of, end, out: base + ["run", str(w), str(of), SEED, end, "1000000000", out]
    base = [exe] + dims + [str(SPLIT), shapes]
    return base + ["gen"], lambda w, of, end, out: base + ["run", str(w), str(of), SEED, end, out]


def read_done(out):
    rows = []
    for name in glob.glob(out + ".done*.csv"):
        with open(name) as f:
            rows += [line.strip().split(",") for line in f if line.endswith("\n")]
    return rows


def compare(rows, program, case):
    """Compare rows_tried, kept and grids of every finished shape with the published run."""
    path = os.path.join(ROOT, "data", f"program{program}_{case}_T{CASES[case][2]}.csv.gz")
    if not os.path.exists(path):
        return
    with gzip.open(path, "rt") as f:
        next(f)
        published = {x[0]: x[2:5] for x in (line.strip().split(",") for line in f)}
    different = sum(published.get(x[0]) != x[2:5] for x in rows)
    print(f"compared with data/{os.path.basename(path)}: {len(rows)} shapes, {different} differ")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=["build", "14x20", "13x20"])
    ap.add_argument("--program", type=int, choices=[1, 2], help="default 1; for build, both")
    ap.add_argument("--jobs", type=int, default=2, help="number of processes (default 2)")
    ap.add_argument("--time-limit", type=float, help="stop starting new shapes after this many seconds")
    ap.add_argument("--out", help="output folder (default results/<case>_program<p>); must be empty")
    a = ap.parse_args()
    if a.case == "build":
        for p in [a.program] if a.program else [1, 2]:
            build(p)
        return 0
    a.program = a.program or 1
    build(a.program)
    folder = a.out or os.path.join(ROOT, "results", f"{a.case}_program{a.program}")
    if os.path.isdir(folder) and os.listdir(folder):
        sys.exit(f"output folder is not empty: {os.path.relpath(folder)} (delete it or use --out)")
    os.makedirs(folder, exist_ok=True)
    shapes, out = os.path.join(folder, "shapes"), os.path.join(folder, "run")
    gen, worker = commands(a.program, a.case, shapes)
    start = time.time()
    subprocess.run(gen, check=True)
    if a.program == 1:
        total = os.path.getsize(shapes) // 64
    else:
        with open(shapes) as f:
            total = sum(1 for _ in f)
    print(f"{total} starting shapes; running {a.jobs} processes", flush=True)
    end = str(int(time.time() + a.time_limit)) if a.time_limit else "1e18"
    procs = [subprocess.Popen(worker(w, a.jobs, end, out)) for w in range(a.jobs)]
    try:
        last = time.time()
        while any(p.poll() is None for p in procs):
            time.sleep(1)
            if time.time() - last >= 60:
                last = time.time()
                print(f"  {len(read_done(out))} of {total} shapes done", flush=True)
    finally:
        for p in procs:
            if p.poll() is None:
                p.kill()

    rows = read_done(out)
    complete = sorted(int(x[0]) for x in rows) == list(range(total)) and all(p.returncode == 0 for p in procs)
    grids = []
    for name in glob.glob(out + ".found*.txt"):
        with open(name) as f:
            grids += [[int(t, 16) for t in line.split()] for line in f if line.strip()]
    print(f"{len(rows)} of {total} shapes finished; every shape exactly once: {complete}")
    print(f"rows tried {sum(int(x[2]) for x in rows)}; CPU-hours {sum(float(x[1]) for x in rows) / 3600:.2f}; "
          f"wall {(time.time() - start) / 60:.1f} min")
    print(f"grids found: {len(grids)}")
    m, n, T = CASES[a.case][:3]
    for g in grids:
        M = [[r >> j & 1 for j in range(n)] for r in g]
        print(f"grid with {zcheck.ones(M)} ones, valid: {len(M) == m and zcheck.ones(M) == T and zcheck.is_valid(M)}")
        for row in M:
            print("".join(map(str, row)))
    compare(rows, a.program, a.case)
    if not complete:
        print("INCOMPLETE: this run proves nothing")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
