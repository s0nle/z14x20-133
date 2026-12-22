"""Checks that the files in data/ are complete and add up to the published totals, and that the sources are the
ones named in data/RESULTS.txt. It checks the records of the runs; it does not repeat the search.

  python verify_data.py
"""
import gzip, hashlib, os, sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SOURCES = {"src/rowsearch.c": "ef72ce5db576b86a14e0478bdfb71741f2d2419cbf63741fcb3c392c598dd67b",
           "src/second.cpp": "b9a992fe577613d6d8de97f7d8815ee0bcd5d8438211429b761ed13aa45d576e"}
# file: (starting shapes, rows tried, grids, CPU-hours to two decimals)
RUNS = {"program1_14x20_T134": (272880, 12262642748, 0, "2.60"),
        "program2_14x20_T134": (287300, 13998268658, 0, "2.48"),
        "program1_13x20_T126": (47889, 282626921, 0, "0.11")}


def main():
    ok = True
    for name, want in SOURCES.items():
        with open(os.path.join(ROOT, name), "rb") as f:
            got = hashlib.sha256(f.read()).hexdigest()
        print(f"{name}: sha256 {'matches' if got == want else 'DIFFERS: ' + got}")
        ok &= got == want
    for name, (shapes, tried, grids, hours) in RUNS.items():
        with gzip.open(os.path.join(ROOT, "data", name + ".csv.gz"), "rt") as f:
            head = f.readline().strip().split(",")
            rows = [line.strip().split(",") for line in f]
        well_formed = head[:5] == ["shape", "seconds", "rows_tried", "kept", "grids"] and all(len(x) == len(head) for x in rows)
        complete = [int(x[0]) for x in rows] == list(range(shapes))
        if len(head) > 5:                       # program 1: kept is the sum of the per-level counts
            well_formed &= all(int(x[3]) == sum(map(int, x[5:])) for x in rows)
        got = (len(rows), sum(int(x[2]) for x in rows), sum(int(x[4]) for x in rows),
               f"{sum(float(x[1]) for x in rows) / 3600:.2f}")
        good = well_formed and complete and got == (shapes, tried, grids, hours)
        print(f"{name}: {got[0]} shapes, each exactly once: {complete}; rows tried {got[1]}; grids {got[2]}; "
              f"CPU-hours {got[3]}; {'OK' if good else 'FAILED'}")
        ok &= good
    print("ALL DATA CHECKS PASSED" if ok else "DATA CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
