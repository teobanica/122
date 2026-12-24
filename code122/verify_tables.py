"""Cross-check the archived outputs and, optionally, the matching LaTeX source."""
from argparse import ArgumentParser
from ast import literal_eval
from fractions import Fraction
from math import factorial
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def read(name):
    return (ROOT / name).read_text(encoding="utf-8")


def require(ok, message):
    if not ok:
        raise SystemExit("Mismatch: " + message)


def compact(s):
    return "".join(s.replace(r"\,", "").replace("$", "").split())


def seq(items):
    return ",".join(map(str, items))


parser = ArgumentParser(description=__doc__)
parser.add_argument("tex", type=Path, nargs="?", help="Newton.tex or main.tex")
args = parser.parse_args()
tex = compact(args.tex.read_text(encoding="utf-8")) if args.tex else ""


def in_paper(text):
    if args.tex:
        require(compact(text) in tex, f"absent from {args.tex.name}: {text}")


def row(*fields):
    in_paper("&".join(str(x) for x in fields) + r"\\")


# Section 4. The last factor in groups.py occupies the low bits.
groups = read("groups.txt")
names = {"Z_4": r"\Z_4", "Z_8": r"\Z_8", "Z_9": r"\Z_9",
         "Z_2 x Z_4": r"\Z_4\times\Z_2", "Z_2 x Z_2 x Z_2": r"\Z_2^3"}
entries = re.findall(r"^(.+) cuts (\[.*?\]) good fixing zero (\d+) good total (\d+) of (\d+)$",
                     groups, re.MULTILINE)
require({x[0] for x in entries} == set(names) and len(entries) == 5, "small groups")
for name, cuts, fixed, passing, total in entries:
    order = 1
    for n in re.findall(r"Z_(\d+)", name):
        order *= int(n)
    require(order * int(fixed) == int(passing) and factorial(order) == int(total), name)
    row(names[name], seq(literal_eval(cuts)), passing, total)
hist = literal_eval(groups.split("Z_8 determinant patterns ")[1].splitlines()[0])
require(sum(hist.values()) == factorial(8) and hist["111"] == 0, "Z_8 histogram")
for pattern, polygon in (("110", "A"), ("101", "B")):
    require(hist[pattern] * (8**7 // 2) == 2**33, "Z_8 multiplicity " + polygon)
    perm, vals = re.search(r"Z_8 (\[.*?\]) " + pattern + r" valuations (\[.*?\])", groups).groups()
    row("(" + seq(literal_eval(perm)) + ")", "(" + seq(literal_eval(vals)[1:5]) + ")", polygon)
for factor, weights in [(2, "1,3,8,4"), (8, "1,3,8,1,3,8")]:
    sizes = literal_eval(re.search(r"Z_8 x Z_" + str(factor) +
                                   r".*all one at (\[.*?\])", groups).group(1))
    in_paper(f"({weights})&{seq(sizes)}&{seq([1]*len(sizes))}")
in_paper(r"2^{33}")
print("Section 4: five groups, both cyclic examples and both product tests agree.")

# Section 8. Compare principal minors and traces as exact rational slope triples.
full = read("newton_census.txt")
five = full.split("p=5 representatives=2 total=")[1].split("p=7 inversion")[0].splitlines()
freq5 = [int(x.split("|")[1]) for x in five[1:]]
require(sum(freq5) == int(five[0]) == factorial(5)*5**4 and len(freq5) == 4, "order 5")
in_paper(seq(freq5) + " at p=5")
census = full.split("p=7 representatives=7 total=")[1].splitlines()
counts = {}
for line in census[1:]:
    slopes, count = line.split("|")
    s = tuple(map(Fraction, slopes.split()))
    require(len(s) == 7 and all(a+b == 6 for a, b in zip(s, s[::-1])), "slope symmetry")
    counts[s[:3]] = int(count)
    row("(" + seq(s[:3]) + ")", int(count))
by_traces = {}
for line in read("newton_trace_check.txt").splitlines():
    triple, count = line.split(":")
    by_traces[tuple(Fraction(int(a), 6) for a in triple.split())] = int(count)
require(counts == by_traces and len(counts) == len(census)-1 == 14, "Table 1")
require(sum(counts.values()) == int(census[0]) == factorial(7)*7**6, "Table 1 total")
row("Total", census[0])
print("Section 8: the two censuses agree on all 14 triples and on the total", census[0])

cpu = read("cpu.txt").splitlines()
require(cpu == read("gpu.txt").splitlines()[1:], "first failed pivots")
require(read("rank_cpu.txt") == read("rank_gpu.txt"), "rank profiles")
strata = read("strata.txt")
offsets = read("newton2_offset.txt")
primes, profiles, survivors, orbit_counts, off = [], [], [], [], []
residues = 0
for line in cpu:
    p, total, *hist = map(int, line.split())
    primes.append(p)
    require(sum(hist) == total == factorial(p-2), f"permutations at {p}")
    row(p, total, hist[-1])
    if p == 7:
        require(p**(p-1)*(p-1)**2*hist[-1] == counts[1, 1, 2], "least polygon")
    profile = [x for x in read("rank_cpu.txt").splitlines() if x.startswith(f"{p} ")]
    require(sum(int(t.split()[2]) for t in profile) == total, f"profile sum at {p}")
    profiles.append(len(profile))
    header = f"prime {p} profiles {len(profile)} permutations {total}\n"
    require(header in strata, f"strata header at {p}")
    if p == 5:
        continue
    a, b, c = map(int, re.search(r"P2 T=0 (\d+) T!=0 (\d+) combined (\d+)",
                                  strata.split(header)[1].splitlines()[0]).groups())
    k, orbits, other = map(int, re.search(
        rf"p={p} permutations=(\d+) orbits=(\d+) T_nonzero=(\d+)", offsets).groups())
    reps = [x for x in offsets.splitlines() if x.startswith("orbit ") and len(x.split()) == p+3]
    weights = [tuple(map(int, re.findall(r"=(\d+)", x))) for x in reps]
    require(len(weights) == orbits and sum(m for m, n in weights) == k, f"orbits at {p}")
    require(a+b == c and b == other == p*(p-1)*sum(m*n for m, n in weights), f"P2 at {p}")
    survivors.append(k)
    orbit_counts.append(orbits)
    off.append(other)
    row(p, a, c)
    if p == 7:
        require(c == counts[1, 2, 2], "second polygon")
    residues += 4*orbits*((p-1)//2 - 2)
require(primes == [5, 7, 11, 13] and residues == 456, "prime range and residue checks")
require(read("newton2_trace.txt").startswith(f"{residues} exact residue"), "trace count")
in_paper(seq(profiles) + " distinct profiles")
in_paper("surviving normalized permutations are " + seq(survivors))
in_paper("giving " + seq(orbit_counts) + " orbits")
require(off[:2] == [0, 0], "nonzero phase sum at 7 and 11")
in_paper(f"{off[-1]} at 13")
in_paper(f"{residues} further residue checks")
example = "0 1 2 3 4 8 7 12 6 11 5 10 9"
require("orbit " + example + " multiplicity=78 phases=16914992230656" in offsets, "p=13 example")
in_paper("(" + example.replace(" ", ",") + ")")
in_paper("16914992230656 such phases")
print("Section 8: L_p, rank profiles, P2 branches, the p=13 example and 456 residues agree.")

# Section 11. The rank and residue tests themselves run in check_newton.py.
expected = read("expected.txt")
n = factorial(7) * 2**7
events = [int(x) for x in re.findall(r"P[12] = (\d+)", expected.split("q = 32")[0])]
require(events == [0, 86016, 86016, 86016] and f"all {n} cases" in expected, "order 8")
in_paper(r"\text{permutations}&168&1176&2352&1344")
in_paper(f"each occur {events[1]} times among the {n} choices")
in_paper(f"counts become {8*events[1]} each")
print("Section 11: three events of size 86016 among 645120 doubly normalized cases.")
if args.tex:
    in_paper("https://doi.org/10.5281/zenodo.25605101")
    for path in ROOT.iterdir():
        if path.suffix in {".cpp", ".py", ".cu", ".sh"}:
            in_paper(path.name.replace("_", r"\_"))
    print("Checked the selected rows and counts, file references and software DOI in", args.tex.name)
