"""Exact finite checks for research/torus-swap-lift.md. Run with Python 3.10+."""
from collections import Counter
from itertools import permutations, product
from math import gcd
from pathlib import Path
from subprocess import check_output, run
from sys import argv
from tempfile import TemporaryDirectory

from torus_return_digits import TRIPLES
from torus_return_heights import check, loop

Q = 25366448111847648
p = 1597
M = p**2
K = 3**6
words = {"".join(x) for x in permutations("ABBJJ")}
letters = dict(zip("ABJ", TRIPLES[0]))
d = {}
for x in sorted(words):
    s,b,q = loop("".join(letters[c] for c in x))
    check(s == 1 and q == Q and b%14 == 0 and 0 <= b//2 < Q)
    d[x] = b//2
check(len(set(d.values())) == 30 and d["ABJJB"]-d["BAJJB"] == 21)
check(gcd(Q,7*M) == 1 and Q%9 == 6)
check(Counter(x%3 for x in d.values()) == {0:10,1:10,2:10})
bank = list(d.values())
check(gcd(*[(a-b)//7 for a in bank for b in bank if (a-b)%9 == 0]) == 9*193)
anchors, counts = {}, Counter()
g = 0
for a,b,c in product(bank,repeat=3):
    z = (a+Q*b+Q**2*c)//7
    r = z%K
    g = gcd(g, z-anchors.setdefault(r,z))
    counts[r] += 1
check((len(counts),min(counts.values()),max(counts.values()),g) == (K,25,51,K))
print("Three-block x/7 residues, minimum, maximum, within-class gcd",
      len(counts),min(counts.values()),max(counts.values()),g)

cover1 = {(a+Q*r)%81 for a in bank for r in (0,23)}
cover2 = {(a+Q*b+Q**2*r)%243 for a,b in product(bank,repeat=2) for r in (0,23)}
check({23,50,77} <= cover1 and len(cover2) == 243)
print("One leading block covers the three lifts of 23. Two cover all 243 classes.")


def replay(j,r,y):
    # Meet in the middle with small tables, preserving multiplicity.
    k = j//2
    c = Counter()
    for v in product(bank,repeat=k):
        a = sum(x*Q**i for i,x in enumerate(v))
        if a%3**k == r%3**k:
            c[((r-a)//3**k*pow(Q//3,-k,3**(j-k))%3**(j-k),
               (y-a)*pow(Q,-k,M)%M)] += 1
    total = 0
    for v in product(bank,repeat=j-k):
        b = sum(x*Q**i for i,x in enumerate(v))
        total += c[b%3**(j-k),b%M]
    return total


cases = [(7,23,0,21,23,88,49908,51100,4094487),
         (8,23,9,85,4451,1737156,0,0,0),
         (8,0,9,83,1080,2075997,0,0,0)]
for j,base,low,high,r,y,*_ in cases:
    check(r%27 == base and replay(j,r,y) == low)
print("Independent check of the three extremal cells")
if "--quick" not in argv:
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"count"
        run(["c++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),
             "-o",str(exe)],check=True)
        result = check_output([str(exe)],input=" ".join(map(str,bank)),text=True)
    check([tuple(map(int,line.split())) for line in result.splitlines()] == cases)
    print("Blocks, base, min, max, first minimizing pair, min/max/total empty cells")
    print(result.strip())
