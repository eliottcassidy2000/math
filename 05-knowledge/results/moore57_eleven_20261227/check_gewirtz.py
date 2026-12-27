"""Exact finite check of the holonomy theorem. Python 3 and a C++17 compiler."""
from pathlib import Path
import os
import runpy
import struct
import subprocess
import tempfile
from collections import Counter

here = Path(__file__).resolve().parent
model = "moore57_metagraph_seams_20261124/gewirtz-model.py"
path = here.parent / model
if not path.exists():
    path = Path("05-knowledge/results") / model
M = runpy.run_path(str(path))
gens = [bytes(g) for g in M["G"]]
H = M["H"]
I = bytes(range(56))

def check(ok):
    if not ok:
        raise ArithmeticError("failed check")

def mul(g, h):
    return h.translate(g+bytes(range(56, 256)))

def inv(g):
    return bytes(sorted(range(56), key=g.__getitem__))

def compatible(g, h):
    return all(i != j for i, j in zip(g, h))

def parity(g):
    seen = set()
    odd = 0
    for x in g:
        if x not in seen:
            odd ^= 1
            while x not in seen:
                seen.add(x)
                x = g[x]
    return odd  # 56 is even

def main():
    adj = [[not h & k for k in H] for h in H]
    check(len(adj) == 56 and all(sum(r) == 10 for r in adj))
    for g in gens:
        check(sorted(g) == list(I))
        check(all(adj[g[i]][g[j]] == adj[i][j] for i in I for j in I))
    tags, G = {I: 0}, [I]
    for x in G:
        for g, bit in zip(gens, [0]*6+[1, 2]):
            y, t = mul(x,g), tags[x]^bit
            if y not in tags:
                tags[y] = t
                G.append(y)
            check(tags[y] == t)
    check(Counter(tags.values()) == {j: 20160 for j in range(4)})
    source = [25,27,33,35,37,39,45,47,49,50,53,54]
    target = {9,11,14,15,25,26,29,31,32,34,37,39,41,43,44,47,48,51,53,54}
    counts = Counter()
    seeds = []
    for g in G:
        check(parity(g) == (sum(g[i] in target for i in source) % 2)
              == (tags[g] in (1, 2)))
        if tags[g] not in (0, 3) or not compatible(I, g):
            continue
        e = sum(adj[i][g[i]] for i in I)
        counts[tags[g], e] += 1
        if tags[g] == 0 and e == 8:
            seeds.append(g)
    check(counts == {(0,8):2520, (0,14):5760, (3,8):10080, (3,20):2520})
    print("Group order", len(G), "rectangle parity checked on every element")
    print("Even derangements (tag, e)", dict(sorted(counts.items())))
    p = seeds[0]
    central = [g for g in G if mul(p,g) == mul(g,p)]
    check(len(central)*len(seeds) == len(G))
    A, B = [], []
    for g in G:
        if tags[g] in (0,3) and compatible(g,I) and compatible(g,p):
            (A if tags[g] == 0 else B).append(g)
    check((len(A),len(B)) == (3400,7812))
    index = {g:i for i,g in enumerate(A)}
    orbit = [-1]*len(A)
    for i,x in enumerate(A):
        if orbit[i] != -1:
            continue
        orbit[i] = i
        Q = [x]
        for y in Q:
            images = [mul(mul(g,y),inv(g)) for g in central]+[mul(p,inv(y))]
            for z in images:
                j = index[z]
                if orbit[j] == -1:
                    Q.append(z)
                    orbit[j] = i
                check(orbit[j] == i)
    print("Seed centralizer", len(central), "candidates", len(A), len(B),
          "third-choice orbits", len(set(orbit)), flush=True)
    binary = b"".join(A+B)+struct.pack("=3400I", *orbit)
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work) / "search"
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                        str(here / "gewirtz_holonomy.cpp"), "-o", str(exe)], check=True)
        subprocess.run([str(exe)], input=binary, check=True)

if __name__ == "__main__":
    main()
