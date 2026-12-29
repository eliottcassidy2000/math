"""Exact Walsh transform of the period-12 cycle counts, all cutoffs 1..2000."""
from itertools import accumulate, product
from math import isqrt

N = 2000
D, G, E, H = ([0]*(N+1) for _ in range(4))
masks = {(a, b): [0]*(N+1) for a, b in product(range(2), repeat=2)}

# Enumerate divisor pairs independently of the lattice counts.
for d in range(1, N+1):
    for n in range(d, N+1, d):
        D[n] += 1
        for (a, b), counts in masks.items():
            counts[n] += (d*5**a*7**b) % 12 in (3, 5, 9)

# All four bounded wedges lie in this box. In the Pell wedge,
# |u^2-3v^2| exceeds max(u^2,v^2)/4 for every nonzero point.
B = isqrt(4*N)
for u, v in product(range(-B, B+1), repeat=2):
    g, e, h = u*u+v*v, u*u+u*v+v*v, abs(u*u-3*v*v)
    if 0 < g <= N:
        G[g] += 1
    if 0 < e <= N:
        E[e] += 1
    if 0 < h <= N and min(u, v) >= 0 and (u > 2*v or 2*u < 3*v):
        H[h] += 1

assert all(g % 4 == 0 and e % 6 == 0 for g, e in zip(G, E))
G, E = [g//4 for g in G], [e//6 for e in E]
for arr in [D, G, E, H, *masks.values()]:
    arr[:] = accumulate(arr)

for n in range(1, N+1):
    d = D[n] - D[n//2] + 3*D[n//3] - 3*D[n//6]
    g, e, h = G[n] + G[n//3], E[n] + E[n//2], H[n]
    for (a, b), counts in masks.items():
        assert 4*counts[n] == d + (-1)**b*g - (-1)**a*e - (-1)**(a+b)*h
    if n in (80, 2000):
        print("X =", n, "D,G,E,H =", D[n], G[n], E[n], H[n])
        print("R00,R10,R01,R11 =", *(masks[j%2, j//2][n] for j in range(4)))
print("All four signs agree at every integer cutoff from 1 through", N)


# Strict excess on [300,599] propagates by superadditivity.
def classify(label, counts):
    fixed = [j for j in range(1, 300) if counts[j] == j]
    assert all(counts[j] > j for j in range(300, 600))
    print(label, "fixed points", *fixed)


for a,b in ((0, 0), (1, 0), (0, 1), (1, 1)):
    classify(f"R{a}{b}", masks[a, b])
classify("R00 omitting 3", [c - n//3 for n, c in enumerate(masks[0, 0])])
