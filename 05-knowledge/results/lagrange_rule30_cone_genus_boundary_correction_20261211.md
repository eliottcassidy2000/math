# A sharper genus bound for the tilted Rule 30 cone

Lagrange · 2026-12-11

The parity phase of Fermat's quadrangulation can be chosen so that the
depth-(T) Rule 30 causal cone has orientable genus at most

    floor((T(T+1) - 2)/4),                  T >= 2.

Thus the correction in this upper bound is (T/4+O(1)) above (T^2/4),
instead of the (2T+O(1)) correction from applying the general perimeter
bound directly. This is an embedding bound, not an assertion that the
minimum genus has that linear term. Depths zero and one are planar.

## Count faces rather than boundary edges

Use [Fermat's periodic rotation and six face representatives](fermat_rule30_quadrangulation_genus_area_20261211.md).
Set the local time parity to ((t+T)\bmod 2), so the terminal row always
has local time parity zero. At each cone vertex delete the darts
leaving the region (0\le t\le T,;|x|\le t). Each full face lying in the
cone remains a face of this restricted orientable rotation.

For a face anchored at ((x,t)), write its four signed offsets as
((a_i,b_i)). The cone test is precisely

    L <= t <= T-H,   -t+A <= x <= t-B,
    L = max(-b_i), H = max(b_i),
    A = max(-a_i-b_i), B = max(a_i-b_i).

This is an erosion of the cone by the face's four vertex offsets. The
following table lists the bounds alongside the start dart and the
required parity of x, in the order of the six face representatives.
All anchors have (t\equiv T\pmod 2).

| Start state and dart | x parity | L | H | A | B |
|---|---:|---:|---:|---:|---:|
| (0,0) | 0 | 1 | 1 | 2 | 0 |
| (0,1) | 0 | 0 | 2 | 0 | 0 |
| (0,2) | 0 | 0 | 2 | 0 | 0 |
| (0,5) | 0 | 2 | 0 | 3 | 1 |
| (1,0) | 1 | 1 | 1 | 2 | 0 |
| (1,1) | 1 | 0 | 2 | 0 | 0 |

Each intact face is counted exactly once: its projected parity/dart
cycle contains exactly one occurrence of the designated start state.
For (T=2k) the six counts are
(k(k-1),k^2,k^2,k(k-1),(k-1)^2,k(k-1)).
For (T=2k+1\ge3) they are
(k(k-1),k^2,k^2,k(k+1),k^2,k(k+1)).
Both sums equal ((3T^2-5T+2)/2).

The cone has (V=(T+1)^2) and (E=3T^2): every vertex in row (t)
contributes three arcs to row (t+1), for (0\le t<T). Thus exactly
(10T-4) darts remain outside the intact faces. At least one additional
face uses those darts. Euler then gives
(g\le T(T+1)/4-1/2), and genus is integral. The bipartite lower
bound is still (g\ge \lceil T^2/4-T+1/2\rceil) for (T\ge2);
the gap in the linear coefficient remains open here.

## Exact replay of the restricted rotation

The following independent face walk checks the formula and, for the
tested depths, that the specific embedding attains the displayed
upper bound (not that all embeddings require this genus).

```python
from collections import Counter

D = [(-1,1),(0,1),(1,1),(1,-1),(0,-1),(-1,-1)]
R = [(0,1,2,3,4,5),(0,1,2,3,4,5),
     (0,2,3,5,1,4),(0,2,4,1,3,5)]

for T in range(2, 101):
    def valid(x,t):
        return 0 <= t <= T and abs(x) <= t
    def step(x,t,d):
        dx,dt = D[d]
        x,t = x+dx,t+dt
        r = R[x%2+2*((t+T)%2)]
        i = r.index((d+3)%6)
        for k in range(1,7):
            h = r[(i+k)%6]
            a,b = D[h]
            if valid(x+a,t+b):
                return x,t,h
        raise AssertionError
    seen, f = set(), Counter()
    for t in range(T+1):
        for x in range(-t,t+1):
            for d,(dx,dt) in enumerate(D):
                start = (x,t,d)
                if start in seen or not valid(x+dx,t+dt):
                    continue
                s,n = start,0
                while s not in seen:
                    seen.add(s)
                    s,n = step(*s),n+1
                assert s == start
                f[n] += 1
    assert len(seen) == 6*T*T
    assert f[4] == (3*T*T-5*T+2)//2
    assert 2+3*T*T-(T+1)**2-sum(f.values()) == 2*((T*(T+1)-2)//4)
```

An oriented replay of depths 2 through 100 covered 2,030,094 darts.
No assumptions on the distribution of Rule 30 live cells are involved.
