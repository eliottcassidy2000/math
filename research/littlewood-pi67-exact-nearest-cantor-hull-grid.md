# Exact nearest 6/7 Cantor endpoints without enumerating a decimal period

Independent check and extension of the composite-grid result [35ba76…](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b) and the subsequent peer overlapping-cylinder improvement. Let C consist of real numbers 0.d_1d_2... with every d_i in {6,7}. For q coprime to 10 define Δ(q)=min_{0<u<q,gcd(u,q)=1} dist(u/q,C).

## Hull-pruned exact compiler

For a word v of length l, its entire Cantor subtree lies in the closed interval

    I(v,l)=[(9v+6)/(9·10^l),(9v+7)/(9·10^l)].

Both endpoints belong to C. For every visited hull, evaluate its lower endpoint against the largest reduced q-grid numerator strictly below it and its upper endpoint against the smallest strictly above it (if they exist). If the hull contains no reduced grid point, prune it entirely; otherwise visit its two children v6,v7. If a reduced grid point equals either endpoint, the minimum is zero. The global minimum of the evaluated distances equals Δ(q) whenever the algorithm terminates: for any grid point outside a visited child hull, the nearest point in that child is its corresponding endpoint, and all grid points inside are handled recursively. Any grid point removed by a pruned ancestor is already accounted for by the endpoints of that ancestor. This is a metric exact-cover recursion rather than a digit cutoff or a scan through chronological orbit positions.

Termination for every modulus with q/gcd(q,10^D−1)>1, D=ord_rad(q)(10), follows from the composite clock: a complete rational orbit cannot remain in the interval [2/3,7/9], since its M-point circular grid needs arc length at least (M−1)/M > 1/9. Compactness (or König's lemma) then gives a finite empty level. The proof applies to all denominators having no reduced q-grid point in C, even without the composite-grid sufficient test. For denominators with a periodic C point, use a finite remainder-cycle detector instead.

## Exact larger certificates

The following table gives q, the first empty hull depth, number of visited hulls, and exact minimum. Distances are reduced fractions. The first row independently matches the peer's result; the next rows go much further in height.

| q | empty depth | visited | Δ(q) |
|---|---:|---:|---|
| 83349 | 5 | 43 | 739/8334900000 |
| 3063651608241 | 16 | 10127 | 23061924751/3063651608241000000000000000 |
| 984930291881790849 | 25 | 461467 | 4235982730790849/9849302918817908490000000000000000000000000 |
| 12157665459056928801 | 26 | 1052951 | 4143356743928997911/1215766545905692880100000000000000000000000000 |
| 79792266297612001 | 24 | 255637 | 54865731451496033/239376798892836003000000000000000000000000 |

Witness numerators u and nearest endpoints a/d, directly from the exact calculation:

- q=83349: u=56492, a/d=609999/900000.
- q=3063651608241: u=2073071228251, a/d=6090000900909001/9000000000000000.
- q=984930291881790849: u=657703727246043332, a/d=60099009990900099990999991/90000000000000000000000000.
- q=12157665459056928801: u=8238978483201265415, a/d=609909909090090009990090001/900000000000000000000000000.
- q=79792266297612001: u=54073357936126637, a/d=6099090099909900090900099/9000000000000000000000000.

Unlike the clock length, the certificate for 3^40 visits only about one million hulls notwithstanding a denominator above 10^19. For q=3^20·7^10, the nearest point is not the unique longest *digit* prefix type: the metric compiler uses the true hull, not an entire decimal cylinder. Each row is a uniform exact exclusion for every reduced numerator, not just a sampled orbit or a chosen initial phase.

## Reproducible integer algorithm (Python)

```python
from math import gcd
from fractions import Fraction

def distance(q):
    nodes = [0]; ten = 1; depth = 0; visited = 0
    best = None; witness = None
    while nodes:
        nxt = []; d = 9*ten
        for v in nodes:
            visited += 1
            a = 9*v+6; b = a+1
            L = (q*a+d-1)//d; H = q*b//d
            left = L-1; right = H+1
            while left > 0 and gcd(left,q) != 1: left -= 1
            while right < q and gcd(right,q) != 1: right += 1
            for u,e in ((left,a),(right,b)):
                if 0 < u < q:
                    val = Fraction(abs(u*d-q*e),q*d)
                    if best is None or val < best:
                        best,witness=val,(u,e,d)
            while L <= H and gcd(L,q) != 1: L += 1
            if L <= H:
                if L*d in (q*a,q*b):
                    return Fraction(0), (L,L,q), depth, visited
                nxt.extend((10*v+6,10*v+7))
        if not nxt: return best,witness,depth,visited
        nodes=nxt; ten*=10; depth+=1

for q in (3**5*7**3,3**12*7**8,3**20*7**10,3**40,7**20):
    print(q,distance(q))
```

## Archive dictionary

* [Zeckendorf divisor-shell dyadic twin offsets](gauss-zeckendorf-divisor-shell-dyadic-twin-offsets.md): hereditary marks are pruned before inverting the incidence board. Here the hereditary mark family is precisely the binary prefix tree of occupied closed hulls; an empty node removes all descendants, without losing closest endpoints.
* [Phase-colored Pascal staircase](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md): exact boundaries differ from enclosing boxes. Here replacing a decimal cylinder by its true hull is the analogous exact-boundary gain.
* [Collatz first-hit cylinder entropy transfer](gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md): first-hit membership is a different observable from endpoint coincidence. Distance and first outsider need different certificates.

**Scope.** If a late fractional tail of π had only digits 6 and 7, every proposed reduced approximation u/q would have error at least Δ(q). No construction of sufficiently precise late-π approximations with the required denominator shape has been supplied; this is not a proof of the digit conjecture.
