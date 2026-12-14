# Erdős #600: long windows of large gaps and a partial-blowup envelope

Let F_b(n) be the maximum number of edges on n vertices when every edge lies in at least one and at most b triangles, and set g_b=F_(2b)−F_b. At b=1 this is the first adjacent-cap gap in [Erdős #600(i)](https://conjectures.io/problems/erdos600-erdos-600-parts-i). We obtain the following two refinements of the [dyadic scale ledger](https://github.com/eliottcassidy2000/math/blob/81c9dcd4f7ec26b394bf906b37d584aaee8adb1f/research/erdos600_dyadic_scale_averaged_gap_20261214.md):

1. For every ε>0 and every fixed b there are arbitrarily large n beginning an interval of **Ω(n/[log n (log log n)^(1+ε)]) consecutive orders** on which every g_b is at least Ω(F_b(n)/[log n (log log n)^(1+ε)]). For b=1 that is n^(2−o(1)) on each such interval.
2. A small gap at one order n controls the normalized F_b envelope over the **entire preceding short interval [ceil(n/2),n]**, not only its left endpoint.

Neither claim shows that an arbitrary sufficiently large order lies in a good window. The argument is not fixed-order deletion surgery, so it does not require an irregular extremizer.

## Large relative gaps persist on a long interval

The dyadic ledger proves Σ_n g_b(n)/(nF_b(n))=∞ for fixed b. Put W(n)=log n (log log n)^(1+ε) at large n. Since Σ_n 1/(nW(n)) is finite, arbitrarily large n have g_b(n)>F_b(n)/W(n).

For n≤N, triangle-supported sampling gives
```
F_b(N) ≤ ((N)_3/(n)_3) F_b(n).
```
To see this, choose a named witness triangle for each edge of an N-extremizer in advance. Choose n vertices uniformly and keep precisely the union of chosen witness triangles fully inside the sample. Each edge counted by its own surviving witness is kept, hence the expected count is at least (n)_3/(N)_3·F_b(N). No new triangles can be created by edge deletion and every kept edge has a witness. Also F_(2b) is nondecreasing by padding with isolated vertices. Thus
```
g_b(n+h) ≥ g_b(n) − [ (n+h)_3/(n)_3 − 1 ]F_b(n).
```
For large n and 0≤h≤n/10 the bracket is at most 8h/n. Choose h≤floor(n/(16W(n))). Then all these consecutive orders have g_b(n+h)≥F_b(n)/(2W(n)). The Ruzsa–Szemerédi lower bound F_1(n)=n^(2−o(1)) gives the first claim. The same reasoning works for any positive envelope w with Σ_n w(n)/n finite: infinitely often a relative gap above w(n) persists for ≫n·min(w(n),1) orders (when that scale tends to infinity).

## A blowup that stops at the exact order

For m≤n≤2m, clone a uniform k=n−m subset of the m vertices of a cap-b extremizer. The clones are independent within each fiber. Every new edge is supported, and it inherits at most twice as many pages because each projected common neighbor has multiplicity at most two. An edge gives on average
```
1 + 2k/m + k(k−1)/(m(m−1))
   = n²/m² − k(m−k)/(m²(m−1))
```
edges, because the two endpoint marks are sampled without replacement. Some subset therefore attains at least that average. For a_b(m)=F_b(m)/m² this gives the explicit envelope
```
g_b(n)/n² ≥
 max_(ceil(n/2)≤m≤n)
   [ a_b(m) − a_b(n) − a_b(m)·k(m−k)/((m−1)n²) ].
```
The correction is at most a_b(m)/(4(m−1)) and vanishes at both endpoints. Thus if an infinite sequence of orders has bounded first gap, each of those orders is within O(1/n) in normalized density of the maximum over *all* the preceding half-window, not just its dyadic predecessor. This is still only a necessary condition on a potential obstruction. A numerical density profile with long plateaus can satisfy it.

The two estimates keep different marked data. The short sample keeps one **named triangle per edge**, giving a local continuity bound. The partial blowup keeps the **two endpoint multiplicities** and their joint without-replacement law, giving a one-sided envelope. Compare the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) and the [regular-host fixed-order clone/delete barrier](https://github.com/eliottcassidy2000/math/blob/1b8f7270194a83174720945651246031e78df339/research/erdos_600_simultaneous_clone_delete_sharp_regular_barrier_20261214.md) for the case where changing the host size is forbidden.
