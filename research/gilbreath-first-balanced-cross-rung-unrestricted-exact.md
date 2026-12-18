# Exact first balanced XOR cross rung, without restricting cross reads

Let A and B be even shores of size s≥4. Query edges of a simple graph on A∪B, requiring every cut odd in each shore to carry at least 2s−1 queries. The unrestricted optimum is **s²−M**, where
```
M=max_{1≤r≤s/2} min(binomial(r,2), s/2−r).
```
The [s-cross construction](https://github.com/eliottcassidy2000/math/blob/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e) attains this. The lower bound below needs only mixed two-site cuts, covers cross-isolates and arbitrarily many crosses, and makes the [fully covered analysis](https://github.com/eliottcassidy2000/math/blob/e8de425104edc21bbec2c6f085d81befee8afc5a/research/gilbreath-covered-first-rung-cycle-rank-square-root-bound.md) unnecessary for the unrestricted value.

## Net degrees and the split at excess one

Write c(v) for cross degree, u(v) for internal omission degree, and d(v)=c(v)−u(v). A mixed pair a,b requires d(a)+d(b)≥1+2·1_(ab queried). If the two shore minima of d sum to at least two, the bank costs at least s², since its cost is s²−s+(Σd)/2. Otherwise the minima i,j sum to one. Swap shores if needed so i≤0 and j≥1.

Let e(v) be d(v) minus its own shore minimum, and E=Σe. The cost is s²−s/2+E/2. Strictly improving the incumbent would require E≤s−2M−2: E is even, since s is even and Σd is even. Let R be maximal with R(R+1)≤s. The incumbent formula gives M≥binomial(R,2) and M≥s/2−R−1, by the R and R+1 choices (if R+1>s/2, the second bound is negative). Therefore an improvement would have E≤2R.

Every cross edge must have endpoint e-values summing to at least two. Select all vertices with e≥2, and select all e=1 vertices on the shore having fewer e=1 vertices (either shore on a tie). This selected set meets every cross edge: it covers both types ≥2 and 1–1. If a,b are its sizes on A and B, then a+b≤E/2≤R. This is the key compression: the two half-cost classes need not both be retained.

## The selected vertices cannot carry the required omissions

Any B vertex achieving j has e=0. Its cross neighbors have e≥2 and are included in the a selected A vertices, so j≤c(v)≤a, since u(v)≥0. Consequently ai+bj≤ab: for b≥a use ai+bj=a+(b−a)j≤a+(b−a)a≤ab; for b<a use ai+bj=b+(a−b)i≤b≤ab.

Across the selected/unselected split, let H count cross edges with both endpoints selected. Because every cross edge has at least one selected endpoint, the selected-minus-unselected cross-degree sum is 2H. The corresponding internal omission-degree difference is at most a(a−1)+b(b−1): internal omissions joining selected and unselected cancel, and those with both endpoints unselected can only decrease it. On subtracting d from c, this gives
```
2H + s − 2(ai+bj) − E + 2Σ_(unselected) e
  ≤ a(a−1)+b(b−1).
```
Hence
```
s ≤ (a+b)(a+b−1)+E ≤ R(R−1)+2R=R(R+1).
```
But R(R+1)≤s, so equality is required throughout, including E=2R. At s=R(R+1) the R-center construction already saves binomial(R,2); strict improvement then requires E≤s−R(R−1)−2=2R−2. Contradiction.

Thus the complete optimum follows from a two-site lower certificate and the established construction that passes all relevant cuts. For s=4,10,18 the exact unrestricted read counts are 16,98,319. This settles the finite XOR read-bank rung, not the leading Gilbreath column for primes.
