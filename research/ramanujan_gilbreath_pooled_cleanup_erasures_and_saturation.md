# One final pooled batch versus adaptive cleanup, with future erasures

After a supplied terminal alternating-guard transcript, let e be the original lie allowance and s the future marked-erasure allowance. Put m=min(ceil(n/2),e+1), where n is the number of original alternating bands. The surviving bands share a verdict; write k for their number and r_i for their residual lies.

For m≥2 the sharp worst-case **fixed pooled** cleanup cost is
```
e + 1 + max_(2≤k≤m) ceil(k(s−1)/2).
```
It is zero if m≤1. The sharp adaptive counterpart is **e+s** when m≥2, whether the adaptive menu is threshold or pooled interval. In particular the two agree for s=0 or 1, and disagree whenever m≥3 and s≥2. This prices a finish after a supplied verdict, not a guard tree from scratch.

Indeed the [weighted cycle law](https://github.com/eliottcassidy2000/each-problem/commit/ee040347f201718d2a24e3ba120bcac2cb5a69a2) gives exact batch size Σr_i+ceil(k(s+1)/2). Apply the [residual packing bound](https://github.com/eliottcassidy2000/math/commit/949e4cc7db1f196909a10c25f7b51ce012eee9b1), Σr_i+k≤e+1. The required tight profiles for every k are [realized by facing cut replies](https://github.com/eliottcassidy2000/math/commit/b9415a72e3ac1d907420d4959483fc027cc03983). For adaptivity, every nonerased cut between survivors spends at least one unit of remaining total capacity Σ(r_i+1), so e nonerased extra comparisons suffice; the tight two-survivor profile forces e+s. For s≥2, the maximizing k in the fixed expression is m.

Example: on the five-band chart with e≥2, three survivors are possible. Two future erasures give exact worst-case costs e+3 fixed pooled and e+2 adaptive; pooling no longer erases all of the feedback advantage.

## A distinct logical report obstruction invisible to adjacent checks

A different model forbids repeats on the *compressed logical alphabet*: one threshold per gap between surviving bands, plus an exterior dummy, giving a simple report graph on k vertices. This is not the [fresh physical label model](https://github.com/eliottcassidy2000/each-problem/commit/ee040347f201718d2a24e3ba120bcac2cb5a69a2), which may realize many distinct physical reports with the same compressed cut.

For arbitrary residual allowances, some fixed distinct logical bank exists exactly when every pair (i,j) satisfies
```
r_i+r_j+s+1 ≤ ℓ(k−ℓ),  where ℓ=j−i and i<j.
```
A pair changes an interval of ℓ gap bits; the right side counts every available edge across this interval in the complete graph, which proves necessity and sufficiency. For s≥1, it is enough to check cyclic neighboring pairs (including the two extremes), since they imply each r_i≤k−s−2. Then every nonneighbor asks for at most 2k−s−3≤2k−4, the smallest possible nonneighbor capacity. For s=0 there is one additional obstruction: two bands with r_i=r_j=k−2 cannot be cyclically two steps apart. Indeed the maximum demanded distance is 2k−3; only arc lengths 2 or k−2 among nonneighbors fall below that. At k≤3 there is no nonneighbor.

For example, k=5 and residuals (3,0,3,0,0) pass all cyclic neighbor checks at s=0, but bands 1 and 3 demand distance 7 against only six available distinct logical XORs. The tight profile is realizable after a verdict on nine alternating bands at e=10. Thus a physical-gap degree bound or a neighboring-pair sum is insufficient to certify the compressed distinct bank, even with a known verdict.
