# Sharp nonzero-crease budget on every odd wheel

Unifies [the 3-wheel](https://github.com/eliottcassidy2000/math/commit/a8c7734a2eacaa279c3fd20ec6f5b80e13b23769) and [the 5-wheel](https://github.com/eliottcassidy2000/math/commit/9d906584f740ea1e1f0c646f0bb2adec1fc1cd37). We retain the prior full inverse-fold signed box: up to translation its possible input residues modulo an odd prime p are
```
S = {−d,0,d} + Σ_i {−c_i,c_i}.
```
These are candidate half-gaps; a root translate is locally admissible iff S does not fill F_p, since multiplication by 2 is invertible there.

Let t count the nonzero c_i modulo p. If d≠0 and p≥5, then t≤p−4 for a locally admitted packet. This is sharp, and at equality every nonzero crease must be ±d/2 in F_p. If d≠0 and p=3, no packet is admitted even with zero suffix creases. If d=0, then t≤p−2, sharp; at equality all the nonzero creases must agree up to sign, with arbitrary common nonzero magnitude.

Proof: ignore zero creases and translate each summand individually so it has the form {0,2c_i}. Adding a nonzero shift to a nonempty proper subset and taking the union increases cardinality by at least one: otherwise the set is invariant under a generator of the additive group F_p. The initial set has size three or one. Sharpness follows by adding aligned shifts, expanding the resulting cyclic interval by one on every step until its size is p−1. To check rigidity, equality requires unit growth at every step. For an interval of size m between two and p−2 in a cyclic order of step u, the growth under union with its translate by ku, 1≤k<p, is min(k,p−k,m,p−m), by counting overlap at its two ends. Thus after the initial three-term interval with step d, only shifts ±d can give unit growth. If d=0 the first nonzero shift selects the two-point interval and its step, and all later unit-growth steps must align in the same way. When there is only one step this final condition is vacuous.

In the 5-wheel and d≠0, at most one crease is exceptional and ±d/2=±2d mod 5. The 3-wheel requires d=0 and allows at most one nonzero crease. At a larger prime the inequalities alone are necessary but not sufficient for nonextremal t; the full sumset or its interval structure still matters. This concerns the residue palette only, not absolute minimum span under a joint CRT nor actual prime-provided creases.