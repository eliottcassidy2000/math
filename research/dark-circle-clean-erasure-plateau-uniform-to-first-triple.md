# The clean-erasure plateau is uniform until the first triple flip

For integers t≥33 and t+3≤e≤2t−2, the **exact worst clean simultaneous finishing cost** is e(t+1), attained by every erased matching in a sufficiently large admissible order of the high-girth regular bank. This makes [Euler's fixed-distance plateau](https://github.com/eliottcassidy2000/math/blob/b5833edaf837d5f49b67b9d33c95b13cadf283ea/research/dark-circle-clean-erasure-plateau-fixed-below-diagonal.md) uniform across the full strip in which triples cannot appear. It does not cover surviving lies or e≥2t−1.

Let d=t+1, s=e−t, a_v the erased degree. The smaller shore of a plausible flip has original cut ≤t+e and is a forest. For three or more sites its original cut would be at least 3t−1>t+e. The endpoint lower bound e(t+1) and its attainment on erased matchings come from the [balanced bipartition](./dark-circle-clean-erasures-bipartite-plateau.md).

## Singleton-only upper bound, all 3≤s≤e−3

Write the erased forest's proper bipartition as part sizes e−u,e−v, j=u+v. Each endpoint needs t+a_x incidences. Inside a part of size p use a fresh graph of degree min(d,p−1) with at most one missing incidence (the circulant construction). The degree loss up to d on a part of deficit x is L(x)=(e−x)(x−s+2)_+, plus at most one parity incidence. The extra demands above d sum to j. So the cost using external references for all residual deficits is at most
```
ed − j(t−1)/2 + [L(u)+L(v)]/2 +1.
```
For a positive deficit x≤s−2 the loss is zero, leaving x(t−1)≥2. For x>s−2,
```
L(x)−x(t−1)=−x²+(2s−1)x+e(2−s) ≤ 2e−s(t+1),
```
where the integer maximum of the quadratic occurs at s−1,s. Since s(t+1)=s(e−s+1)≥3e−6 for 3≤s≤e−3 and e≥8, the right side is at most −2. Thus j≥1 gives cost ≤ed. At j=0 the perfect matching construction gives exactly ed, handling parity without exterior loss.

## Pair ledgers: margin without a complete read of the cluster

Any feasible pair cuts at least t erased edges, so there are at most 2e−t+2 erased endpoints. A pair can contain a nonendpoint only if adjacent to a site incident to at least t erasures (a disconnected pair would need t+2 erasures). Two such heavily erased sites would require ≥2t−1 erased edges, impossible in this range. The unique heavy site has at most one live neighbor. Thus all varying sites U total m≤2e−t+3. Use a_v=0 for the possible nonendpoint.

The important degree demand is **t+a_v+2**, not t+s+1 independently of v. Indeed a pair {u,v} retains at most a_u+a_v−t lies, whether or not it is adjacent. For this pair versus the singleton u, the required distance at v is therefore at most
```
(a_u−1)+(a_u+a_v−t)+1 ≤ t+a_v+2.
```
Base versus singleton is cheaper. All other comparisons have a difference set of h=2,3,4 sites. The stated degrees give distance at least h(t+2)−h(h−1)≥2t+1.

Bipartition the induced forest on U. Inside each side of size p, use a graph of degree min(t+2,p−1) with at most one missing incidence, then use exterior references for outstanding demands. Each part loses at most p(t+3−p)_+≤(t+3)²/4 of requested baseline degree; the total extra demand above baseline t+2 is 2e. Consequently the number of comparisons is at most
```
m(t+2)/2 + 2e + (t+3)²/4 +1
≤ e(t+1) + 3e − t²/4 + 2t + 25/4
< e(t+1)
```
when e≤2t−2 and t≥33. This yields the exact worst cost without requiring that the cluster be sparse compared with e.

## Archive connections

- [Sun tetrahedron and twin-sandwich dissection](../05-knowledge/results/sun_tetrahedron_twin_sandwich_cube_dissection_20261209.md): keeping both reciprocal profiles distinguishes a true packing from a scalar volume match. Here the two incidences a_u,a_v must stay joint until one is charged against the singleton.
- [Planar Jacobian resonance computation](../04-computation/jc2_resonance_dictionary_leadingform_deathstar_S107.py): keeping exponent pairs in the coefficient dictionary makes the leading-form tests act on named monomials. Our analogous retention is the named erased degree at the changed site, rather than the uniform bound s for the whole pair.
- [The triangle design notes](../07-reflections/everything-is-the-triangle.md): compare the two legs in one fixed frame. Here the exact threshold 3t−1 is the obstruction to allowing genuinely three-site differences from the base; larger differences occur only when comparing two small candidate shores.
