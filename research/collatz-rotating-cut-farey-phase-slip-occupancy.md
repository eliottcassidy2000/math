# A marked phase profile for the rotating-cut Collatz bound

This follows [P. Levchenko's rotating-cut manuscript](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex), especially its finite step criterion and Farey determinant deduction. The manuscript reports a lower bound of 1,643,749,725,074 odd terms using [Bařina's published floor](https://link.springer.com/article/10.1007/s11227-025-07337-0); its largest sweep has one complete run and independent sampled chunks, not an independent complete rerun here. The result below uses only its stated step inequality and determinant. It adds an **exact marked occupancy and inverse slip test** for short candidate cycles, not a stronger numerical exclusion or a general Collatz proof.

Let T be the shortcut map on positive integers; e_i is the parity at step i. Suppose the orbit stays in the domain of a certified monotone cut index s, so
```
s_(i+1)+h ≤ s_i+q e_i.
```
Set Delta_i=s_i+q e_i−s_(i+1)−h≥0 (exact integer slack). Choose the Farey partner (P,H) as in the manuscript, with 0<P<q and qH−hP=1. Define the *rotation-order* phase w_i=P s_i mod q. The order is important: it is not the geometric order of the cuts. The exact phase walk is
```
w_(i+1) = w_i + 1 − P Delta_i  (mod q).
```

## Cycle ledger

Suppose a cycle has t shortcut steps and k odd terms. Set v=qk−th=sum Delta_i and u=tH−kP. The manuscript's strict product comparison gives u≥1, so t=qu+Pv. Decompose each step into one positive unit edge w_i→w_i+1, then Delta_i negative arcs of length P, each broken into negative unit edges. For each edge x→x+1 of the positive q-circle let B(x) be the number of negative arcs crossing it, with multiplicity. If N(x) is the number of actual inputs of phase x, then exactly
```
N(x)=u+B(x).
```
To see this, N(x) counts the positive edge uses. The signed current N(x)−B(x) has zero divergence at every vertex of the closed walk, and hence is constant. Its sum is t−Pv=qu. Each counted slip contributes one contiguous P-edge arc. Thus every cycle visits **every cut phase at least u times**, and all excess visits come from v contiguous arcs. For any cyclic phase interval I of length m,
```
u m + v max(0,m+P−q) ≤ sum_(x in I) N(x) ≤ u m + v min(m,P).
```
At v=0 there are exactly u visits per phase and no slack ever. At v=1 there is a single block of P consecutive rotation-order phases with u+1 visits, and all others have u.

For the reported row 2, (q,P)=(2,605,281,674,813, 1,193,652,440,098). The three smallest possible lengths in the Farey cone are q, q+P, q+2P (all before 2q). The first candidate has occupancy exactly one at all phases. The second has occupancy one or two on a single P-arc. The third has the union-with-multiplicity of two P-arcs. These are necessary constraints on the **same** candidate cycle. They do not assert that any of those candidate cycles exists.

## Read the slips back, or reject the profile

Let A(x) count negative P-arcs whose *first crossed positive edge* is x, so the arc uses x,x−1,…,x−P+1. The occupancy determines A:
```
N(x)−N(x+1) = A(x)−A(x+P),       sum_x A(x)=v.
```
Since gcd(P,q)=1, the difference equation determines A up to one constant, which its sum fixes. A nonintegral or negative solution rejects a proposed profile. When Delta_i>1 this recovers the individual arcs, not the grouping of successive arcs into actual orbit steps. This distinction is the difference between a conserved current and a marked affine-trajectory witness.

There is no stronger phase-only obstruction for a nonnegative integral A satisfying the ledger and sum v with u≥1: every such A occurs for an abstract phase walk with Delta_i∈{0,1}. Put A(x) slip edges x→x+1−P in a directed multigraph, and N(x)−A(x) ordinary edges x→x+1. Each slip arc contains its first edge, so N(x)−A(x)≥u≥1. The graph is balanced by the ledger and strongly connected via its ordinary circle, hence an Euler circuit gives the abstract walk. **This is not an integer Collatz realization**: positivity, correct parity, and all affine carries are additional constraints. The upper and lower interval bounds are sharp in the abstract walk model (put every slip at the same phase and orient the resulting arc to attain the desired intersection).

For a nonclosed orbit segment of length n with integer total slack v, subtract the positive boundary arc of length rho=(w_n−w_0) mod q. The same current calculation gives
```
N(x) = floor((n−Pv)/q) + 1_(boundary arc)(x) + B(x).
```
In particular a segment omitting any prescribed phase has n−Pv≤q−1. A proposed long survivor can therefore be rejected by combining an omitted phase with a sufficiently small *same-address* slack budget. This does not bound the slack on every positive orbit.

## Exact checks and cross-session transfer

Checked 8,968 abstract ledgers for q=3,…,39, coprime P in (0,q), 0≤u≤3, 0≤v≤4 and t>0. Assign v unit slips to time indices (j²+7j+u+q) mod t for 0≤j<v, then read the actual phases; every ledger matched the closed-walk formula. This checks signs, wrap and multiplicities, not the repository's trillion-input arithmetic sweep.

* [Prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): separating positive/negative edges and eliminating the vertex divergence gives the same constant-circulation identity, but here each slip is a length-P arc rather than an arbitrary edge circulation.
* [Collatz same-address and exact dyadic rung marks](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) and [rung law](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md): a profile can be reconstructed without recovering how slips are grouped or checking the integer lift. These marks must still meet on one orbit.
* [Ferrers single partial corner](https://github.com/eliottcassidy2000/math/blob/8bf0f8ca6584fd4770a244df77540e4bc8d550f1/research/ferrers-rule90-global-single-partial-fibre.md): an unmarked excess count is replaced by a named boundary object. Here the first Farey excess is a single contiguous arc with exact inverse.
* [BSD named phase quotient](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): aggregate masses agree in examples with different marked joint sectors. The Collatz version retains the phase occupancy vector, not just the tilt t/k.

Next usable certificate: give necessary upper caps on occupancy in a marked phase interval using actual Collatz carries, then compare them with the forced one- or two-arc profiles before scanning another whole denominator. The arc ledger alone cannot rule out long cycles or divergent orbits.
