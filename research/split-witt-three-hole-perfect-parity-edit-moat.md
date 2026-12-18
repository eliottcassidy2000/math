# A quadratic edit moat around every perfect parity face

The [two-hole completion theorem](https://github.com/eliottcassidy2000/math/blob/0cb982b858c1261c9ac11a5925ae68a03fb78d74/research/heraclitus-witt-two-hole-only-orthogonal-obstruction.md) leaves the three-hole case open in powers of two above eight. There is a sharp qualitative change from the eight-cube obstruction: any higher-dimensional counterexample must be far from **every** perfect face, not a three-center local deformation.

Let d≥16 be a power of two, N=2^(d−1)/d, and A a distance-four code of size N−t in one parity face, with 0≤t≤3. For any perfect face P of the same parity, either A⊆P, or
```
|P\A| ≥ d(d−1)/8,              |A\P| ≥ d(d−1)/8−t.
```
In particular a three-hole noncompletable 16-face would have to delete at least 27 of its own centers and add at least 30 to reach **any** perfect face; at d=32 the analogous numbers are 121 and 124. This is a lower bound, not a claim that such counterexamples exist or that the distance is attainable.

## Conflict incidences

Write s=|A\P|, r=|P\A|=s+t and q=d/2. Each outsider x∈A\P has all d opposite-parity neighbors covered once by P. Every point y∈P that covers one of them is at distance two from x (x itself is not in P). A distance-two y covers exactly two of those neighbors. Thus x conflicts with exactly q old centers, all absent from A. Record the bipartite conflict graph from outsiders to removed centers and denote its right degrees by k_i. Then Σk_i=sq.

Two distinct outsiders can share conflicts only at mutual distance four, because they are separated by at least four and both must lie distance two from a common center. At distance four their possible common centers are obtained by flipping a two-subset of the four differing coordinates. To belong to P, these two-subsets must be pairwise disjoint, so at most two are possible. If M is the number of distance-four outsider pairs, then
```
Σ binom(k_i,2) ≤ 2M.
```
This bound does not assume P is linear.

## The missing pairs matter

The graph of distance-four pairs among the outsiders has clique size at most d. In fact the sign vectors of any equidistant clique of size b have Gram matrix 8I_b+(d−8)J_b, of rank b. The vectors have only d coordinates. Turán's bound gives 2M≤s²(1−1/d). Cauchy–Schwarz on the right degrees now gives the necessary condition
```
s q²/(s+t) ≤ q+2s(1−1/d)            when s>0.
```
For a stronger integer test use the smallest possible Σ binom(k_i,2) for the given sum (degrees differ by at most one), and the balanced integer Turán bound; these are inexpensive even at very large d.

For the displayed theorem take a=2(1−1/d), K=d(d−1)/8. The condition is f(r)≤0 where f(r)=q²−q−ar−t q²/r+at. It is concave on r>0. If t+1≤r≤K−1, both end values are strictly positive:
```
f(t+1) = q²/(t+1) − q − a > 0,
f(K−1) = a − 1/4 − t (q²/(K−1)−a) > 0.
```
The first is smallest at t=3, d=16. For the second, use a≥15/8 and q²/(K−1)≤64/29 for d≥16. Thus no positive s can fall in that range.

This comparison supplies a search restriction, not a proof that arbitrary three-hole faces complete. It rules out obtaining a counterexample by a bounded patch of a perfect face as d grows, even allowing nonlinear perfect faces or an arbitrary set of edited coordinates. The eight-cube exceptional parents need not obey the higher-dimensional threshold.

## Archive transfers

- [March 45-degree row versus range compression](https://github.com/eliottcassidy2000/math/commit/8ca4adba6fdc2dad65062bbc6e4d0cc36e16fe62): choose the side on which the hidden information has a low-rank representation; here the equidistant sign grammar lives on coordinates.
- [July coprime-core discrepancy audit](https://github.com/eliottcassidy2000/math/commit/99155b43fcba39d2f86dbfcd95676b069f4973cd): distinguish pair coincidences from a scalar packing count before taking moments.
- [November tournament-switch overlap threshold](https://github.com/eliottcassidy2000/math/commit/e5611cc73178d08b2b36c875d840ee0a8a37c7a5): count the shared conflict fiber, not just the separately affected vertices.
