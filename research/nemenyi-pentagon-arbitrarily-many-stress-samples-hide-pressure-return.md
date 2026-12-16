# A Neményi pentagon can hide pressure return from arbitrarily many full-stress samples

**Exact in the local fixed-net model.** On one regular isothermal net on an annulus, two locally compatible stresses can agree as full tensors at arbitrarily many named sites, with the same nonzero principal directions everywhere, yet their continuation around the same loop has different pressure return. In contrast, full stresses at four **nonconcyclic** sites in this model determine the pressure return. Thus placement, not just the number or kind of observations, matters.

This extends [the prior pressure/slot comparison](https://github.com/eliottcassidy2000/math/blob/66ce5537b8b7b63bf673797113f4af557e49e7fe/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/NEMENYI-COHERENCE.md) using [the local fixed-net equations](https://github.com/eliottcassidy2000/math/blob/66ce5537b8b7b63bf673797113f4af557e49e7fe/05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md) from the Neményi lane. It is a counterexample for sampling a transport, not a failure of [Mac Lane's marked reassociation pentagon](https://github.com/eliottcassidy2000/math/blob/59c1381527ac1a07041fa374b896c88f038ee2f0/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md).

## Construct the two stress germs on one regular net

For any integer k≥0 set n=2k+2, ρ=1/(100n), and
```
Z(z) = (z^(k+1) − iρ z^(−k−1))/(k+1),
Z′(z) = z^k + iρ z^(−k−2).
```
The zeros of Z′ have radius ρ^(1/n)<1. Take an annulus containing the unit circle and lying outside this radius. Its local isothermal net is regular, even though a chart need not be globally injective. Put h=(Z′)^2. Use the two real amplitudes 1 and |z|²; both are positive throughout the annulus. In the fixed-net equations the deviators are h and |z|²h. Choose the constant pressure of the first field to be zero. They have identical deviator on the unit circle, and their principal-axis fields agree everywhere.

The difference amplitude is |z|²−1. So its pressure differential is −2 Re(z h dz). Direct integration uses
```
∫ z h dz = z^n/n + 2 iρ log z + ρ² z^(−n)/n .
```
On the branch 0<θ<2π of the unit circle, with pressure integration constant zero, the difference is
```
p_diff(θ) = −2(1+ρ²) cos(nθ)/n + 4ρθ .
```
At θ=jπ/n, j=0,…,2n, the cosine alternates between +1 and −1; the entire drift is at most 8πρ<2/n. Hence the branch expression has a zero strictly between each pair of adjacent grid angles. Choose one in each of the 2n intervals. At all these sites the two stresses agree as full tensors, not just axes or amplitudes. The chosen sites are nonzero-deviator points. Yet one positive circuit adds 8πρ to the pressure of the second field and zero to the first. No nonzero number of circuits removes the difference. These are local fields with continuation, not two global single-valued stresses; the second deliberately fails that condition.

For five named sites take k=1 (eight available) and join five of them in angular order around the circle with the closing arc taken across the branch seam. With pressure retained, the two routes on that cycle disagree by 8πρ; with stress reads only at the originally chosen chart representatives, the two fields present identical data. If the chart circuit were contractible in the regular domain, the integral of the holomorphic form would vanish. Either way, concatenating paths is associative: reparenthesizing four **fixed** paths does not change the integral. The example tests the extra, invalid step of treating two geometrically different routes as reparenthesizations on the same recorded data.

## What counts as an actual cure

Four sites not all on a generalized circle (a circle or line) suffice when complete tensors are known. Equality of deviators forces the amplitude difference to vanish at the four sites because h≠0. But a nonzero difference A|z|²+Bz+conj(B)conj(z)+C has zero set a generalized circle, a point or the empty set. Hence these four amplitudes determine its coefficients, determine the pressure differential, and any one pressure reading fixes the integration constant. This does not say three full stress sites always fail; the necessary and sufficient criterion for a particular layout is whether its evaluation kernel contains a difference with nonzero period.

For comparison, the archived native tournament pentagon returns a marked slot by a permutation of order four. Unwinding that really can take four circuits. In the stress example a single extra real character, the pressure period, is what the circle samples miss; no finite cover cures its nonzero return. The shared principle is to transport the mark on which the next comparison depends. Neither replacing a sampled scalar by a named coordinate nor checking a polygon on its vertices alone supplies the categorical associator. This is a finite-sampling and descent test, not a reconstruction of the absolute shtuka.
