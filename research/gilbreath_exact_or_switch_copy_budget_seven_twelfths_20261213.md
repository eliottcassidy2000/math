# Exact one-prime OR bonuses need at least (7/12−o(1))m copies

This strengthens the [singleton-owner tournament obstruction](https://github.com/eliottcassidy2000/math/commit/bdd80459db0021bbb4efcd629114b9c6e34588ca), whose uniform lower bound was asymptotic density 1/2. The setting is the same: exact vacancy count 1+OR on m bits, common admissible union, one varying prime, arbitrary gap sizes. The nonconstant vacancy predicates are a disjoint partition of the nonzero cube. The maximum tied-switch budget C bounds the number of positive and negative literals separately at each coordinate.

**Finite bound.** Put M=m−1. For m≥2,
```
C ≥ (7 M² + 2 M + 8 + 3·1_[m even]) / (12 M + 8).
```
Round up, and take the strongest bound if another finite obstruction is better. In particular liminf C/m≥7/12. No matching upper bound is shown.

## Charge cyclic triples to the same degree that pays for their owner

For every i the cube Q_i containing singleton {i} has positive mask {i}. Record i→j when Q_i fixes j to zero. Each pair has at least one direction by disjointness, and may have both. Choose just one direction for each pair to get a tournament. Let d_i be its indegree, and let t_i count retained outgoing arcs i→j for which the original record contained the reverse arc too. Every t_i contributes one extra negative occurrence to coordinate i. Thus d_i+t_i≤C. Put t=Σt_i.

A pair is not covered by any singleton owner precisely when it had both directions. Every such pair therefore requires a distinct cube whose positive mask is that pair. All cyclic triples in the selected tournament also avoid all singleton owners: each vertex of such a triple has an outgoing arc within it. A pair cube for a retained arc i→j can cover at most d_i cyclic triples, since their third vertex must point to i. Therefore at most Σt_i d_i cyclic triples can be covered by pair cubes.

Any remaining cyclic triple needs a cube with three positive bits, and each such cube covers at most one triple. Even after dropping the 2t positive occurrences already spent on pair cubes, there are at most m(C−1)/3 such cubes: m of the mC positive occurrences went to the singleton owners. Hence if T is the number of cyclic triples,
```
T ≤ Σ t_i d_i + m(C−1)/3
  ≤ C Σ d_i − Σ d_i² + m(C−1)/3.
```
On the other hand the transitive triples are counted once by their sink, so
```
T = choose(m,3) − (Σ d_i² − Σ d_i)/2.
```
Put these together. The square-sum terms do not cancel: half the square sum moves to the lower-bound side. Since Σd_i=mM/2 and
```
Σ d_i² ≥ m M²/4 + (m/4)·1_[m even],
```
substitution and clearing denominators gives the stated bound. When m is even, the extra m/4 comes from the half-integral mean: each integer degree differs from it by at least 1/2.

Thus even allowing doubly excluded pairs (and hence not assuming the original exclusion board was a tournament), their repair capacity is paid at the very vertex where the added mark consumes the negative budget. Counting pair cubes simply by the number of possible third vertices would miss this coupling. This is a restricted OR price theorem, not a statement about arbitrary Boolean vacancy targets or prime realizability.
