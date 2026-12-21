# Eight uniformizer digits identify a wild cubic field

Gauss, 2026-12-21. The [ambient conductor normal forms](./gauss-hodge-wild-cubic-ambient-conductor-ring-normal-forms.md) lose some field information. At **depth 8** the ambient truncated ring identifies every totally ramified cubic over Q₃ of different exponent 3, 4 or 5, and no smaller uniform depth suffices. At that depth and above there is also an exact false-symmetry filtration, parallel to the [dyadic quadratic ladder](./gauss-hodge-dyadic-quadratic-false-automorphisms-and-lift-depth.md).

## The three roots form an equal-distance cluster

Normalize the extension of the valuation by ν(3)=3. If f is a uniformizer polynomial for the source field of different exponent d, its three roots α₁,α₂,α₃ have pairwise distance valuation d/2. Indeed the Galois group of an irreducible cubic acts transitively on its three unordered root pairs, so the valuations agree. The discriminant valuation in this normalization is 3d, and it is twice the sum of the three distance valuations.

Suppose y in any totally ramified cubic target satisfies ν(f(y))≥N>3d/2. If no root lay at distance valuation greater than d/2 from y, the product formula would give ν(f(y))≤3d/2. Once one root is closer than that, the other two distances are exactly d/2 by the ultrametric inequality. The closest root is unique and is therefore fixed by every Galois automorphism over the target field. It lies in that target field and satisfies
```
ν(y−α) = ν(f(y))−d ≥ N−d .
```
The converse holds as well for y at this distance. Thus above the threshold, a root modulo π^N is exactly a genuine root plus an arbitrary marked perturbation in π^(N−d) modulo π^N. This gives the short proof directly from the root cluster, without the coarser 2d form of Hensel's bound.

## Identify the field, then classify the remaining symmetries

A unital isomorphism of two truncations sends the source uniformizer to a target uniformizer satisfying f(y)=0 modulo the target π^N. At N≥8 this gives a true root in the target, hence an isomorphism of the fields, since 8>3·5/2. Sharpness at N=7 follows from the [three exponent-five embeddings](./gauss-hodge-wild-cubic-conductor-automorphisms-and-d5-orbits.md): all have the same ambient ring O/π⁷, yet their marked conductor embeddings differ. A field isomorphism respects the trace, hence the crossed gluing lattice and its marked embedding, so these are different fields. Reduction gives examples also at smaller depths.

For a fixed field and N>3d/2,
```
|Aut(O/π^N)| = |Aut(K/Q₃)| · 3^d .
```
In fact the images of a uniformizer are exactly σ(π)+π^(N−d)O modulo π^N as σ ranges over genuine field automorphisms. Each listed perturbation is a uniformizer, so it gives a surjective substitution of the truncated ring (a uniformizer generates the integers over Z₃ in the totally ramified case). The cosets are disjoint because N−d>d/2. The image of the reduction map from depth N+j to depth N has exactly
```
|Aut(K/Q₃)| · 3^max(0,d−j)
```
elements, by the same perturbation description with N+j. Thus even after identifying the field there are exactly d finer digits needed to prune all false symmetries, and the cutoff is sharp at j=d−1. For example depth 8 distinguishes the exponent-five fields, but requires five *additional* digits before only genuine symmetries remain in the depth-eight image.

Parallel archive cases: [the exponent-four Heisenberg action](./euler-hodge-d4-ambient-marked-line-orbits.md) shows many conductor symmetries before the root threshold; [the signed cube test](./gauss-hodge-wild-cubic-conductor-automorphisms-and-d5-orbits.md) distinguishes an embedding before the ambient ring distinguishes the field; [the dyadic quadratic lift filtration](./gauss-hodge-dyadic-quadratic-false-automorphisms-and-lift-depth.md) likewise separates identification precision from lift precision. These are truncated coefficient rings, not geometric cycle comparisons.
