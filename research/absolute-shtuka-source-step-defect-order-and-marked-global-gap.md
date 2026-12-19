# Source step defects: a local optimum need not use one global marked order

## What is actually read in Lean

In the pinned [M32461](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M32461.lean), the measured arithmetic carrier v746865 carries prime-local maps. Its field w626813 takes a **named ordered list** of matrix columns and a chain S whose successive steps join in those columns. It bounds the sum over primes of log ℓ times the sum of the local comparison defects of those steps by a quantity depending on the marked matrix and weight vector. This is stronger than saying that each single reduction has the same size. The separate field w738573 bounds the defect of commuting a single reduction with a matrix image. [M66326](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M66326.lean) carries the measured arithmetic object inside w568843, the package used by M26845. The model below tests the ordered-list dependence; it does not identify the source's geometric local metric with a literal finite lattice index.

## Saturated ordinary-lattice diagnostic

Take a lattice L=Z^r, a named spanning list v_i, and an order τ. Let S_j=L∩span_Q(v_(τ(1)),...,v_(τ(j))). At p compare S_(j+1)⊗Z_p to (S_j+Z v_(τ(j+1)))⊗Z_p by their index length. When the column does not raise rank, its defect is zero. Keep only the rank-increasing columns, obtaining a marked rational basis B_τ. Then
```
Σ_j local defect at p = v_p(|det B_τ|).
Σ_p log(p) Σ_j local defect at p = log |det B_τ|.
```
For each increasing step S_j is saturated in S_(j+1); choose a coordinate lift of the rank-one quotient and look at the selected column's coordinate there. The local index is the valuation of that number. The product of these coordinates is the determinant by triangularity. Conversely every named rational basis can appear as the increasing subsequence by listing it first, so optimizing ordered costs is equivalent to optimizing over **actual original bases**. Replacing columns by arbitrary integral combinations changes the problem.

The gap between local orders and one global order can be arbitrarily large even in rank two. For distinct primes p,q, use the three named columns p e₁, q e₂, e₁+e₂. The basis determinants are pq, p, q, so at every prime some order has zero defect. But every single order incurs at least log min(p,q). The span of all three columns is already the full lattice: the gcd of its maximal minors is one. Thus computing the Smith form of the unlabelled total span loses the gap entirely. The smallest instance has p=2 and q=3, with global excess log 2.

More generally, the prime-by-prime minimum recovers the determinant ideal of the **sum of all eligible columns**, since its valuation is the minimum valuation of the maximal minors. A global marked order attains every minimum simultaneously iff one original basis realizes the gcd of all maximal minors up to sign. This is an exact criterion; the three-column example shows why the unit ideal alone is not enough. The distinction is compatible with the [global loose-quota CRT result](./absolute-shtuka-global-loose-label-primewise-optimum-patching.md), which allows changing columns within each eligible module and therefore has more freedom.

This is a falsification test for replacing the source's ordered weight/height interface by freely optimized local determinant data. It is not a counterexample to the Lean axiom and does not prove the source's actual height inequality.
