# Unconditional real tightness reduces the determinant coefficient to a strip problem

For N distinct primitive integral projective directions F, write
```
E_N(F) = (2/N²) Σ_{unordered {u,v}} log|det(u,v)| − log N .
```
Let e_N be its unrestricted minimum. Let c_disk=log(π/6)−1, and let c_J be the limiting minimum for a frame occupying the first J positive integer rows in a single integral unimodular chart. The [fixed-strip formula](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md) expresses c_J as an explicit compact J-mass minimization.

Then the unrestricted coefficient **has a limit**, with
```
lim e_N = min(c_disk, inf_{J≥1} c_J).
```
In particular, if a sequence beats the disk by a fixed margin, a bounded-height strip in integral charts realizes the same improvement up to an arbitrarily small loss after discarding a small fraction of directions. No maximum pair determinant hypothesis is required. This does not establish that every c_J is at least c_disk.

## 1. A global small-determinant bound, with no chart hypothesis

Charge each pair with 1≤|det(u,v)|≤D to its longer endpoint u in the ordinary Euclidean norm, breaking equal-length ties arbitrarily. For each fixed signed determinant d, integral solutions v of det(u,v)=d, if present, lie on one affine progression with step u, because u is primitive. The disk |v|≤|u| spans at most two step lengths on that line, and so contains at most three possible representatives. Thus at most 6N floor(D) unordered pairs have 0<|det|≤D.

Write L_uv=log(|det(u,v)|/N) for ordered distinct pairs; this normalized sum differs from E_N by (log N)/N. The bound gives
```
N^(-2) #{(u,v): L_uv < −t} ≤ 12 exp(−t),       t≥0.
```
It follows that the total normalized negative cost is uniformly bounded and its tail above depth T is at most 12 exp(−T). More generally, the negative cost on pairs touching any set of εN points is O(ε log(e/ε)), uniformly in the geometry: integrate min(2ε,12 exp(−t)). This bound applies to core–outlier and outlier–outlier pairs together.

## 2. Pick one basis that makes all high-mass cuts tight

On any sequence with E_N bounded above, the average over vertices of N^(-1) Σ_{v≠u} max(L_uv,0) is bounded by a fixed constant. At least half the vertices therefore have that individual average bounded by another fixed constant B. Within this good set choose two vertices with D=|det(u,v)|≥cN, for an absolute c>0: the global count in section 1 rules out all good pairs being smaller if c is small enough. We can at the same time take D≤C N for a fixed C, because each good row has at most N B/log C neighbors with determinant >C N. For example first choose a sufficiently small c and a sufficiently large C to make both forbidden pair counts smaller than half the number of good pairs.

Choose signs so det(u,v)=D and apply the real determinant-one map A_N=√D·[u v]^(-1), then scale by √N. The coordinates of a point in this chart are
```
(det(w,v), det(u,w)) / √(DN).
```
By Markov's inequality on those two good endpoint rows, for every ε>0 all but εN points lie in a fixed box in this *same sequence of charts*. This proves real tightness even for configurations with some superlinear determinants.

## 3. There are just two lattice regimes in the tight charts

The normalized lattice Λ_N=A_N ℤ²/√N has covolume 1/N. Rotate so a shortest lattice vector lies horizontally. Its length λ_N and the vertical spacing h_N of adjacent lattice rows satisfy λ_N h_N=1/N. The shortest vector is primitive, so it extends to a basis; reduce the other generator's horizontal coordinate into [−λ_N/2,λ_N/2]. By shortestness h_N≥(√3/2)λ_N. Tightness gives h_N bounded above, because any fixed disk containing two projectively distinct points must meet a noncentral row. Pass to a subsequence with h_N→h≥0.

- **Fine regime, h=0.** Both reduced basis vectors tend to zero. Choose one upper half-plane sign per direction; the horizontal row has at most one direction. On each fixed area test window the available primitive points have limiting *upper* density ρ=1/ζ(2) after division by N. Indeed first sieve out any fixed finite set of primes; every fixed multiple-d sublattice has fundamental cell diameter o(1) and covolume d²/N. Exact finite inclusion-exclusion gives the density bound ∏(1−p^(-2)); take as many fixed primes as desired. Tightness gives a probability weak limit with density at most ρ in the half-plane. On a fixed disk with boundary of zero limit mass, let c be its limiting mass. Normalize its restricted measure to probability and dilate coordinates by c^(-1/2), restoring density cap ρ. The [bounded continuum optimum](https://github.com/eliottcassidy2000/math/blob/b376294ab464faff98a6c11f0321ce984466840a/research/absolute-shtuka-projective-continuum-disk-optimality.md) bounds the unrenormalized core energy below by c²(c_disk+log c). To pass from point sums to core energy, use the clipped logarithm and the uniform small-determinant bound of section 1 (the diagonal has weight O(1/N) at fixed clipping). Positive log is bounded on the fixed disk. The omitted pairs cost at worst O((1−c) log(e/(1−c))). Let the disk grow to get liminf ≥c_disk.
- **Strip regime, h>0.** For every ε>0 tightness leaves at least (1−ε)N directions within the first J lattice rows for a fixed J, after orienting to positive rows and dropping the at-most-one horizontal direction. The reduced lattice basis is the image of an integral unimodular chart, so the finite-width theorem applies to this actual subframe, irrespective of horizontal spread. If its size is n and n/N→c, its normalized core energy is at least c²(c_J+log c)+o(1). The omitted pairs again cost only O((1−c) log(e/(1−c))). Let ε go to zero, using c_J≥inf_H c_H and the uniform lower bound from section 1. This gives liminf ≥inf_H c_H.

Apply this to a subsequence of exact minimizers approaching the overall liminf. They exist since each determinant product is a positive integer, and the [half-disk construction](https://github.com/eliottcassidy2000/math/blob/fe2bbe5b57ce86bcb23b9251b133987e14af3806/research/absolute-shtuka-projective-primitive-disk-second-order-upper.md) bounds e_N above. The lower bound from the two regimes and the upper constructions (disk and each fixed strip) prove the asserted limit.

This resolves the real compactness step, but reduces the unresolved numerical coefficient to an explicit family of strip variational inequalities. It is a determinant-product result for rank-two primitive integral frames, not a reconstruction of an absolute shtuka.
