# Intrinsic Fourier growth on tournament score fibers: chart averaging

Circular pass 37/223. [Source 208](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth): read intro, filtered-space/Bridgeland mass idea and matrix-idempotent mass theorem. We transfer the source cube inequality to the gauge-invariant metric on score-parity fibers rather than picking one arbitrary coordinate chart. This is derived using the source theorem over F₂, not an independent Bridgeland construction.

Let Z be the cycle space of K_n, B its cut space. Characters of a uniform affine score fiber are represented by a∈F₂^E/B, well-defined up to phase. Define intrinsic character weight k(a)=min wt(a+b), b∈B. Suppose f is a Boolean polynomial in arc bits over F₂ of degree≤d, d≥2, and g=(-1)^f. The source gives noisy Fourier L1 norm≤1 at ρ_d=1/(11d²) in a cube.

**Theorem.** On every fixed score fiber, including arbitrary affine shifts,
```
Σ_[a] (ρ_d n^(−2/(n−1)))^k(a) |ĝ([a])| ≤ 1.
```
Consequently its intrinsic level-k Fourier L1 growth is bounded by (11d² n^(2/(n−1)))^k. The small extra factor tends to one and the whole noisy norm (not only individual levels) is controlled. The source's matrix-idempotent rank-function inequality transfers with the identical factor and same min(EF,1−EF) right side after deleting level zero.

Proof. A spanning tree T gives an affine chart of free non-tree arcs: the tree values are uniquely reconstructed from their boundary condition. Over F₂ this is affine linear, so substitution preserves the degree bound and pointwise idempotence. Every cut character class has a unique representative supported outside T (solve its tree values as a cut of vertex labels). The chart Fourier coefficient has the same absolute value as intrinsic ĝ(a), while its chart degree is the size of that representative. Fix one minimal representative S of each class, |S|=k. If T avoids S, the representative is exactly S, so chart degree=k.

Choose a uniform spanning tree T. Minimality under switching a single vertex shows deg_S(v)≤(n−1)/2 for every vertex. Hence Laplacian L_S has eigenvalues 0≤λ≤2Δ≤n−1 (Gershgorin, or edge quadratic form bounded by twice degree). On the sum-zero space, full complete graph Laplacian equals nI, so the matrix tree theorem gives
```
Pr(T avoids S)=det_(1⊥)(I−L_S/n).
```
The graph complement is in particular connected, also directly because every cut retains at least half its edges by minimality of S. For 0≤t≤1−1/n, convexity gives −ln(1−t)≤[n ln n/(n−1)]t. Summing over eigenvalues (trace L_S=2k) yields Pr(T avoids S)≥n^(−2k/(n−1)).
Apply the source noisy norm bound in each T chart, retain only the terms where T avoids the chosen minimum representative, and then average. All summands are nonnegative. This bounds the desired intrinsic noisy norm by 1, without an exponential factor for all possible gauges or an arbitrary basis choice. Similarly use the source's nonzero-level bound for pointwise idempotent rank functions. This argument is invariant under label permutations; no agreement of local choices of minimum support is required.

A separate elementary improvement for low levels: choose uniform rooted star instead of an arbitrary tree. If its root is outside the endpoints of S, it avoids S, giving Pr≥1−2k/n. Hence for k<n/2 intrinsic level sum ≤ (11d²)^k/(1−2k/n), which is often sharper than the all-level determinant bound. The exact avoidance determinant can be used on each orbit individually.

Archive joins:
- [bipartite-far-carry-universal-vertex-kernel.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bipartite-far-carry-universal-vertex-kernel.md)
- [armstrong-counts-bases-two-to-sixteen-and-cyclotomic-fibers.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-counts-bases-two-to-sixteen-and-cyclotomic-fibers.md)
- [affine-one-row-lift-for-tetrahedral-marks.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-one-row-lift-for-tetrahedral-marks.md)
Moore57 far carry: support constraints of an opposite shore control the remaining kernel; here minimality controls the maximum support degree of each gauge representative. Armstrong count caution: aggregate census is not enough for a structural identity; the spanning-tree determinant retains the exact named support. Tetrahedral primitive affine lifts: a chosen chart must preserve integral/field structure; here affine F₂ coordinates preserve polynomial degree, but no such assertion for naive XOR substitution over other characteristics. This is a concrete gluing-of-charts derivative of the source's mass method, not a reconstruction of absolute shtuka.
