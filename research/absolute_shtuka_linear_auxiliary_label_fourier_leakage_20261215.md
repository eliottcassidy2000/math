# The exact Fourier leakage of a finite auxiliary-label bank

The [released auxiliary-label trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0d3de18e0b9689ff0cb5ba40557c87ec1906ba98/notes/released-auxiliary-label-fresh-support-and-pair-balancing.md) found the four-sample obstruction with three binary readings. The [actual clause M71675.w782170](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-zeros/src/P/M71675.lean#L79) puts joint uniformity of the full input-and-auxiliary tuple next to a separate metric comparison involving an object linked to the auxiliary label. It imposes no vector-space structure on the finite Θ alphabets. The following is an exact diagnostic **when** the input model is a finite linear panel; it neither assigns a field to those alphabets nor proves the metric part of the gate.

Let V=F_q^d, d≥1, be the equiprobable panel for a prime power q. Let A_i be linear readings, with kernels K_i and positive weights w_i. We want a deterministic auxiliary label Z:V→F_q, and price squared discrepancy from uniform at each reading:
    L(Z) = Σ_i w_i E_x Σ_z (P[Z=z | A_i(x)]−1/q)^2 .
For a nonzero dual form a put c(a)=Σ_(i : a|K_i=0) w_i. Then the exact minimum of L over **all** deterministic labels (even unbalanced ones are allowed in the optimization) is
    (1−1/q) min_(a≠0)c(a).
A linear label Z=a(x) at a minimizing form attains it, so a nonlinear label never improves the leakage. In particular separate independence on the original panel holds iff the annihilators K_i^⊥ do not cover V*. The exact minimum number of readings to delete to achieve it is min_(a≠0)# {i:a|K_i=0}, or the same weighted minimum for weighted deletion. This last assertion follows because surviving independence requires some common missed frequency.

## Proof and the finite-support price

Write g_z(x)=1_(Z(x)=z)−1/q. The fiber average for reading i is the orthogonal projection P_i onto functions constant along K_i-cosets. The additive characters indexed by a∈V* via the field trace diagonalize it: P_i preserves a character iff a vanishes on K_i (all field multiples of points in K_i remain in K_i). Parseval therefore gives
    L(Z)=Σ_a c(a) Σ_z |ĝ_z(a)|²,
    Σ_a Σ_z |ĝ_z(a)|²=1−1/q.
At a=0 the coefficient is the sum of all weights, never smaller than the minimum over nonzero a. For Z=a(x) with a≠0, all nonzero Fourier mass lies on the line F_q a, whose c values coincide. Equivalently each reading either determines the label exactly or sees it uniformly.

If the annihilators cover V*, allow arbitrary integer numbers of copies of each original sample, retaining all samples, with an auxiliary of any size m≥2. For each label z let h_z(x)=count_z(x)−total_count(x)/m. Vanishing of all separate discrepancies means P_i h_z=0 for all i, independently of how nonuniform the original fiber sizes have become. Full coverage forces h_z=0 pointwise. Every original sample must therefore be copied at least m times, and one copy per label attains m|V| while retaining all the original uniform marginals. In the q-label case, without coverage the original panel suffices; with coverage a fresh factor q is necessary and sufficient, even with variable local cloning.

Full-tuple independence without fresh support is different: it replaces the union by the *sum* of the annihilators, because the joint reading has kernel ∩K_i. Thus even two readings with zero separate leakage may together exhaust the sample's freedom. No purely separate balance statistic reconstructs that full tuple.

## The first all-order obstruction is a projective pencil

Suppose each K_i is one-dimensional and d≥2. Each K_i^⊥ is a hyperplane. A cover of V* by such hyperplanes needs at least q+1 distinct members: outside the first H₁ there are (q−1)q^(d−1) points, while any other hyperplane covers exactly (q−1)q^(d−2) of them. At equality their outside portions must be pairwise disjoint. Hence every intersection of two of the other hyperplanes lies in H₁; by dimension all share a common codimension-two subspace with H₁. Conversely the q+1 hyperplanes containing such a subspace cover the whole dual. Taking annihilators, at the first obstruction the K_i are exactly the q+1 directions of a single plane. On each coset of that plane their parallel-class fiber partitions give the affine-plane incidence geometry, recovering the three perfect matchings of K₄ at q=2. Thus the q+1 threshold also classifies its minimal-size geometry. The one-dimensional panel is a separate trivial case: the only fiber direction is the whole panel and its dual annihilator is zero.

## Source-facing test

Before reusing one auxiliary mark in multiple calls, ask which dependencies are directed to be independent: each reading, or the actual full tuple. On a genuine linear chart the former is a Fourier coverage calculation, while the latter is ordinary rank of the stacked map. In M71675 the written requirement is the latter. Even a new independent coordinate that clears this part has not supplied w421579, its geometric restrictions, or the comparison inequality in the displayed declaration. More importantly, uniformity of Z is invariant under arbitrary alphabet relabels; a scalar phase cocycle on the marks is not part of this uniformity data. It would have to be extracted from a different, marked composition in the source.

[Replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/replay/auxiliary_fourier_leakage_20261215.js) exhausts all banks of line kernels and all label maps at (q,d)=(2,3),(3,2), verifying 144 exact minimum scores.
