# Ulam height laws: exact Gaussian equality and a finite marked reduction test

Start with the pinned [CP-108 height laws](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex#L41-L118) and their [chain-translation identity](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex#L121-L177). These are deductions from the stated field axioms; the assertions below do not prove existence of those objects or identify Scholze's geometric descent with invariance of dimensions. The second part is an ordinary integral lattice model for the defect arrow in the diagram, not a reconstruction of that axiom.

## 1. Exactly which independent Gaussian shifts leave the height unchanged?

Keep one spanning system of columns v_i, and CP-108's height J_x(β). Let G be any centered Gaussian column vector with support linear space L. One can realize its smoothing action using the disjoint signed uniform paths in the source: factor the covariance as M M^T, use a fresh binary alphabet for each column of M, and put jump time M_ij/sqrt(log 2) on input i in that block. Within a block these paths use the same chain, and the blocks are mutually disjoint. By iteration of the translation theorem the new height is E J_x(β+G), with Fubini justified by the integrable score tails and the finite Gaussian first moments.

Make a graph on the column names: an edge ij means that two column bases differ by exchanging i and j. Loops/coloops that never participate in an exchange are isolated. Then
```
E J_x(β+G)=J_x(β)  iff  every vector z in L is constant on each exchange component.
```
In particular, if covariance gives positive variance to the difference G_i−G_j along any basis exchange, the added height is **strictly positive for every β**. A common path is not special because of its distribution, but because its supported noise direction is invisible to all basis exchanges.

To prove it, let P be the feasible allocation set in [equation (1)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex#L59-L81). For ν∈P write m_i=ν_i(R). Choosing full lower tails on a subset of column names and empty tails on the rest gives sum_(i∈S) m_i≤rank(v_i:i∈S), and sum m_i is the full rank. Conversely each incidence vector of a column basis is realized by assigning ν_i=μ_i on the basis and 0 elsewhere: the images of the chosen flags are a direct sum for every choice of thresholds, hence the inequalities hold. The usual greedy rank bound (sort a linear functional and telescope by initial sets) now says that every linear functional achieves its extreme mass values at basis incidence vectors. No identification of a simultaneous probability law for the original base flags is needed.

The affine formula of CP-108 shows that the slope limits of J_x(β+t z)/t as t→+∞ and t→−∞ are the maximum and minimum of the basis weight sum Σ_(i∈B)z_i, respectively. The residual score integral is uniformly bounded by the sum of the first absolute moments. If Jensen is an equality, subtract one supporting plane at β. Its nonnegative continuous gap has mean zero and hence vanishes on the full Gaussian support β+L. Both slope limits must coincide in each direction z∈L. Conversely if every basis has the same z-weight, all feasible masses pair equally with z, so the height is affine on that translate and the centered noise adds zero. Basis exchanges connect the graph of bases, so equality of all basis weights is exactly constancy on the stated exchange components.

Smallest example: two parallel nonzero columns with zero base paths. Then J(β)=max(β₁,β₂). At equal shifts the expected gain is sd(G₁−G₂)/sqrt(2π); a common Gaussian has zero gain while any differential Gaussian has positive gain.

## 2. A finite integral comparison that prices every missing relation digit

Let Λ=Z^N, let A_i⊂Λ be saturated sublattices, and name the maps by fixing their inclusions. Write M=⊕A_i, φ:M→Λ for the sum map, K=ker φ, S=im φ, and S^sat=(S⊗Q)∩Λ. For every prime p and h≥1 there is a canonical exact sequence
```
0 → K/p^hK → ker(M/p^hM --φ--> Λ/p^hΛ)
           → (S^sat/S)[p^h] → 0.
```
The last arrow sends a reduced relation represented by u to p^(−h)φ(u) modulo S. It is well-defined because φ(u) lies in p^hΛ and also in the rational span of S. Changing u by p^hM changes that fraction by S. If its class vanishes, subtract p^h times a preimage and obtain a vector in K, which is saturated in M since M/K≅S is free. Conversely a class killed by p^h supplies the required preimage of p^h times a representative. With two inputs, the middle kernel is the intersection of their reduced images (up to the sign on one input). Thus the group on the right is precisely the excess over the reduction of the original intersection. This formulation keeps the relation itself, not only its rank.

If a_1,…,a_q are the local Smith valuations of S in S^sat, the logarithm to base p of the excess size is Σ_j min(h,a_j). Successive differences recover the number of Smith factors at least h, so the full tower recovers all multiplicities. The construction over an unramified Witt ring is Frobenius-equivariant for these base-changed integer inclusions: p is fixed, and every arrow uses the same named integer map. This is an ordinary finite lattice model, not the axioms of an absolute category.

For one height bound across all primes, choose any full-rank independent sublist of the marked columns generating S from the A_i, and let w be their nonzero exterior product. The sublist generates a sublattice of S, so [S^sat:S] divides the content gcd(w_I). Hence, for arbitrary finite precision choices h_p,
```
Σ_p log |(S^sat/S)[p^h_p]| ≤ log [S^sat:S] ≤ log max_I |w_I|.
```
The last upper bound may use any one nonzero minor in place of the maximum, chosen once, not fresh local bases. This is one actual archimedean integer paying all the local depth, rather than an equality of numerical ranks over different primes.

For A=Ze₁ and B=Z(e₁+p^t e₂), t≥1, both are saturated, all their mod-p configurations have the same dimensions and trivial mark on Frobenius after unramified base extension, and their rational intersection is zero. The missing relation has length min(h,t), recovering t; the single marked wedge is p^t and pays t log p exactly. The dimension-one shadow cannot tell these examples apart. By design this demonstrates a local test for the diagram, not a lift of its abstract Gaussian object, a new prime selector, or a geometric shtuka.

Archive routes: [the joint Kummer/Newton height](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) uses a common basis and one minor; [the projective moment erasure ladder](https://github.com/eliottcassidy2000/math/commit/4877587742153e5067f3f1fc180703c489e1c175) keeps the comparison graph until its missing rank has been counted; [the bounded-mark cactus decision](https://github.com/eliottcassidy2000/math/commit/e04c64f9395cc9bb99160656e5a4c2ba7468c3c9) separates actual marked fibers from an interchangeable inventory. Here the right two inventories are exchange components for numerical height and saturation torsion for integral depth.
