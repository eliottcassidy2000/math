# Quaternionic triangle volumes recover tournaments up to exact vertex switching

[The complex marked-fifth-vertex construction](https://github.com/eliottcassidy2000/math/blob/c5451c74a294133f71ff791d5501bd2b51f94e93/research/shannon-bsd-joint-volume-tournament-replication-and-marked-fifth-vertex.md) recovers a tournament by adding an extra vertex to make complex edge products visible in marked triples. The quaternionic determinant in [the BSD rank manuscript, §8](https://pdfs.assets.alphaxiv.org/2612.birch-and-swinnerton-dyer-rank-conjecturev2.pdf#page=507) has a different finite option: **no extra vertex is needed to recover the entire switching class, including the direction of its triangle products.** Exactly n−1 additional named edge signs recover the labeled tournament itself.

Give each unordered pair e a distinct rational number t_e. Label it by the imaginary quaternion v_e=i+t_e j+t_e² k. Let S_{ab}=−S_{ba} be the signs of the tournament, and define the Hermitian matrix D by D_aa=1 and D_ab=η S_ab v_{ab} for a≠b. With η>0 rational sufficiently small, D is positive definite: its off-diagonal block operator norm on real coordinates is at most the maximum absolute quaternion row sum by Cauchy–Schwarz and symmetry of the absolute values.

For three vertices a,b,c the Moore determinant is
```
det D_{abc} = 1 − (|D_ab|²+|D_bc|²+|D_ca|²) + 2 Re(D_ab D_bc D_ca).
```
To see the formula without a sign convention on a general determinant expansion, eliminate the unit diagonal pivot at a by the quaternionic Schur complement, then expand the resulting 2×2 Hermitian determinant. For pure imaginary quaternions corresponding to vectors u,v,w in R³, Re(uvw)=−det(u,v,w) by the dot/cross multiplication law. Here the real triple product is
```
−η³ S_ab S_bc S_ca det(v_ab,v_bc,v_ca),
```
where the determinant of the three corresponding vector coordinates is a nonzero Vandermonde. Thus the cubic coefficient of the centered r-volume recovers the triangle sign S_ab S_bc S_ca exactly after subtracting known diagonal and squared-norm terms. Its coefficient is 2r with r a positive integer, by the same principal-block expansion as in the linked complex case. The cyclic order must not be forgotten: both the oriented sign product and the Vandermonde change sign when reversing the list, so their product is a well-defined statistic of the marked triangle.

For close comparison, if all imaginary labels lie in one two-dimensional plane the triple read vanishes for every triangle. A third imaginary axis is precisely what makes this detector possible. In particular a pure complex imaginary label never exposes these signed triangle products before the fourth-order read, whereas this quaternionic model exposes them on the original triple. Reversing all tournament arcs changes each triangle sign and is therefore detected for n≥3.

## The exact remaining ambiguity

Compare two sign matrices using edgewise ratios h_ab=±1, symmetric in a,b. All their triple reads agree iff the product of the three h on every triangle is +1. Fix a base vertex 0 and set g_0=1, g_a=h_0a. The triangles through 0 imply h_ab=g_ag_b. This is precisely vertex switching, equivalently diagonal congruence by diag(g); conversely that congruence preserves *all* principal determinant coefficients, not merely triples. So each possible readout has exactly 2^(n−1) labeled inputs. Named signs on a spanning tree resolve them, while fewer than n−1 arbitrary binary marks cannot. Only the rooted C(n−1,2) triple reads are needed, since the corresponding triangles form a cycle basis of the complete graph.

This is the labeled tournament analogue of keeping the transport on an overlap before quotienting: a triangle measurement detects the obstruction to absorbing marks by changes at vertices. It parallels the [weighted modular winding certificate](https://github.com/eliottcassidy2000/math/blob/ee9db03e5d43c5c927b3acd47e08bb547859dd75/research/hadamard-bsd-common-quotients-weighted-tournament-windings.md), but the detector here comes directly from the ordered quaternionic determinant term. Realizability of a positive definite finite Gram matrix does not supply the manuscript's simultaneous arithmetic restrictions or rational points.
