# Rank of a dyadic mark constrains its residual subfield exactly

After the two irreducible anchors, the last dyadic ambiguity consists of multipliers X∈F=𝔽_(2^g), acting on the last digit of reduced symmetric coordinates by commutators. [The subfield formula](https://github.com/eliottcassidy2000/math/commit/058d3f48ce979586dc2661a5c9ae64990ae55630) counts its image; [the rank-one repair](https://github.com/eliottcassidy2000/math/commit/b941a0c5956025af229fdccc6a8c961f2667a8ab) makes it trivial. The rank of any extra symmetric linked mark gives a precise general rule.

**Theorem.** Let B be a symmetric binary matrix of rank r with 0<r<g, used as the reduction of a third linked anchor. The subfield of multipliers commuting with B is 𝔽_(2^d) for some d dividing gcd(g,r). Every such d occurs for a symmetric B of rank exactly r. In particular every such mark of rank coprime to g is sufficient, not only rank one. If ranks r_1,…,r_k are prescribed for multiple marks, the common residual degree divides gcd(g,r_1,…,r_k). Each anchor can be lifted to a positive-definite integer exponent shift without affecting its reduced rank, by adding a large even scalar matrix.

**Necessity.** If E=𝔽_(2^d) commutes with B, its image is an E-vector space, so d divides its binary dimension r as well as g. Intersections of commuting subfields correspond to gcd of their degrees.

**Construction.** Fix d|g,r and set E=𝔽_(2^d), H=g/d, s=r/d. Choose θ generating F over E and let W=span_E(1,θ,…,θ^(s−1)); here 1≤s<H. The only multipliers preserving W are E. Indeed if zW⊆W, then z∈W by using 1. If z has highest nonzero exponent i≥1, multiply it by θ^(s−i)∈W. The leading term then has degree s<H, so no reduction by the minimal polynomial is possible and the product is outside W. Thus z∈E.

In the fixed trace model for the standard binary dot product, write B_trace(x,y)=Tr_(F/𝔽₂)(μxy). Take an E-basis w_1,…,w_s of W and set
```
B(x)= Σ_j w_j Tr_(F/E)(μ w_j x).
```
The s trace functionals are independent over E by nondegeneracy of the trace pairing, so the image is exactly W and the binary rank is r. The operator is self-adjoint for B_trace: a sum of products of two E-valued linear traces gives its symmetric bilinear form. Multipliers in E commute with B by E-linearity; any other commuting multiplier would stabilize W, which was excluded. This proves existence for every divisor d, without assuming that the restriction of the trace pairing to W is nonsingular.

For fixed extra marks with common residual degree d, a target whose own commuting subfield has degree e has exactly 2^(d−gcd(d,e)) possible top-digit outputs. The upper bound 2^(d−1) is attained with a rank-one target. Thus for a prescribed anchor rank r the largest possible ambiguity across anchors and targets is exactly 2^(gcd(g,r)−1), while the best designed anchor of that same rank can remove the ambiguity entirely. This separates a rank restriction from the arithmetic choice of the marked image. The claim concerns linked local comparison matrices only.
