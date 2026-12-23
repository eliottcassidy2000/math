# Sharp clique-width improvement for almost orthogonal gluing

Circular pass 44, directory 000206. Source components.tex decomposes a sum of PSD matrices into lifted projection subspaces indexed by subsets, with orthogonality for comparable labels and a bound of 2 on the glued projection. We sharpen that specific local comparison using the incomparability graph, not the real-code asymptotic result.

Let V_i be finite dimensional subspaces in a real or complex Hilbert space, P_i their orthogonal projections, and P the projection onto their sum. Let G connect i,j whenever P_iP_j is nonzero, with clique number w>=2. Put c_ij=||P_iP_j||_op for i!=j, zero diagonal, and Δ=sum_(i!=j)||P_iP_j||_F². Then
```
ρ(C)<=sqrt((1-1/w) Δ),
P <= [1−sqrt((1-1/w)Δ)]^(-1) sum_i P_i
```
whenever the square root is <1; the sharper denominator 1−ρ(C) works when ρ(C)<1. For w=1 all subspaces are orthogonal and constant one is exact.

Proof. Add the external direct sum via Ξ:(v_i)→∑v_i. Its Gram Ξ*Ξ has identity diagonal blocks. The cross contribution is bounded below by -∑ c_ij ||v_i|| ||v_j||, which is at least -ρ(C) ∑ ||v_i||². Hence Ξ*Ξ>= (1−ρ(C))I; injectivity and its common nonzero spectrum with ΞΞ*=∑P_i give the projection inequality.

For the graph bound choose a unit vector x>=0 maximizing x^T C x (a nonnegative Perron eigenvector exists by taking absolute values in Rayleigh's principle). Cauchy-Schwarz on ordered edges gives
```
ρ(C)^2 <= (sum c_ij²) (sum_{ij edge} x_i² x_j²).
```
Let m_i=x_i² sum to one. For nonadjacent vertices u,v the edge quadratic is linear when redistributing m_u+m_v between them; choose the endpoint that does not decrease the quadratic and eliminate a support vertex. Repeat until the support is a clique, size <=w. There the ordered-edge sum is 1−∑m_i²<=1−1/w. This proves the bound, since ||P_iP_j||_op<=||P_iP_j||_F.

**Sharpness for given w and Δ.** Take w unit vectors with Gram I−a(J−I), where a=sqrt(Δ/[w(w−1)]) and a(w−1)<1. Such vectors exist because the Gram is positive definite. Their span projections each have rank one and off-diagonal coherence a. The Gram's least eigenvalue is 1−a(w−1)=1−sqrt((1−1/w)Δ), hence the indicated coefficient is exactly attained. Additional mutually orthogonal subspaces would not affect the obstruction. Sharpness here is for arbitrary families of projections; the particular source lifting has extra algebraic constraints.

**Application to the source decomposition.** Comparable subset labels are orthogonal, so w is at most the largest antichain of the subset poset of q ports, binom(q,floor(q/2)). This uses Sperner's elementary chain-counting inequality: across a random permutation's prefix chain an antichain appears at most once, so the sum of inverse binomial layer sizes is <=1. The source pair budget Δ<=1/4 therefore gives
```
P <= [1−(1/2)sqrt(1−1/w)]^(-1) sum P_i.
```
At q=3, w=3, constant is 1/(1−1/sqrt(6))≈1.6899 instead of 2. At q=4,w=6 it is 1/(1−sqrt(5/24))≈1.8397. Compressing both sides back into the source base space preserves the inequality. This is a graph-geometry improvement to the local lemma, not a rederived global code-length exponent.

Archive: complement-class Gram charges (only actual neighbor support contributes), signed Gram continuation (true positivity versus absolute worst-case bound), commuting gram loops and exact addresses (shared aggregate can hide named structure). Gauss's finite partition positivity and Shannon's restricted sheet rank provide the complementary principle: the incidence pattern of actual overlaps is part of the gluing operator, not just their aggregate norm.
