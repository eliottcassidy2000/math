# Balanced odd towers separate at the optimal spectral scale

The [two regular-growth limits](https://github.com/eliottcassidy2000/math/commit/33021f77fbff1e342b569b458b847ac17f20a66a) agree in their exact margins but not in their finite spectra. For a tournament write A for the skew sign matrix (A_ij=1 for i→j). From any fixed regular seed, uniform legal pair growth gives ||A||=Θ(√n) almost surely for all sufficiently large sizes. Every circular regular board has ||A||=Θ(n). Consequently, even after arbitrary relabeling, the two nth stages differ on Ω(n²) arcs. This is an order-of-magnitude comparison, not the exact legal apex-flip distance discussed in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797118869713469?thread_ts=1797112163.617919&cid=C0CR5PHT4LR).

## One balanced sign draw

When x→y is the newly inserted pair, the signs from the old vertices to x have one more plus than minus. Generate this uniform vector z on 2k+1 entries by choosing one unmatched coordinate uniformly, giving it a plus, then choosing a uniform pairing of the other coordinates and assigning opposite, independently fair signs within each pair. Exchangeability makes the resulting sign vector uniform on the specified slice.

For deterministic real coefficients c, the centered read ⟨c,z−Ez⟩ has moment-generating function bounded by exp(3t²||c||²/2). Conditional on the unmatched index and pairing, the matched contribution has mgf at most exp(t² Σ_pairs(c_i−c_j)²/2) ≤ exp(t²||c||²), using cosh(u)≤exp(u²/2). The unmatched coefficient minus its mean has range length at most 2||c||; the elementary bounded-variable exponential bound supplies the factor exp(t²||c||²/2). This representation is only for a one-step law, not an assertion that the comparison signs on the finished board are mutually independent.

## Uniform control over real test vectors

Set R=A−EA. For fixed unit real vectors u,v, the random portion in uᵀRv at one stage with new indices a,b is the centered signed read with coefficients

    c_i=u_i(v_a−v_b)−v_i(u_a−u_b),       i old.

Indeed signs to the two new vertices are opposites, and the arc between them is fixed. Choices at different stages can be generated independently (the sample space of k-subsets is the same for every old board in this labeled growth). The squared coefficient norms summed over stages are at most 8: at each stage use (s−t)²≤2s²+2t² and the old restrictions have norm ≤1, then sum (u_a−u_b)²≤2Σ_new u_i², and likewise for v. Thus the mgf of uᵀRv is bounded by exp(12t²) and the absolute tail by 2 exp(−w²/48).

A 1/4-net of the real sphere of size at most 9^n exists by the standard disjoint-ball volume argument. Passing from both vectors to the net costs a factor at most 2 in the matrix norm. With w=20√n the union bound is exponentially summable. Hence almost surely eventually ||R||≤40√n. Besides the deterministic seed and within-pair arcs (norms bounded independently of growth), EA has cross-stage entries of magnitude 1/(2k+1). Their squared Frobenius norm is Σ_k 4/(2k+1)=O(log n), so the mean does not affect the order. For every tournament, ||A||≥||A||_F/√n=√(n−1), proving sharpness in order. The bound also applies at the intermediate even stages by principal compression from the following odd stage.

## The circular obstruction

In a circular regular board of order 2k+1, each vertex beats exactly the next k vertices in circular order. Take two consecutive disjoint blocks S,T each of size q=floor((k+1)/2), the first immediately before the second. All edges go from S to T: the furthest forward index gap is 2q−1≤k. Thus the same sign matrix obeys ||A||≥q, by testing the normalized indicator vectors. The trivial upper bound n proves the linear order.

Under any relabeling, the uniform-growth sign sum on this same rectangle has magnitude at most q·O(√n), whereas the circular sum is q². Each arc reversal can change it by at most 2. Hence the number of flips, even permitting arbitrary single-arc flips, is at least n²/32−O(n^(3/2)) almost surely. Restricting to reversals of triangles through a marked apex would still require at least a third as many moves when both endpoints can be compared by such moves. Neither the precise edit-distance constant nor the optimum legal path is claimed here.
