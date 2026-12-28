# Total-variation cost of the first nontrivial marked flip orbit

Write k=n−2 for the unmarked sites of an oriented marked tournament arc. Under the identity term of the [marked Burnside histogram](https://github.com/eliottcassidy2000/each-problem/commit/e60c31c75fbc8ecb45345dddeddb1ff5f4911a29), the triangle increment law B_k is the sum of k independent lazy signs with probabilities (1/4,1/2,1/4). For a single core 3-cycle the law C_k instead has k−3 unit terms and one triple-weight term. Let P_k be the actual probability law for uniform oriented marked classes. Then

    TV(P_k,B_k) = (2 φ(1)+o(1)) k² 4^(−k),

where φ is the standard normal density. On the scale r≈x sqrt(k/2), the first signed correction moves mass from |x|<1 to |x|>1 away from the threshold. These statements concern the marked law, not simple quotient adjacency.

## Finite differences

Use z for a unit contrast increment and d=z+z^(-1)−2 for the centered second difference Δ. The unit factor is 1+d/4; the triple factor is (2+z³+z^(−3))/4. Their exact difference after matching total physical size is
    (2+z³+z^(−3))/4 − (1+d/4)³ = (3/2)d + (21/16)d² + (15/64)d³.
Thus C_k−B_k=(3/2)ΔB_(k−3)+O_ℓ¹(k^(-2)). To bound higher differences, split the binomial convolution into two or three nearly equal blocks. For each block ∥ΔB_s∥_1=O(1/s), as follows directly below; take products of these norms.

For |r|≤s, the exact ratio is
    ΔB_s(r)/B_s(r) = [4r²−2(s+1)]/[(s+1)²−r²].
On |r|≤s/2 the scaled absolute ratio is bounded by a constant times 1+r²/s. Uniform integrability follows from the bounded normalized fourth moments, and the remaining tails, including the two exterior support points, have exponentially small ℓ¹ mass. With R~B_s, R/sqrt(s/2) converges to N(0,1). Thus
    s ∥ΔB_s∥_1 → 2 E|Z²−1| = 8 φ(1).
The difference identity then gives TV(C_k,B_k)~6φ(1)/k. It also gives the local sign: on bounded normalized x the first Δ term divided by B_s(r) is (2/s)(x²−1)+O(s^(−2)), with x taken at the actual lattice point. Reapplying the exact ratio and the shifts r±1 bounds Δ²B_s(r)/B_s(r)=O(s^(−2)) and Δ³B_s(r)/B_s(r)=O(s^(−2)) there. For example, the ratio of neighboring masses is 1+O(s^(-1/2)), while the first and second discrete differences of the displayed rational function are O(s^(-3/2)) and O(s^(-2)), respectively. This proves the stated sign away from |x|=1.

## Actual orbit mixing

The Burnside mixture puts mass a/(1+a+O(k⁶16^(−k))) on the single 3-cycle type, with a=2 binom(k,3)4^(−k); all other nonidentity types have mass O(k⁶16^(−k)), by the linked histogram proof. The error is negligible in total variation compared with a/k. Consequently the coefficient is a times 6φ(1)/k, giving the stated 2φ(1). On compact x-ranges the later Burnside terms are even smaller than the individual leading probability corrections, so they cannot change that local sign away from the boundary. Folding twins without deleting them adds a separate zero atom at larger exponential scale; it is not the correction measured here.
