# Atypical rank-two conference switches with near-maximal score diversity

The [uniform conference switch law](https://github.com/eliottcassidy2000/math/commit/769f5b4efdff879265829451476d25e1773d1218) gives about (1/2)√(n log n) distinct scores typically, with a universal O(n^(2/3)) cap in that ensemble. An atypical switch achieves

    Ω(n^(2/3)/(log n)^(1/3))

distinct scores at every sufficiently large skew conference order n. It is strongly connected and rank two, with the same adjacency spectrum and skew Gram as the other switches. The remaining loss from the universal cap is only (log n)^(1/3).

## Bias construction with a prescribed mean ladder

Let K be any skew sign conference matrix, so KKᵀ=(n−1)I. Set d=floor(c (n²/log n)^(1/3)), with sufficiently small absolute c>0. Choose d distinct row labels r_i and prescribe t_(r_i)=ε_i i, i=1,…,d, with all other t coordinates zero. Here the ε_i are independent fair signs for the purpose of selecting one deterministic target. Put μ=Kᵀt/(n−1). Each μ_j is a sum of independent centered bounded terms, with sum of square coefficients at most (Σ i²)/(n−1)². Hoeffding and a union bound imply

    Pr(max_j |μ_j|>1/2)
       ≤ 2n exp(− (n−1)²/(8 Σ i²)) < 1

for large n if c is small. Fix one target with all |μ_j|≤1/2. Then choose independent switching signs X_j with means μ_j. These signs have both probabilities in [1/4,3/4]. Each Y_i=(KX)_(r_i) has mean ε_i i. The actual switched score at r_i is X_(r_i)Y_i, so it suffices to count distinct absolute values |Y_i|. This avoids having to fix the row's own switching sign while setting the ladder.

## Local collision bound

For two distinct selected rows i,l, either Y_i−Y_l or Y_i+Y_l must vanish if their absolute scores agree. Each of these sums has (n−2)/2 terms with coefficient ±2, by row orthogonality off the two mutual columns, and at most two remaining coefficients of size 1. Split its nonzero terms into two independent groups with Ω(n) size-2 terms apiece. The maximal atom of each group is O(n^(−1/2)), uniformly over the biases in [1/4,3/4]: for its size-2 terms, Fourier inversion and the characteristic-function bound |E exp(iθX)|²≤1−(3/4)sin²θ give the estimate after the common scale change, and adding independent terms cannot increase the maximal atom.

If the total sum is zero, at least one half deviates from its mean by half the absolute total mean. Use Hoeffding on that half, and condition on its value to apply the maximal-atom bound to the other. Each of the two +/- sums therefore has zero probability at most C n^(−1/2) exp(−c₁(i−l)²/n), since |ε_i i±ε_l l|≥|i−l|. Summing over i<l gives O(d) expected collision pairs by the Gaussian sum. There exists a realized switch with O(d) collisions. If its absolute value bins have counts z_a, Cauchy–Schwarz gives at least d²/Σ z_a²=Ω(d) occupied bins. Such a switch cannot have a source or sink, because those conference switches have only two score values, and by the previously proved cut test it must be strong.

The upper O(n^(2/3)) follows from Σ S_i²=n(n−1) and the distinct integral scores costing Ω(d³) in squares. No assertion that the logarithmic loss can be removed, or that the bound covers general nonconference rank-two boards.

## Connections

- [Marked transfer Gram](https://github.com/eliottcassidy2000/each-problem/commit/44bb2c0e0083d9a23ebc74bc603640d52bbd6c71) is insensitive to the Gram here but still has separate named score reads.
- [Principal-minor exposure](https://github.com/eliottcassidy2000/math/commit/8c322c93f32b5a95517a639b1f714417f23ea977) distinguishes projected ties from the realizable signed lift; our lift uses a valid independent bias box.
- [Score-only Hamilton observer](https://github.com/eliottcassidy2000/math/commit/744fa2180553a937c5ce53e10792fd0600d6ec91) uses the squared score total; that total stays fixed here even as the support of the score histogram changes.
