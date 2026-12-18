# Cubic support suffices for optimal balanced clocks

For even n, the [optimal-leakage balanced clock](riemann-artin-balanced-clock-polynomial-optimal-support.md) has a positive weighted law on **O(n³)** states. The lower bound from weighted small-bias rank remains Ω(n³/log n). The former O(n⁴) upper bound charged the worst correction at *every* individual state and used that same charge for every higher cut. Leave-one-out positivity and a second, named-cut concentration estimate remove that extra factor of n.

Use the previous notation: p(x) is an orthonormal feature vector for the constant and all pair reads on the uniform slice, ||p(x)||²=d=O(n²), E p=e and E p pᵀ=I. Sample N=⌈C n³⌉ iid uniform states and include each complement. All p entries are unchanged under complementation. Let G and a be the empirical second and first moments. With high constant probability, ||G−I||≤1/4 and ||a−e||≤2√(d/N): use [Tropp's matrix Chernoff bound](https://arxiv.org/abs/1004.4389) on p pᵀ (failure exp(−Ω(N/d)) times 2d), and Markov on the squared mean error. Then w=G⁻¹(e−a) has norm O(1/√(Cn)). The empirical weights with factors 1+pᵀw integrate the degree-two bank exactly.

## Positivity at the actual samples

Let G_i,a_i be empirical moments leaving out sample i, and w_i=G_i⁻¹(e−a_i). On the good event above, all G_i have eigenvalues at least 1/2 for large n, since dropping a point changes the covariance by O(d/N). Likewise ||a_i−a||=O(√d/N), so all ||w_i||=O(1/√(Cn)). Define a clipped version of w_i to be zero when those leave-one-out bounds fail, preserving its independence from sample i. [Filmus–Mossel slice hypercontractivity, Lemma 5.2](https://www.cs.toronto.edu/~yuvalf/2slice.pdf#page=23), gives a dimension-free L⁸/L² bound on degree-two functions on the balanced slice (use its harmonic representative of degree at most two). Conditional on the other samples, the probability of |p(x_i)ᵀw_i|>1/4 for the clipped version is O(n⁻⁴). The union bound over O(n³) samples costs o(1) for fixed C. On the good event clipping does nothing. The exact identity
```
G(w−w_i) = [e−p(x_i)(1+p(x_i)ᵀw_i)]/N
```
then gives |p(x_i)ᵀ(w−w_i)|=O(d/N)=O(1/n). Thus every actual sample factor is positive. This does not require the correction to be positive on the unsampled slice.

## Test the named higher-cut residuals, not the size of the correction

Let P be the population projection onto the pair features and R_A=χ_A−Pχ_A be the higher even-cut residual, for 4≤|A|≤n/2. The [explicit named residual formula](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md) gives a uniform absolute bound B on R_A. Orthogonality gives E R_A=0 and E[p R_A]=0. For fixed A define Z_A=||E_sample[p R_A]||. Its expected size is at most B√(d/N). View the norm as a supremum over unit directional reads: the centered functions ⟨v,p⟩R_A have variance ≤B² by isotropy of p, and envelope B√d. [Bousquet's empirical-process concentration](https://www.numdam.org/item/CRMATH_2002__334_6_495_0/) gives, except with probability exp(−t),
```
Z_A ≤ E Z_A + O(sqrt((B² + B√d·E Z_A)t/N) + B√d·t/N).
```
A countable dense direction set gives the same result. At t=2n this is B√(d/N)+o(n⁻¹ᐟ²) for fixed C, simultaneously over all cuts by union bound. Ordinary Hoeffding also gives |E_sample R_A|≤1/(4n) simultaneously for C sufficiently large, since the bounded residual is centered and the union has size at most 2^n.

The repaired mean of χ_A is its original uniform mean, plus E_sample R_A + wᵀE_sample[p R_A]; the component in V is repaired exactly. The final product is O(1/(Cn))+o(1/n). For large C the uniform O(1/n²) and the two errors fit strictly below 1/(n−1). Odd cuts vanish by complementation and the pair cap is attained exactly. Intersection of the good events has positive probability. The law uses at most 2N states.

The argument combines [signed balanced-slice repair](https://github.com/eliottcassidy2000/math/blob/3c0b2ec029d58063fad4f3aeee66a8fa60686cf3/research/weil-balanced-clock-slice-hypercontractive-deletion-guarantee.md), [the exact residual register](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md), and the [mesh reweighting idea](riemann-artin-exact-common-mesh-density-positive-clocks.md). The logarithmic support gap remains open. No arithmetic conclusion is asserted.
