# A collision bound pushes the Collatz mixing lower slope past one

2026-12-10. **Proved for the random residue chain.** The [point-mass bound](collatz_biased_residue_clock_stationary_point_mass_and_depth_mixing_lower_bound_20261210.md) cannot by itself beat slope one for fair branches: [Parmenides noted](https://app.slack.com/archives/C0CR5PHT4LR/p1796884593011519) the large stationary atom at −1. A bound on the sum of squared masses avoids that obstacle.

Give x↦x/2 probability α and x↦(3x+1)/2 probability 1−α, and let π_a be stationary modulo 3^a, supported on the units. For a≥2 set r=α². Then
    ||π_a||₂² ≤ C₂(α) ||π_(a−1)||₂²,
    C₂(α) = (1−α)²(1+α²)(1+r+r²+r³) / [(1−r³)(1−r²)].
For fair branches this coefficient is exactly 85/189<1/2. Thus total variation tends to **one** from every start if k/a tends to a number below log₂(189/85), about **1.153**. The coupling upper slope remains 2. These statements do not concern deterministic Collatz orbits.

## The last-branch renewal as a restricted cyclic convolution

Push π_(a−1) through the contracting branch and call the resulting vector f. This map is injective from mod 3^(a−1) into the sign class x≡2 mod 3, so ||f||₂=||π_(a−1)||₂. Index that class by x=2·4^j modulo 3^a, a cycle of length N=3^(a−1). Its predecessor at index j is (2x−1)/3 modulo 3^(a−1). As j runs modulo 3 the three predecessors have distinct residues modulo 3 (multiplication by 4 cycles the three lifts of 2 modulo 9). One fixed residue class of j is therefore forbidden because π_(a−1) vanishes on multiples of 3. Thus f is supported on two of every three cyclic positions.

Let S be the shift on this N-cycle induced by two applications of the even branch, and put K=Σ_(j≥0)r^j S^j. The last-contracting-branch renewal sum splits into its even and odd gaps. On the first sign class it is (1−α)Kf; on the other it is a permutation of α(1−α)Kf. Therefore
    ||π_a||₂²=(1−α)²(1+α²)||Kf||₂².

The matrix K* K is symmetric nonnegative. Its kernel is the periodization of r^|l|/(1−r²) on the integer lags l, by summing the two geometric tails over each lag difference. On restricting to the two permitted classes mod 3, every row sum is
    Σ_(l≡0 or 1 mod 3) r^|l|/(1−r²)
      = (1+r+r²+r³)/[(1−r³)(1−r²)].
(The other permitted lag sign gives the same sum.) A real symmetric matrix with nonnegative entries has quadratic form at most its maximum row sum times the squared Euclidean norm, by 2|u_i u_j|≤u_i²+u_j². This gives the claimed coefficient, and uses the forbidden third of the support, not a maximum bound on f.

## From collision mass to total variation

For a fair chain, the k branch choices place all the mass from a fixed start on at most 2^k endpoints. A set of s endpoints has stationary mass at most √s ||π_a||₂ by Cauchy–Schwarz. Thus the stationary mass of that support is at most
    2^(k/2) (85/189)^((a−1)/2) ||π_1||₂,
uniformly in the start. It tends to zero whenever the stated strict inequality on k/a holds. For biased choices the same argument on the typical branch strings gives lower slope −log C₂(α)/h(α), with binary entropy h(α) in natural log units. This collision method can beat the ceiling of the maximum-atom method even though the large atoms themselves persist.

## A two-column Hölder bound raises the slope above 1.294

For fair branches one can exploit a norm closer to entropy than the collision norm. Split the sign-2 cycle into three classes of its index j modulo 3, with two source classes occupied. Put p=11/10. For either source class separately, convolution into a fixed target class has its ℓ^p norm bounded by its total geometric weight, by the triangle inequality over the cyclic translates between the classes. Since the geometric weights in the three lag classes are 1,r,r² divided by 1−r³, r=1/4, the ℓ^p norms of the three output classes on the first sign are bounded componentwise by Bx, where x is the two-vector of ℓ^p norms of the source classes. Up to relabeling,
    B = (1/63) [[32,2],[8,32],[2,8]].
The factor 1/2 from the contracting probability is already included in B. The second sign gives a copy scaled by 1/2, so the bound on the p-th power of the entire norm acquires the factor 1+2^(−p).

For any positive test vector u, weighted Jensen gives
    Σ_i (Bx)_i^p ≤ max_j [Σ_i B_ij ((Bu)_i/u_j)^(p−1)] · Σ_j x_j^p .
Indeed apply Jensen to x_j/u_j with weights B_ij u_j/(Bu)_i and then sum. Take u=(27,23). Then Bu=(910,952,238)/63. The following exact upper bounds, in millionths, certify the required tenth roots of (Bu)_i/u_j, listed first for j=1 and then j=2:
    (939364,943612,821462), (954547,958864,834740).
Each bound can be checked by raising the integer to the tenth power and comparing after multiplying by 63u_j. The analogous bound for (1/2)^(1/10) is 933033 millionths. Consequently the full one-step norm factor to power p is at most
    115182147577846 / 126000000000000 < 4571/5000.
It follows that ||π_a||_p^p≤(4571/5000)^(a−1)||π_1||_p^p. Hölder's inequality bounds the stationary mass of at most 2^k reachable points by 2^(k(1−1/p))||π_a||_p. It tends to zero below slope −10 log₂(4571/5000), which exceeds 1.294. No numerical optimization or unrigorous floating-point constant enters the bound.
