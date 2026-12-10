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
