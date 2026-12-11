# Almost every late symplectic digit is visible among short vectors

Use the seminar's horizontal critical-depth model. Let S be Haar symmetric over Z_p in horizontal rank two and let Γ=(S⁻¹Z_p²)∩Z[1/p]², a finite-index superlattice of Z² almost surely. Set Γ_a=Γ∩p^(−a)Z². Euler's lattice formula gives the distribution of Γ, and the [exact truncation law](https://github.com/eliottcassidy2000/math/blob/3d2fcd298c4e68e239110a144fe9f3fa8a068977/05-knowledge/results/riemann_critical_haar_symmetric_exact_truncation_and_det_tail_20261211.md) gives P(Γ≠Γ_a)=p^(−a−1). These are not yet the law of the *short vector configuration* at a given real radius.

For 0<t<1, write C_t(L) for the set of actual marked vectors of L of Euclidean length at most t. Then, uniformly in p,a,t,

    p^(−a−1)(1−O(t^(−2)p^(−a)))
    ≤ TV( Law(C_t(Γ)), Law(C_t(Γ_a)) )
    ≤ p^(−a−1).

In particular the total variation is asymptotic to the full lattice truncation probability whenever t·p^(a/2)→∞, even though only vectors in a shrinking ball may be retained. For t≥1/√2 the equality with p^(−a−1) is exact at every depth. The law of the **entire marked set** is essential; this does not give the same bound for the indicator of a short vector or for the shortest length alone.

**From visible geometry to exact total variation.** In the natural coupling C_t(Γ_a)=C_t(Γ)∩p^(−a)Z². Thus the upper bound from the coupling is attained exactly by the observable event that the set contains a vector outside the grid: that event has zero probability in the truncated law and its probability is exactly the coupling disagreement. If Γ≠Γ_a and the covering radius of Γ_a is ≤t, pick any coset of Γ_a in Γ other than Γ_a itself and bring a representative within t of the origin. It remains outside the grid. Since Γ_a contains Z² its covering radius is at most 1/√2, giving the exact range.

**Conditional radius bound.** Conditional on Γ≠Γ_a, the truncated lattice contains an element of order p^a modulo Z². Its local distribution remains invariant under GL₂(Z_p), by congruence invariance of S. One may therefore choose uniformly a cyclic order-p^a subgroup inside Γ_a/Z² and obtain a uniformly distributed such subgroup of p^(−a)Z²/Z². For a nonzero integer z, let v be the minimum of the p-valuations of its two coordinates. For z to lie in the usual real dual N_a=Γ_a* it must annihilate that chosen subgroup. A uniform primitive vector mod p^a generates a uniform subgroup, and the condition z·v'=0 mod p^a has probability at most (1−p^(−2))⁻¹p^(v−a), by counting solutions before conditioning on primitivity. The bound also holds trivially when v≥a. At a=0 one may simply use the trivial upper bound.

Let L=λ₁(N_a). A shortest basis vector is primitive and extends to a basis; adjust the second vector's projection to have magnitude at most L/2. Its perpendicular height is at least √3 L/2 by shortestness. Both dual basis vectors then have length at most 2/(√3 L), so Γ_a has covering radius ≤2/(√3 L). Consequently failure of the desired radius condition requires a nonzero dual vector of length at most R=2/(√3 t). Union-bound using the previous membership estimate:

    Σ_(0<||z||≤R) p^v
       ≤ Σ_(j≥0) p^j · #{0≠z : p^j divides z, ||z||≤R}
       ≪ R² Σ_(j≥0) p^(−j) ≪ R².

This conditional bound is O(t⁻²p⁻ᵃ), uniform over the omitted deeper digits. Multiplying by the exact late probability proves the result. It uses an actual translated Euclidean covering argument rather than a spectral similarity between the two lattices.

A quick ramification check: at depth a+1 the presence of any primitive kernel vector modulo p^(a+1) is already sufficient for the t≥1/√2 witness. Reduce both its coordinates to centered residues and divide by p^(a+1). The change by integer vectors preserves membership.

Replay: `03-artifacts/scripts/hadamard_conditioned_short_configuration_tv_replay_20261211.js` checks 191,629 finite symmetric matrices for the exact late tail, including direct shallow vector-visibility checks.

## The resolution scale is sharp, off its transition window

For each fixed p, almost none of the late digits are visible when t·p^(a/2)→0, while the theorem above shows almost all are visible when t·p^(a/2)→∞. Thus exponent a/2 is a genuine threshold for the whole short configuration.

In detail, condition on late truncation and let (j,b) be the two exponents of Γ, in increasing order. From successive divisions by p of the entire 2×2 matrix, followed by a rank-one reduction, one obtains for j≤a and B≥0

    P(j=j₀, b≥a+1+B | b>a) = (1−p⁻²)p^(−2j₀) p^(−B).

Indeed j₀ all-zero reductions have probability p^(−3j₀), the next rank-one reduction has probability p⁻¹−p⁻³, and the remaining scalar Schur complement has conditional valuation tail p^(-(m−1)) for m≥1. Divide by the exact late probability p^(−a−1). The total exceptional probability j>a is p^(−2(a+1)). On j≤a, the overshoot b−a−1 is geometric and independent of j (within that range).

For fixed exponents j≤a<b, a primitive numerator v modulo p^c at any depth a<c≤b belongs to Γ with probability at most p^(j−c): by GL₂ invariance it has the ratio of the number p^(j+c)(1−p⁻¹) of order-p^c elements in the profile (j,c) to the p^(2c)(1−p⁻²) primitive vectors. There are O(t²p^(2c)) nonzero numerator vectors in the real ball of radius tp^c, using zero if tp^c<1. Sum over c to bound the visibility probability for fixed j,b by min(1,Ct²p^(j+b)), with an absolute C. For Z=t²p^(a+1), averaging the geometric overshoot gives

    P(visible | late) ≪ Z(1+log⁺(1/Z)) + p^(−2(a+1)).

To see the average, for z>0 sum p^(−B)min(1,z p^B) at B below and above log_p(1/z), and then average p^j against the geometric p^(−2j) law. This upper bound tends to zero below the stated scale. Computing the nontrivial crossover at t comparable to p^(−a/2) would require the real shape and the new coset together, rather than just the largest exponent.
