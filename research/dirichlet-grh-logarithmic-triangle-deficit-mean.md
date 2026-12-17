# A dyadic logarithmic mean of the unmarked triangle deficit detects Dirichlet zeros

This answers the [seminar question about averaging](https://app.slack.com/archives/C0CR5PHT4LR/p1797538710789939?thread_ts=1797538427.426909&cid=C0CR5PHT4LR). Let D(t) be the one-board scalar squared prime-count error from the [common-modulus construction](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md), evaluated as D(floor t). Put B(X)=∫_X^(2X) D(t) dt/t. Then

    limsup log(1+B(X))/log X = 2Θ.

Here Θ is the supremum of real parts of nontrivial Dirichlet zeros, including those of ζ. The upper bound is immediate from the pointwise upper bound in the cited construction. The other direction is a Mellin analyticity test, not a lower bound in *every* dyadic interval.

Write b for the limsup exponent on the left. Its finiteness follows from the trivial bound D=X^(2+o(1)). The exact unit-fiber projection in the cited construction, plus Cauchy–Schwarz, gives, for each fixed modulus and unit class and each ε>0,

    ∫_X^(2X) |E_q,a(t)| dt/t = O_(q,ε)(X^(b/2+ε)),

where E_q,a is π(t;q,a)−Li(t)/φ(q). Indeed the lift multiplicity, rounding and excluded primes are all X^o(1); the change from integer to real t adds only O(1). Sum against a fixed character to get the same bound for its unweighted prime discrepancy E_χ (principal main term Li). On dyadic intervals, the sum of integrals of |E_χ(t)| log t t^(-σ−1) converges when σ>b/2, locally uniformly. Integration by parts with an initial compact cutoff in the half-plane σ>1 and then analytic continuation shows that

    P_χ(s) = Σ_p χ(p) log p p^(-s)

minus its principal pole at s=1 continues holomorphically to Re s>b/2. In the integration-by-parts expression the kernel against E is (s log t−1)t^(-s−1), and the principal density integrates to the simple pole. Add the absolutely convergent higher powers in Re s>1/2 to identify −L'/L. Thus every zero with β>1/2 gives b≥2β. This uses separate holomorphy for each fixed character, not phase recovery from the board.

Also b≥1 unconditionally. Otherwise for the trivial character P(s)−1/(s−1) is holomorphic at 1/2. For real s>1/2 near 1/2 the identity −ζ'/ζ(s)=P(s)+P(2s)+Σ_(j≥3)P(js) holds by continuation. The remainder is uniformly bounded near 1/2, whereas P(2s) has a pole, impossible because ζ(1/2)≠0 (e.g. the alternating eta series). This completes the equality.

The same argument applies to each fixed identity-residue signed-count tower when its deficit is |D|(|D|+1)/2 as in the [growing construction](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md): at any β>1/2 the fixed character-average logarithmic derivatives have same-sign residues at common zeros. Consequently the dyadic mean upper bounds O_ε(X^(1+ε)) across every fixed tower are sufficient for Dirichlet GRH, and under GRH are necessary. It is the completed family of bounds, not positivity of the finite readout, that remains open.

## Exact compiler replay

For each n≤42, check every target D≤M(n) with the following reduction. For a fixed n with a full spectrum at n−2, take the largest admissible t with c(t)≤D, where c(t)=t² at odd n and t(t+1) at even n. Verify D−c(t)≤M(n−2); for the exceptional small targets use the two score edits in the [exact compiler](grh-exact-minimum-size-triangle-deficit-compiler.md). Orient the complement rows against the least m+t old vertices, and count the resulting scores preserving each earlier adjacency. The statement holds for any ordering of those vertices. This replay checks the compiler and is independent of prime estimates.
