# A simple split-quotient zero can be p-adically flat upstairs

2026-12-10. **Proved.** Builds on the [marked doubling polynomial](wang_hadamard_permanent_orbit_compression_20261210/DOUBLING-COEFFICIENTS.md), the [split orbit certificate](wang_paley_ii_split_torus_four_regular_orbits_20261210.md), and [Parmenides's simple modular zeros](https://app.slack.com/archives/C0CR5PHT4LR/p1796884103146519). Higher split-orbit levels constrain the integer polynomial much more than the first-digit multiplicity alone.

Let F(t)=per(C⊗A+t I⊗K). Assume the split action has odd prime-power order ℓ^e with its two fixed projective axes, acting freely on the remaining projective points. Write F(t)=Σ_j a_j t^j. For j≠2,
    v_ℓ(a_j) ≥ max(0,e−v_ℓ(j−2)).
In particular tF'(t)−2F(t) is identically zero modulo ℓ^e. For any ℓ-adic units s,t with t≡s mod ℓ,
    v_ℓ(F(t)/t² − F(s)/s²) ≥ e + v_ℓ(t−s).
Thus varying the diagonal parameter inside the blind split residue cannot give an earlier nonzero residue: all t≡1 mod ℓ agree with F(1), after this unit normalization, modulo ℓ^(e+1). This does not specify the value of F(1) at those digits or claim actual integer vanishing.

## Proof

Take 1≤k≤e. In the action on weighted permutations, all orbits of size at least ℓ^k contribute zero modulo ℓ^k. The remaining permutations are exactly the ones fixed by the subgroup of order m=ℓ^(e−k+1). Such permutations preserve orbit size. On both singleton axes the contribution is the four-dimensional polynomial 8t². For every free orbit, a marked diagonal entry contributes t^m; the other entries have no mark. This last assertion holds because the Paley conference diagonal is zero, so the marked and unmarked entries are disjoint in the original matrix. Equivalently one can act on fully expanded decorated permutations and demand that the marks be constant on an orbit. Hence
    F(t) ≡ 8t² G_k(t^m) mod ℓ^k
for the matching quotient polynomial G_k. Here the factor 8t² can also be checked directly from the two-axis matrix (its degree-zero and degree-four coefficients are zero, and the degree-two coefficient is 8).

If v_ℓ(j−2)=a<e, choose k=e−a. Then m=ℓ^(a+1) does not divide j−2, giving the desired coefficient divisibility. Multiplication by j−2 yields the logarithmic derivative assertion. Finally, for units t,s congruent modulo ℓ and a nonzero integer b, the difference t^b−s^b has valuation at least v_ℓ(t−s)+v_ℓ(b): for positive b this follows by factoring each prime-to-ℓ power and expanding successive ℓth powers, and for negative b by inversion. Apply this to each term a_j(t^(j−2)−s^(j−2)). The j=2 term cancels, and the coefficient bound supplies e in every other term.

In the two examples q=653 (ℓ=163,e=1) and q=1373 (ℓ=7,e=3), the congruence gives local flatness modulo 163² and 7⁴, respectively. The [alternate nonsplit residues](wang_paley_ii_split_torus_four_regular_orbits_20261210.md#switching-back-to-a-nonsplit-prime-rescues-the-two-blind-split-examples) establish F(1)≠0 at both orders independently.
