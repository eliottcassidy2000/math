# A uniform spectral gap for three-site or larger integral defects

The [growing-mass construction](https://github.com/eliottcassidy2000/math/blob/0a67dc732c9acedf8b4b69f73a1fe1db5b1298fd/research/arithmetic-tensor-unbounded-helly-every-integral-mass.md) and [Hadamard's fixed-mass theorem](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-orbit-cap-fixed-mass-unbounded-helly.md) show that the whole half-system of equal caps can be minimally infeasible. The following strengthening concerns the margin on the full bank. For each fixed integer m≥3 there are δ_m>0 and p_m such that, at every prime p≥p_m, every nonnegative integral defect of mass m on at least three sites has a frequency k with
```
|sum_x a_x exp(2πikx/p)| ≤ m−2−δ_m .
```
The gap is uniform over locations and weight patterns. In contrast, a one-outlier has minimum unnormalized modulus sqrt((m−2)^2 + 2(m−1)(1−cos(π/p))), tending to m−2 from above. This yields a uniform separation between those two cases, including mass three, without estimating a selected deficient frequency.

## A circle lemma

For distinct integers b_1<…<b_s, s≥3, and positive integral weights a_j totaling m, the trigonometric polynomial f(t)=Σ a_j e^(ib_j t) has minimum modulus **strictly** below m−2. At t_0=π/(b_s−b_1), remove one copy of the two antipodal extremes. The remaining m−2 atoms lie in the closed semicircle with distinct phases for distinct addresses. If two distinct phases remain, the triangle inequality is strict. Otherwise both extreme weights are exactly one and there is just one internal support address. After factoring e^(ib_1t), the derivative of the extreme pair at t_0 is −i(b_s−b_1). The lone internal term has phase θ in (0,π), and its own derivative contributes zero to the derivative of |f|². The extreme pair contributes −2(m−2)(b_s−b_1)sin θ, strictly negative. A slightly later t gives the strict bound.

## Compactness gives a gap independent of the sites

Otherwise choose unbounded primes p_n with counterexamples whose minima approach m−2 from below or exceed it. Pass to constant support size s and a fixed ordered tuple of weights (there are only finitely many), and translate site 1 to zero. In dimension s−1 write z_n for the remaining distinct residues. On the torus take the uniform measure on the cyclic orbit k z_n/p_n. Its Fourier coefficient at v∈Z^(s−1) is the exact indicator of v·z_n=0 modulo p_n.

A diagonal subsequence makes each of these binary indicators eventually constant. The vectors for which the answer is 1 form a saturated subgroup L: for any nonzero fixed integer h, if hv·z_n=0 eventually then v·z_n=0 eventually since p_n is eventually coprime to h. The orbit measures converge weakly to Haar measure on the connected subtorus L^⊥; this follows from the Fourier coefficients, or by choosing a basis of the free quotient Z^(s−1)/L. The coordinate characters, together with the trivial one, remain distinct on this subtorus: none of their pairwise differences was ever a relation because the original sites are distinct.

Choose an integer functional on the free quotient separating those finitely many characters (avoid their pairwise difference hyperplanes). It specifies a circle inside L^⊥ to which the circle lemma applies with distinct exponents. Hence L^⊥ meets the open region where the modulus is below m−2 by a positive amount. That region has positive Haar mass on L^⊥ and therefore contains orbit points for all sufficiently late primes on the subsequence. This contradicts the counterexamples. The proof is qualitative; it gives no explicit δ_m or cutoff.

This is arithmetic tensor geometry for the full, finite Fourier bank: prime cyclic orbit limits preserve all distinct marked characters in a connected torus. It is not a claim for composite clocks, omitted comparison banks, or the prime-difference wall.
