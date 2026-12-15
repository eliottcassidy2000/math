# Fixed prime-power markings in the partitioned Gilbreath sieve

The [logarithmic two-veto construction](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md) prudently restricted its base modulus to squarefree: the stated Banks–Freiberg–Maynard theorem pre-sieves modulo squarefree W. Here is a proof-level extension to a fixed thickening of that phase, so directly invoking the stated theorem with a nonsquarefree base is unnecessary.

**Claim.** The logarithmic-guard and [many-disjoint-panels](https://github.com/eliottcassidy2000/math/blob/610b3291d6daae8a838e898e18333e20d8e5a948/research/gilbreath_many_logarithmic_actual_composite_exit_panels_20261215.md) conclusions hold for any fixed even Q_0, not necessarily squarefree, with the prescribed reduced class modulo the full Q_0. Parameters r, Q_0 remain fixed. This does not give distribution uniform in the exponents of the fixed prime-power marks, or a result on the wall from 2.

## Keep the squarefree anchor in the distribution theorem

Let F be any fixed positive integer whose prime divisors lie in W, and put V=FW. Use one reduced phase b mod V for all the shifted forms. Retain the original squarefree W as the anchor q_0 in [BFM Theorem 4.2](https://arxiv.org/pdf/1404.5094#page=8); do not use V as that anchor. Its sum ranges over **all** multiples q of q_0 below the cutoff and coprime to the exceptional prime. The moduli q=rV used by the sieve are a subset of those multiples. They are not required to be squarefree. For large X the fixed factors of F avoid the omitted exceptional prime since it tends to infinity when present. The shifts and their smooth differences are unchanged. Also
```
rad(V)=W,      φ(V)/V=φ(W)/W,      V/W=F (fixed).
```

## Where the thickening enters the proof

Use the [source estimates Lemmas 4.4–4.6](https://arxiv.org/pdf/1404.5094#page=11) and the [score computation, pp. 16–17](https://arxiv.org/pdf/1404.5094#page=17), with the summation phase b mod V.

- In Lemma 4.4 the divisor coprimalities are still coprimalities to W and the exceptional prime; V has the same radical. The normalization B=(φ(W)/W)log X is unchanged.
- In Lemma 4.5(i), whenever the divisor classes are compatible, the counting modulus is V times the product of the pairwise coprime divisor lcms, each coprime to V. Counting on a CRT class replaces X/W by X/V and keeps the O(1) error per expansion. Fixed F does not affect the negligible character of the aggregate error.
- In Lemma 4.5(ii), every resulting prime progression is reduced modulo rV; its main term contains 1/φ(V) rather than 1/φ(W), giving exactly the same factor 1/F. In the averaged error estimate use the original q_0=W. Summing over rV is a restriction of that nonnegative error sum; the harmless factor F between X/W and X/V does not affect bounds with an arbitrary power of log X saved. The divisor multiplicity and Cauchy–Schwarz steps are unchanged: r determines rV, and the fixed extra factors add no new possible r.
- In Lemma 4.5(iii) the extra Selberg square is combined with the same one-prime progression estimate. Its divisor lcms are again coprime to V (divisors occurring on the reduced phase automatically avoid its prime divisors). The resulting moduli rV fit the Bombieri–Vinogradov cutoff after leaving fixed power slack: with the paper's support r≤X^(1/2−δ), choose ε small relative to δ and the distribution exponent slightly below 1/2 but above 1/2−δ+2ε. Multiplying by fixed F fits the same slack. Thus its upper main term has the same 1/F factor as the first two sums; its integral estimate is unchanged. Lemma 4.6 itself is the same integral construction.

The positive bracket in the proof of Theorem 4.3(i) is therefore the same, with common leading factor X/V times B^(−k). This gives the required occupied bins on **every fixed reduced thickened phase**. The [direct CRT fourth moment](https://github.com/eliottcassidy2000/math/blob/f84c1c57648a352ebf51154ec37a96d7ba9a0339/research/gilbreath_partitioned_sieve_same_phase_fourth_moment_crt_20261215.md) also works with V in place of W: its local multiplicities are identical, and VR⁴≤X still follows with slack. Hence one gets the same lower count up to constants.

## Apply to actual consecutive primes

Take F=Q_0/rad(Q_0). Select prime offsets in the designated class a_0 modulo the full Q_0 and in their antichain-marking classes, possible in the same fixed proportional offset intervals by the prime number theorem in fixed arithmetic progressions. In addition to the old CRT restrictions, impose x≡0 modulo Q_0 inside the thickened phase. The radical was already forced to zero, and all candidate offsets remain units there. The old CRT still kills each unmarked offset, so the two physical immediate neighbors and their composite reflections are unchanged. In particular a desired fixed dyadic or ternary precision on the core class can be included at this same proof seam. It remains a statement about interior prime panels, not the prime-2 wall.
