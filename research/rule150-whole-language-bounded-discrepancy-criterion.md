# Exact bounded-discrepancy test for any Rule 150 spatial-language statistic

[The five-phase compression](https://github.com/eliottcassidy2000/math/blob/0f0e15d798ad4b5da2bf21c65f9d75211f44202e/research/rule150-all-width-spatial-languages-five-phase-compression.md) gives the whole width-k spatial language of any finite seed at time Bq+s as a function of s and five singleton phases A,B₁,C,D,E. Give each language an arbitrary real score, such as the indicator that two named words coexist. For each phase X define F_X as the **sum** of that score over all B choices of s evaluated at high phase X. Denote the actual time score by f(t) and its time mean by ρ.

Then f has bounded discrepancy from its mean on all intervals **if and only if F_E=F_D**. Otherwise the exact logarithmic coefficient on block-aligned prefixes is visible through the alternating digit sum. More precisely, for Q≥0,
```
Σ_(t<BQ) f(t) − BQρ = −(F_E−F_D) Z(Q)/3 + R(Q mod 8)
Z(Q) = Σ_i (−1)^i bit_i(Q),
```
where R is a fixed eight-entry table. Consequently the maximum absolute discrepancy among prefixes ending before B·2^m is |F_E−F_D|m/6+O(1), with the error depending only on the chosen seed, width, and score. For the indicator of a whole language L, F_E−F_D is a signed integer determined simply by its two low-residue counts.

**Proof.** Write g(q)=ν₂(q+1) mod 2, e(q)=1_(q≡1 mod 8), and let c_j(q)=1_(q≡j mod 4). The high-phase block score is exactly
```
F_A c_0(q)+F_C c_2(q)+F_D·1_(q odd)
   +(F_E−F_D)g(q)+(F_(B₁)−F_E)e(q).
```
Indeed the two phases D,E split odd times by g except that a residue 1 mod 8 is assigned to B₁ instead of E. The sums of all periodic terms minus their means give the eight-entry table. By [the exact clock discrepancy](https://github.com/eliottcassidy2000/math/blob/800a138481ce45265cda281ea7036a9f09386e9f/research/gauss-rule150-exact-center-discrepancy.md), the centered g sum is −Z(Q)/3. Among Q<2^m the largest |Z(Q)| is ceil(m/2), attained by choosing just the even digit positions. The bounded remainder cannot cancel logarithmic growth. A partial final block contributes only a bounded error. Interval discrepancy is a difference of two prefix discrepancies.

This refines the mean without assuming independence: a single signed difference of the D and E block scores decides whether the observable sees the valuation drift. Unlike the [exact word birth time](https://github.com/eliottcassidy2000/math/blob/941db85f0b008ee334a4fabaad3629a3303e000a/research/rule150-singleton-first-birth-of-any-spatial-word.md), it is a statistic of all later rows. It does not settle discrepancy for the nonlinear Rule 30 center.