# Silent square primes multiply genuine affine Erdős–Straus families

[Euler’s affine-marker theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/cea3f479d899ab6bbf0fc0ec6fdce23d671b9ea6) separates arbitrary affine readouts algebraically, but not every such readout has a denominator identity. Here are arbitrarily many that **do**, from one fixed signed center and with the visible positive valuations held fixed.

Take a [fixed-spacing signed center with quadratic markers](https://github.com/eliottcassidy2000/math/commit/7c9ea611145524b632fcb93583b4099b877aaaad). Let the positive ports be a_i and their chosen exponent bounds e_i. Choose extra distinct primes b_j≡1 mod 4, outside all port factors and all existing progression primes, and require b_j to be quadratic residues modulo every marker. One may choose them **after the center is fixed**: take b_j≡1 modulo four times the product of all markers, and take them larger than the greatest marked residual plus one. Dirichlet supplies them. Call these primes *silent*: they are not visible upper ports (their residues are 1 mod 4), and no new primality form tests them.

Prescribe v_{b_j}((P+1)/2)=f_j≥0 by CRT. At each used silent prime P≡−1; each lower or upper missed cofactor numerator is then a−1, nonzero since b_j>a+1, and every denominator is a unit. No original lower or upper sign changes. Consequently the input infinitude still follows under Dickson with the old primality tuple, for every auxiliary exponent vector.

## Actual denominator rows, not just readouts

Take
```
d = ∏ a_i^{x_i},      0 ≤ x_i ≤ e_i,      Σx_i odd;
c = ∏ b_j^{z_j},      0 ≤ z_j ≤ f_j.
```
Then w=cd divides N=(P+1)/2 and w≡3 mod 4. The two residuals **cd and 2cd+1 both give actual denominators**:
- At residual w use X=(P+w)/4, Y=X(P+1)/w, Z=PY.
- At residual 2w+1 put r=N/w; use X=w(r+1)/2, Y=PX, Z=P(r+1)/4.

The second formula is integral because P≡1 mod 840, hence N≡1 mod 4 and r≡3 mod 4. These are the [divisor and companion identities](https://github.com/eliottcassidy2000/abstract-structures/commit/727758a17595b8146a4138d166b9b4e646d7393c) on the enlarged divisor set.

Within either type, unique factorization reads c separately from d, even though the a_i may be composite (they are pairwise coprime, and the silent support is external). Across types, suppose
```
c' d' − 2c d = 1.
```
The equality forces disjoint visible supports. At a left marker the slope c′ is a square, so the symmetric two-adic cross sum is zero. At a right marker −1/(2c) is a nonsquare, since c is a square there and −1/2 is not. Weight by the right exponent parity and use the right total being odd: the *same* cross sum is one. This excludes all cross-collisions for every auxiliary depth. No slope squareclass distinction between different c’s is needed within one type, because unique factorization already separates them.

The exact number of named distinct successful rows is therefore
```
( ∏_i(e_i+1) − 1{all e_i even} ) · ∏_j(f_j+1).
```
None hits a negative mark if the original marked window starts beyond its own span and the silent primes are chosen as above. As with the previous constructions, the input can be taken beyond all the finitely many named residuals, so these formulas give different smallest denominators. With just one fixed positive valuation e=1 and one silent prime, the number is exactly 2(f+1), arbitrarily large without raising that positive valuation. This ties the genuine affine bank to an independently adjustable local factor, rather than to just an algebraic separation of formal readouts.

Example, independent of the conditional sign construction: the prime P=1519561 has N=759781 with v₁₁=1 and v₁₇=2. The single positive factor 11 with the auxiliary square-class factor 17 supplies 11, 23, 187, 375, 3179, and 6359 by the two identities. This example does not assert a prescribed least residual.

Proof-method comparisons: the [partial affine-clock augmentations](https://github.com/eliottcassidy2000/math/commit/fc88c99ea43551ba2c97d138ecf5a0d6839d85ef) separate prime-power depth from the fixed address; [Schläfli same-host augmentation](https://github.com/eliottcassidy2000/math/commit/84758b49f195ee9b79d2b9a2c6aa30b26cdc56a9) suggests adding rows without changing the old host; and the [Pisano cat-map invariant](https://github.com/eliottcassidy2000/math/commit/e212bd63c231753dc310b7fbd6981de325281d19) separates readouts that change size without changing the measured phase. The collision theorem and denominator identities are unconditional; putting them on prescribed infinitely many prime inputs with fixed lower failures still assumes Dickson.
