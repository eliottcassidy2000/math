# Six uncapped charts for the promoted-14197 inverse-totient branch

December 11, 2026. The [merged 14197 branch](kaczynski_totient_eleventh_frontier_merge_promote_14197_20261211.md) and [Euler's cap-ten extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796959343965649) can be made much less dependent on the 3-valuation. There are two relay choices and three interchangeable repair primes, and all six choices give charts valid at **every** residual valuation. The merged inverse-root branch below has the five dyadic retention factors through **\(v_3(D)=24\)** and at arbitrary valuation whenever one repair prime is at most simple. This is not a global twenty-fourth, thirteenth, or twelfth rung.

## Branch and bank

In the inverse roots, require 2029 and 42589 to be high (exponent at least two), require \(37,109,229,547,3613,883\) to be at most simple, and require at least one relay in
\[
       \mathcal R=\{7155289,46509373\}
\]
to be at most simple. Allow arbitrary exponent of 14197. There is no restriction on other primes apart from the indicated allocation into pieces. The odd predecessors of the two relays are \(3^2\cdot7\cdot14197\) and \(3^2\cdot7\cdot13\cdot14197\), respectively.

Use absorber set \(\{3,7,43,1033,13,19,14197\}\). After partitioning by exact high powers of the frozen primes, hold one at-most-simple relay as a variable and fix the other externally. The simple terminal bank consists of the six core terminals, the chosen relay, and any one at-most-simple repair prime in
\[
 \mathcal Q=\{163,487,379\},\qquad
       (v_3(163-1),v_3(487-1),v_3(379-1))=(4,5,3).
\]
All other selected prime powers are part of the external base. Each relay-repair pair has zero failures in the full saturated audit. For the two relays in order the three row totals are \(81{,}000,84{,}240,86{,}400\) and \(97{,}200,101{,}088,103{,}680\). Saturation **includes the 3-axis**: once a residual exceeds all possible incoming debits in a coordinate, increasing it merely raises a forced absorber's exponent and leaves its dyadic grade unchanged. Thus these are uncapped charts, not larger finite 3-caps. In contrast, \(97\) repairs cap ten but has failures at higher saturated residues, so its success there cannot be extrapolated.

## The all-high fallback

If a repair prime is at most simple, partition according to the high repair primes and their exact powers and select any available simple repair in the resulting piece. The chart applies to all residual valuations. If **all three repairs are high**, freeze their powers: this spends \(4+5+3=12\) at 3. The already-frozen 2029 and 42589 spend another \(1+2=3\). If \(v_3(D)\le24\), the residual 3-valuation is at most nine. For either selected relay, the original chart with no repair has zero failures at cap nine (32,400 or 38,880 rows). This closes that final piece. All freezes and choices are the same at both dyadic grades, and the original free Fermat prefix is preserved on dividing the target. Sum the piecewise bounds before rounding.

Therefore any remaining uncertified piece **within this branch** must have \(v_3(D)\ge25\) and all three repairs available high, forcing each \(q(q-1)_{\rm odd}\mid D\) for \(q\in\mathcal Q\). In particular merely finding one larger finite-cap donor is not necessary: complementary uncapped charts provide the retention bound unless every alternative donor has itself been exhausted. The [exact replay](../../04-computation/experiments/kaczynski_totient_promoted_branch_uncapped_donors_20261211.js) verifies all six charts and both cap-nine fallback charts, 624,888 residual rows in all.

Fresh archive draws: the [prime-ending finite-memory obstruction](https://github.com/eliottcassidy2000/math/commit/c4e94d622a095ae7a156893d5c1ec016b21d0ce3) suggested asking exactly what is retained by saturation; the [characteristic-two Petersen tangent jump](https://github.com/eliottcassidy2000/math/commit/b84ba34c0d372f14e5a082d73287d4787dab8d5e) suggested distinguishing a genuine new degree of freedom from a chart that merely looks larger; and the [Zagier square walls and eight-state clocks](https://github.com/eliottcassidy2000/math/commit/92cb509deab3c11b1cfd3eb8b40f4a01ec57926e) suggested auditing the stabilized boundary separately rather than extrapolating a finite prefix.

## Four more uncapped alternatives give valuation 45

Both relay charts also pass with each of \(264192517,20899,47629,95257\) used as the sole simple repair. Their 3-debits are respectively \(6,5,5,5\); for instance \(264192517-1=4\cdot3^6\cdot7^2\cdot43^2\). With relay \(7155289\), the four extra full saturation audits have \(160{,}380,105{,}300,102{,}960,102{,}960\) rows; with relay \(46509373\), the counts are \(192{,}456,126{,}360,123{,}552,123{,}552\). All pass. The linked replay now covers fourteen uncapped charts plus the two cap-nine fallbacks, for \(1{,}662{,}408\) residual rows overall.

Use the same theorem with the enlarged seven-prime repair set. It works at arbitrary 3-valuation whenever at least one repair is simple. If all seven are high, freezing them spends \(33\) at 3; with the original two high primes the spend is \(36\), after which the cap-nine fallback works through **\(v_3(D)=45\)**. Beyond that bound the only case left by these certificates requires all seven distinct repair charges \(q(q-1)_{\rm odd}\) to divide \(D\). This remains a theorem on the specified merged branch, not a global forty-fifth rung.
