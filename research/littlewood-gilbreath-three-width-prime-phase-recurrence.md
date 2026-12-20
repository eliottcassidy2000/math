# Three dyadic widths force recurrence on every prime rank phase

A [single-width locking bridge](https://github.com/eliottcassidy2000/math/blob/d3b63fbef0d62744e09d33b5fb9dd666959e30e2/research/littlewood-gilbreath-two-rank-phase-locking-shiu-controls.md) shows that [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) alone cannot force the basic potential to change sign on a prescribed phase modulo three at one fixed width. **Three consecutive dyadic widths do suffice, unconditionally for actual consecutive primes.** For every dyadic n≥8, every one of the three stride characters, and every phase a mod 3, at least one of n,2n,4n sees minus signs arbitrarily late at starts i≡a. Plus signs already recur at all three widths on every phase. The statement fixes n and the phase first; it does not say which width wins or how late the next minus is.

Let B_n(i) be the binary exponent of the chosen character, with 0 meaning plus. For the two base characters and their product, the [stride basis](https://github.com/eliottcassidy2000/math/blob/baacfc0ad2ba3d8aaacce58b6c277264c41edc29/research/littlewood-gilbreath-stride-three-weighted-cutoff.md) gives B_n=(1+S)^(n−4) b, S times that expression, or (1+S)^(n−3)b. In every case,
```
B_(2n) = B_n + S^n B_n,
B_(4n) = B_n + S^n B_n + S^(2n) B_n + S^(3n) B_n.
```
These are exact Pascal identities over F₂.

Suppose all three widths are eventually plus on phase a. The width n then makes B_n eventually zero on a, and width 2n makes it eventually zero on a+n. In the width-4n relation on a, both the unshifted and 3n-shifted terms vanish eventually (same phase); the n-shifted term has just been removed. Thus B_n is eventually zero on a+2n. Since n is coprime to three, all phases vanish eventually. For a base character this would make b_(i+n)=b_i late, by comparing B_n at starts four apart. For the product character the same comparison makes b_(i+n)+b_i eventually constant, hence b eventually 2n-periodic. Both are impossible by Shiu's arbitrarily long monochromatic runs in each reduced class modulo 4. Those runs also provide the claimed plus recurrence separately for every phase at every fixed width.

Two widths are not enough for this inference from long runs alone. Apply the locking bridge to B_n on phases a and a+n. Then B_(2n) on a vanishes identically while both signs still have arbitrarily long runs in the input. Finally, a one-width variant of the same identity says that if minus recurs on exactly one phase at n, it recurs on exactly two at 2n: in each phase of the symmetric difference between that singleton and its translate by −n, exactly one summand has arbitrarily late ones. This explains which phase information transfers and which does not.

This is a genuine infinite-prime parity statement for a bank of three scales, not a bound on prime gaps or proof of the integer Gilbreath conjecture.
