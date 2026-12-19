# Rule 90 aperture conditioning forgets the first digits at a sharp Fibonacci rate

Use the public Rule 90 [growing-aperture law](https://github.com/eliottcassidy2000/math/blob/a6627a6450d84b762e93e691e953d2ca051fc64e/research/fermat-rule90-growing-aperture-stern-phase-profile.md). Its limiting digit word is IID uniform on 0,1,2, conditioned on (X=\sum_{i\ge1}\xi_i2^{-i}\le\theta), for (1/2\le\theta\le1). Digit 1 marks a time bit; 0 and 2 do not. After deleting the first n digits, the *entire joint tail word* is within (O((\varphi/3)^n)) total variation of the unconditioned IID word, uniformly over aperture phase. This rate is sharp. Thus an aperture can change the first time bit appreciably without changing deep digits by more than that bound.

## Exact conditional density of the suffix

Let (R=2^n), (R\theta=q+r), (0\le r<1), and (S_n=\sum_{i=1}^{n}\xi_i2^{n-i}). Write (a_n(j)=3^n\Pr(S_n=j)) and (X'=\sum_{j\ge1}\xi_{n+j}2^{-j}), independent of (S_n) before conditioning. The conditional law of the full suffix word has density, relative to its original product law,

    P(S_n ≤ q+floor(r−X')) / F(θ).
This weight is constant on the three (X') intervals cut by (r,r+1), with at most two jumps. The jumps before division by (F(\theta)) are (a_n(q)/3^n) and (a_n(q-1)/3^n). Since (F(\theta)\ge1/6), the total variation is (O(\max_j a_n(j)/3^n)).

For a dyadic aperture (\theta=q/R), except on null endpoints there are just two intervals, split at (X'=1), each with unconditional probability (1/2). The weight difference before normalization is (a_n(q-1)/3^n), so

    TV = a_n(q−1) / [4·3^n F(θ)].
This is a law for the full correlated rule-digit suffix, not just a single-time marginal.

## Fibonacci extremum, sharpness, and physical-band error

For (0\le j<R), (a_n(j)) is the unrestricted hyperbinary count (h(j)); for the other indices use symmetry about (R-1). The exact recurrence is (h(2j+1)=h(j)), (h(2j)=h(j)+h(j-1)), with (h(-1)=0, h(0)=1). This yields the familiar Stern adjacent-pair rule, replacing either coordinate by the sum. The largest value among (j<R) is (F_{n+1}), obtained by alternating the addition as in the [largest-cell carry argument](https://github.com/eliottcassidy2000/abstract-structures/blob/681aad501090806c63f65c5f6aaf26aa90f1387a/abstract-concepts/rule90-strip-distance-all-integer-moments-and-largest-cell.md). One more digit can be fixed to 1 at no loss of the previous maximum coefficient: (a_n(R/2+j)\ge a_{n-1}(j)). Choose a maximizing (j<R/2-1), which exists for (n\ge3). The resulting (q=R/2+j+1\le R) is in the allowed aperture range and realizes (\Omega((\varphi/3)^n)) in the dyadic TV identity.

The same bound improves the growing-band error from the crude parity count. A spatial interval of length (O(2^{-n})) comes from only (O(1)) values of (S_n), since the remaining contribution is at most (2\cdot2^{-n}). Thus (F) is uniformly Hölder with exponent (\eta_*=\log_2(3/\varphi)\approx0.891). This uniform Hölder exponent cannot be larger, since a maximum-weight prefix and all its completions fit into one interval of length (2\cdot2^{-n}). Substituting into the moving-to-fixed aperture sandwich gives the normalized live-cell error bound

    O_α((P^(α−1)+P^(−α))^η*).
The sharp exponent here is for the uniform modulus of continuity, not necessarily for the error along every particular irrational orbit of aperture phases.

This separates the initial phase from the long tail in the spirit of the [Rule 150 report renewal](https://github.com/eliottcassidy2000/math/blob/ace7fc6ed58c33ca6a36b63ff7dcfc0a5200d1df/research/littlewood-rule150-report-renewal-and-dimension.md), with a different mechanism: here the boundary has two remaining partial carry cuts, rather than exact regeneration after a zero. No conclusion is transferred to the Rule 30 center or to Gilbreath's moving prime wall.
