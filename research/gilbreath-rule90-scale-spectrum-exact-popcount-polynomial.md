# The Rule 90 scale spectrum has an exact generating polynomial

Fix m≥1, take s uniformly in 0≤s<2^m, and write W(s)=popcount(3s). Then
    Σ_s z^W(s) = [(1+2z)(1+z)^m + (1−z)(1−z+z²)^floor(m/2) C_m(z)]/3,
where C_m(z)=2 for m even and 2−z for m odd. In total variation the law of W is within O((√3/2)^m) of B+E, with B~Binomial(m,1/2) and E independently Bernoulli(2/3).

For positive s in this range, let Q(s) be the exact number of extra individual reads in [the central-mark two-value Gilbreath model](https://github.com/eliottcassidy2000/math/blob/2b795da1fdbdda9be8cbf20445421011294abd53/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md). Then
    E Q(s) ~ (5/3)(3/2)^m.
More generally, for every fixed real r>0,
    E Q(s)^r ~ [(1+2·2^r)/3] [(1+2^r)/2]^m.
The distribution of Q is within O((√3/2)^m) in total variation of 2^(B+E)−2. Thus typical log₂ reads center at m/2 with fluctuations of order √m; the mean is larger because scales with heavier binary support receive exponentially more weight.

## Polynomial proof

The values y=3s are exactly the multiples of 3 in 0≤y<3·2^m. Write y=q·2^m+x with q=0,1,2, 0≤x<2^m. The high prefix contributes weight 0,1,1. Apply the mod-three root filter at 1, ω, ω². At 1 the top factor is 1+2z and the bottom factor (1+z)^m. At both other roots the top factor is 1−z. Bottom positions alternate 2^i=1,−1 mod 3, so each pair contributes (1+ω z)(1+ω² z)=1−z+z². For an odd remaining position the sum of its factors is 2−z. This gives the identity. The sum of absolute coefficients of the error polynomial is O(3^floor(m/2)); after normalization by 2^m this proves the TV claim. The main term normalized by 2^m is exactly the probability generating polynomial of B+E.

## Translate from support size to physical reads

The exact formula is Q=2^W−2−S, with S=0 if s has adjacent ones, and S=2^popcount(s) otherwise. Excluding s=0 costs O(2^(−m)); the exceptional S≠0 scales number F_(m+2)−1, since isolated digits obey the Fibonacci recurrence. Thus the TV claim for Q follows by coupling, since φ<√3. The endpoints are rarely decisive and the dyadic cases are precisely the zero-read positive scales.

For moments put z=2^r>1. The correction polynomial at z grows strictly slower than (1+z)^m because √(1−z+z²)<1+z. It remains to justify that the exceptional corrections and subtraction of 2 do not change this leading moment (TV by itself cannot do that). On isolated-digit scales W=2 popcount(s), so their total z^W is the weighted independent-set count with weight z² per selected digit. It grows as O(λ^m), with λ=(1+√(1+4z²))/2<1+z. On all scales with W larger than a fixed threshold K, (2^W−2)^r/2^(rW) is uniformly close to one as K→∞. Scales W≤K contribute at most 2^m z^K, negligible versus (1+z)^m at fixed K. This proves the asserted moments.

This combines the [guarded computation Pascal support](https://github.com/eliottcassidy2000/abstract-structures/commit/c8db9900b582cac22111a3daa607fd84ae3b2dbc), the [wheel likelihood distinction between typical and size-weighted samples](https://github.com/eliottcassidy2000/math/blob/b8e52910f1eae159bdf3112fbe99152b74e0456c/research/gilbreath-alternating-wheel-exact-testing-error-exponent.md), and the [named-coordinate Sudoku budget](https://github.com/eliottcassidy2000/math/blob/887772c5c2bf4aa0fbec0690facd1b22cc746c71/research/sudoku-tiling-reports-six-ten-twelve-sharp-stack-budgets.md). The probability law is over binary scales, not over prime tapes, and does not extend the two-value proof to arbitrary Gilbreath rows.
