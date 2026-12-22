# The critical carry length is Θ(r³) over the integers

The [real-tail cubic construction](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md) supplies a real tail of length at most 1500r³+25r+2 while keeping the prefix integral. One can round the *quotient by the vanishing polynomial*, rather than rounding the carries and repairing each mark separately. This upgrades the real construction to a critical integer collision with the same length for every r≥2. The one-mark case has an [explicit shorter certificate](https://github.com/eliottcassidy2000/math/blob/6e248fb25d4ca64690644a9bff11a8497c0a529a/research/principia-one-hasse-mark-shortest-resonance.md).

## Bounded simultaneous rounding in one marked tail

Let H(z) be any real polynomial supported in an interval of integer exponents [u,v] of length at least r. Suppose H(1+t) has integer coefficients through t^(r−1). Then there is an integer polynomial H_int on the same interval, with the same first r coefficients at 1, such that

    max_j |[z^j](H_int−H)| ≤ 2^(r−1).

To see this, take T to be the degree-<r Taylor polynomial at 1 of z^(−u)H(z). Its coefficients in (z−1) are integers: the first r Taylor coefficients of z^(−u) are integers by the binomial series. Set H_0=z^u T, an integer polynomial supported in [u,u+r−1]. Since H−H_0 vanishes to order r at 1, write H−H_0=(z−1)^r V. The quotient V is supported in [u,v−r], or is identically zero if that interval is empty: divisibility by z^u is unchanged by the division, and the degree drops by r. Round every coefficient of V to its nearest integer, leaving all zeros outside that interval, and call the result V_Z. Put H_int=H_0+(z−1)^r V_Z. Its error is (z−1)^r(V_Z−V), so each coefficient error is at most (1/2) times the sum of the absolute binomial coefficients, namely 2^(r−1). The support and all marks are unchanged. There is no bound required on the coefficients of V or H_0 themselves.

## Apply at the critical moment

For b=17^r the required carry Taylor coefficients at z=1 are S_k=(−1)^(k+1)64·81^k·17^(r−1−k), for k=0,...,r−1, hence integral. The fixed integral prefix has integral Taylor coefficients; therefore the real tail H has precisely the hypothesis of the rounding lemma. Keep the prefix and final zero fixed, and round H by the lemma. After rounding every tail carry is at most b/10+2^(r−1) in absolute value. Each tail or join digit is then bounded by

    145·(b/10+2^(r−1)) ≤ 17b+65    (r≥2).

Indeed 145·2^(r−1)≤(5/2)17^r already at r=2, and the right-hand side then grows faster. Prefix digits retain the previously checked bound. The integer carry polynomial still has its exact required jet, hence the digit Hasse marks vanish; the weighted difference still telescopes to the same nonzero boundary b. The integer digit cap 17b+65 lets every digit difference lift independently to a pair of signed q-tuples at the critical moment.

Combining with the [weighted cubic lower bound](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/principia-weighted-legendre-carry-cubic-constant.md) proves L_min(r)=Θ(r³) for unrestricted signed words. This does not identify the leading asymptotic constant and does not treat the pinned phase or prove Collatz.
