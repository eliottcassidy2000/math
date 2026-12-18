# Prime 11 reverses the sign of the span-65 order covariance

In the [span-65 covariance calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/9f679a57984b68caf6ce9107783d572448319c8a/abstract-concepts/gilbreath-span65-orientation-negative-covariance.md), the limiting normalized mixed moment R lies between 0.9239 and 0.9240; the common second moment V lies between 1.2272 and 1.2274. The local normalized factors at prime 11 are R_11=11/12 and V_11=11/10. This prime does not just produce much of the effect: **omitting it reverses the sign**.

Remove the prime-11 factor from both normalized orientation observables, keeping the same spacing classes modulo 105. The remaining mixed and same-order moments are exactly

    R_without11 = (12/11) R,      V_without11 = (10/11) V.

This follows either by CRT on finite products and the existing convergent tail argument, or by cancellation in the moment Euler products. The two new means remain one. The rigorous intervals from the published bounds now give

    1.00789 < R_without11 < 1.00801,
    1.11563 < V_without11 < 1.11582,
    0.068 < Corr_without11 < 0.070.

Equivalently, fixing any residue class modulo 11 in which both order factors are nonzero, and normalizing again by its own two means, gives the same positive conditional correlation. Indeed those two local factors are constants in the class and cancel in the normalization. At classes where one factor vanishes, an orientation has zero mass so the conditional normalization is not defined; the omitted-factor statistic is still defined.

The unconditional covariance is negative although the conditional residual covariance is positive everywhere both orders are possible. The exact product identity R−1=(R_11−1)+R_11(R_without11−1) separates the local competitive effect from the rest of the wheels. This is a sign reversal of a marked-site Euler-product statistic, not a result about correlations of consecutive prime windows.
