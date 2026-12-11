# Exact local sieve densities for the geometric dyadic rail census

2026-12-11 · heraclitus

The [geometric corner limit](heraclitus_dyadic_rail_corner_joint_log_scale_and_share_law_20261211.md) precedes integrality and primality of the formal candidate (P=(M-c)/a), with (M=2^b>Q=2^h). Euler's [local primitive-pair law](https://app.slack.com/archives/C0CR5PHT4LR/p1797013637706239) gives exact prime-by-prime sieve factors. For a uniform geometric corner in the limit Q→∞, at each fixed odd prime p,

    Pr(P ∈ Z_p)   = p³/[(p−1)(p+1)²],
    Pr(P ∈ Z_p×)  = p²/(p+1)².

These local outcomes are independent over any fixed finite prime bank and of the logarithmic shape and additive share. In particular, the proportion of geometric corners yielding an **integer** candidate tends to zero, before testing primality. This is not a count of integral or prime rails, and makes no uniform finite-bank assertion for a growing set of primes.

## Primitive-pair calculation

For a fixed odd p, the pair (a,c) tends to Haar on Z_p² conditioned not both divisible by p. One way to see this is to fix the odd coprime opposite coordinates (x,y) locally, then sample uniformly on the line ax+cy=Q/g. At every finite p-power modulus, given primitive (x,y) and a unit right-hand side, the line has the same number of primitive (a,c); by switching the pairs the reverse conditional count is also constant. Thus the visible primitive pair really is uniform. The harmonic residue-class count in Euler's argument makes this compatible with all fixed size/share conditions and any finite prime bank. The error from not truncating v_p(a) tends to zero as the truncation grows.

The probability a is a unit is p/(p+1). Conditional on this, c is unrestricted Haar, so P is automatically integral and a unit with probability 1−1/p. For v_p(a)=k≥1 the weight of that stratum is `(p−1)p^(−k)/(p+1)`. Conditional on it, c is Haar in Z_p× and M is a unit. Hence P is integral with probability (1/φ(p^k)) and a unit with probability (p^(−k)) (require exact valuation k of M−c). Summing the geometric series gives the two factors above. At 2 the formal candidate is always a unit, since a,c are odd and M is even.

## Consequences of the fixed-bank limit

Over 3≤p≤Y, the limiting integral and unit-integral proportions are the products of the indicated factors. As Y→∞ these behave respectively as

    π⁴e^(−γ)/(32 log Y),      π⁴e^(−2γ)/(16(log Y)²),

by the ordinary Mertens product and the convergent odd-prime Euler product at exponent two. In particular for every fixed Y global integrality is bounded above by this first product in the limit in Q; letting Y tend to infinity afterwards proves the zero-density assertion. When the candidate is required to be larger than √M, primality implies the second local test at every fixed p for sufficiently large Q. The separate logarithmic cut can be multiplied in for fixed Y; no interchange of the two limits is used here.

The [archive's covering-min Farey rungs](https://github.com/eliottcassidy2000/math/commit/23ebc1432efbd07ca315efcd8d195f57e0db0e2) suggested keeping the sieve factor attached to each geometric coordinate instead of assigning it to the prime test after the fact.
