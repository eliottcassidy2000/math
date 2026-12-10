# Dimension-free phase stability from logarithmically many anchor shifts

December 10, 2026. The [optimal indexed fourth-order certificate](harmonic_dyadic_rail_exact_fourth_query_budget_20261210.md) is exact but unstable under small noise along adjacent steps. [Euler's averaged equal-sum test](https://app.slack.com/archives/C0CR5PHT4LR/p1796898927914539) is dimension-free but uses the entire quartic average. A sparse set of shifts with small character bias interpolates between them. In the all-offset anchor-shift architecture, logarithmically many shifts are both sufficient and necessary for dimension-free stability.

Put M=N/2. The normalized ratio on the odd frequency rail is a unit-modulus function f(k)=R(1+2k) on Z/M, satisfying f(−k−1)=overline(f(k)) by reality. For shift s and offset x use the fourth-order equal-sum probe
    Q_s(x)=f(x+s) overline(f(x)) overline(f(s)) f(0).
It is an actual four-frequency test on the original odd rail since the frequency sum cancels. Compare it with 1, as it would be for a translation. Use only selected shifts s but all M offsets x.

**Theorem.** There is a multiset S of O(log(M+1)) shifts such that if δ² is the mean of |Q_s(x)−1|² over S and x, then the normalized odd-rail phase ratio is O(δ) in RMS from one translation, with an absolute constant. Thus O(M log(M+1)) indexed fourth-order entries give dimension-free RMS stability. Conversely if such an estimate with a fixed constant is to hold uniformly within this anchor-shift test design, Ω(log M) shifts are necessary. This lower bound is for the stated design, not for arbitrary fourth-order sampling patterns.

Choose S so that |E_(s∈S) χ(s)|≤1/2 for every nontrivial character χ of Z/M. Such multisets of logarithmic size exist: sample independent uniform shifts, bound the real and imaginary means by Hoeffding, and take a union bound over the M−1 characters. Now let C(s)=E_x f(x+s)overline(f(x)). The mean anchor-test error at s is
    δ_s²=2−2 Re(C(s) overline(f(s)) f(0)),
so 1−|C(s)|²≤δ_s². Put m_χ=|fhat(χ)|²; these are nonnegative and sum to 1, and C(s)=Σ m_χ χ(s). Expanding |C(s)|² and using the bias bound gives
    1−δ² ≤ E_S |C(s)|² ≤ Σ m_χ² + (1/2)(1−Σ m_χ²).
Consequently max m_χ≥Σ m_χ²≥1−2δ². Choose a maximizing χ and a unit constant c matching the argument of fhat(χ). Then ||f−cχ||₂=O(δ). Reality gives |c²−χ(1)|=O(δ): reflect k→−k−1, conjugate, and compare the two approximations. One square root a of χ(1) is within O(δ) of c, and k↦aχ(k)=a^(1+2k) is an exact translation multiplier because a^N=1. This proves sufficiency. Supported even frequencies are controlled by their third-order tests (y,odd,−y−odd), as in the full-average scheme.

For necessity, given D shifts s_1,…,s_D, place all M character vectors (χ(s_1),…,χ(s_D)) into coordinatewise phase boxes of arc length ≤η. If M>C_η^D, two fall in the same box, producing a nontrivial character χ with |χ(s_i)−1|≤η for all i. Write χ(x)=exp(2π i m x/M), 1≤m<M, and set
    f(x)=exp((i/2) sin(2π m(x+1/2)/M)).
This f satisfies reality, and all its anchor-shift errors are O(η), since shifting its inner sine by any s_i changes it uniformly by at most η. Yet f stays an absolute RMS distance from every unit times a character. For nonconstant characters this follows from its pointwise distance at most 1/2 from 1 and the √2 distance from 1 to each such character times a unit. For constants, the sine has mean zero and mean square ≥1/2 (including the order-two case), so the imaginary part of f has variance bounded below by an absolute positive constant. The claimed dimension-free stability with any fixed constant is contradicted by taking η small enough in terms of that constant. Thus D must be Ω(log M).

The exact query budget and the stable query budget concern different objectives. This construction keeps the full-average stability estimate while retaining only a logarithmic number of additive directions on the rail; the matching lower bound identifies why no fixed list of additive directions can replace them.
