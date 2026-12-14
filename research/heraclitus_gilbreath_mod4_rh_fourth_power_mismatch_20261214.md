# An anchored dyadic mismatch under mod-four RH without a right shoulder

**Later comparison.** [Lagrange's linear bound](https://github.com/eliottcassidy2000/math/blob/6d4b8da5a053e2e70ab164e75da217e5c0c68036/research/gilbreath_mod4_rh_linear_anchored_mismatch_20261214.md) removes all logarithmic factors with a local mean-square transfer to consecutive-prime indices. The argument below deliberately uses only a pointwise discrepancy bound and the signed race integral. It is a shorter sufficient route for the height-five application, not the strongest bound.

**CONDITIONAL.** Assume RH for the single primitive character χ modulo 4. For every integer shift P≥1, the first mismatch of the actual anchored odd-prime half-gap parity word with its P-shift occurs by O(P log^4(2P)). This improves the exponent 13 of [Shannon's signed prime-race argument](https://github.com/eliottcassidy2000/math/blob/07baa37b3a4fc67a4e77a36c522c52d2ec6fdee2/research/gilbreath_mod4_rh_polylogarithmic_anchored_mismatch_20261214.md). The gain is to reject the unknown slope by reading two logarithmic windows, rather than force that slope to be small using a much later point.

## Two inherited estimates

Write q_n for the nth odd prime, S(n)=sum_(i≤n)χ(q_i), E(x)=(log x)/sqrt(x) times the character prime sum. The standard explicit formula for ψ(x,χ) gives O(sqrt(x) log²(2x)) under RH, by truncation and the zero count. Removing prime powers and partial summation give O(sqrt(x) log(2x)) for the unweighted prime sum, hence S(n)=O(sqrt(n) log^(3/2)(2n)) by the ordinary PNT. For the explicit-formula normalization see [Rubinstein–Sarnak](https://www.math.uwaterloo.ca/~mrubinst/publications/Chebyshev.pdf), §2; their statistical assumptions are not needed for this fixed-character bound.

The other inherited estimate is a uniform O(1) bound for the integral of E(x)+1 against d log x on any fixed-length logarithmic window sufficiently far out, with a limsup constant independent of the chosen fixed length. Use [Shannon's prime-square computation, §2](https://github.com/eliottcassidy2000/math/blob/07baa37b3a4fc67a4e77a36c522c52d2ec6fdee2/research/gilbreath_mod4_rh_polylogarithmic_anchored_mismatch_20261214.md#2-prime-squares-supply-the-nonzero-mean-on-this-window). In outline, integrating ψ(t,χ)t^(-3/2) introduces a second denominator in the zero sum, making it absolutely summable; χ has no central zero since the alternating beta series at 1/2 is positive. Removing the prime squares contributes −1 to the normalized race. The normalized weighted race has bounded primitive after adding 1. Partial summation shows that unweighting costs O(1/log x) pointwise, hence o(1) on each window of fixed logarithmic length as its left endpoint tends to infinity. No global bounded primitive for the unweighted race is used.

## Two windows eliminate the unknown slope

Suppose a long anchored half-gap prefix repeats with period P. The prime character signs have period Q=2P on the corresponding prefix, because multiplying the first P transitions gives a fixed sign independent of block. Set m=S(Q)/Q. Every whole period and remainder obey
```
S(n) = m n + O(sqrt(Q) log^(3/2)(2Q)),
```
as long as the prefix lasts. The error bound follows entirely from the first period; no restriction on m other than its definition is needed.

Fix D large in terms of the primitive bound, so on either logarithmic interval of length D the mean of E lies in [−5/4,−3/4], and exp(D/2)>3. Let L=log(2Q), take A a sufficiently large constant, and set x_0=q_floor(A Q L^4). Consider the adjacent windows [x_0,e^D x_0] and [e^D x_0,e^(2D)x_0]. If the sign prefix has length at least C Q L^4 for a fixed C>2 A e^(2D), both windows are covered for all sufficiently large Q by the ordinary PNT. The residual in E from the preceding display is at most O(A^(-1/2)) on both windows: x_0 is asymptotic to A Q L^5 and log x_0 is asymptotic to L. Choose A large enough to make this residual smaller than 1/4.

Write W(x)=π_odd(x) log(x)/sqrt(x). The logarithmic mean of mW on each interval must now lie in [−3/2,−1/2]. Therefore m is negative and the ratio of these two means is at most 3. But W(x)~sqrt(x), uniformly over the windows as Q grows. The ratio of its two means tends to exp(D/2)>3. This is a contradiction. Boundedly many small shifts can be absorbed by enlarging the implied constant: an infinite periodic prefix for any fixed shift would yield the same two-window argument at arbitrarily large x with a vanishing residual (or directly force either unbounded normalized slope or zero slope). The prime indexing differs from the half-gap indexing by at most one.

## Transfer and scope

The [height-five timing reduction](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md) puts the forced dyadic period at O(N^theta) with fixed theta<1 for a late depth N. The mismatch then precedes N under this one RH. This is the same qualitative height-five conclusion as Shannon's, still not an explicit numerical cutoff or a proof for higher origins. The method isolates a reusable two-scale test: a periodic partial sum leaves an unknown linear drift, which becomes a square-root profile after prime-race normalization, while prime squares impose almost equal means on both long logarithmic windows.
