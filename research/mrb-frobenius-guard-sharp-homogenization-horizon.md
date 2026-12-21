# MRB shared Frobenius guard: sharp homogenization horizon

[Shannon's dyadic half-guard](https://github.com/eliottcassidy2000/math/blob/94a8e198e04890d6ebefdcf8e6c8f6d20c1e6dc3/research/shannon-mrb-dyadic-frobenius-half-guard-correlations.md) gives the exact high-lane vector: a single fair guard C, and conditional on C=1 independent fair full-return bits; conditional on C=0 all high-lane bits vanish. Low lanes are independent of the entire high bank. This admits an exact finite homogenization comparison in the spirit of the attached Christopher D. Long paper, *The sharp Gaussian homogenization constant* (hexagon:2612.05537v1). We do not apply its Gaussian TV theorem to this non-Gaussian mixture.

## 1. Exact law after k named high-lane reads

Read k distinct high lanes. If any return is one, C=1 is certified and every unqueried high lane is an independent fair bit. If all k are zero, the posterior probability of C=1 is

    w=1/(1+2^k).

Consequently on m unqueried high lanes the exact predictive law and the independently homogenized same-marginal law are

    P=(1−w) δ_(all zero) + w Bern(1/2)^m,
    Q=Bern(w/2)^m.

Adaptive selection of named high lanes has no effect on this conditional law; exchangeability and independence given C make each next available lane identical. Reading low lanes has no effect. Directly reading C (the Frobenius class modulo four) eliminates the entire dependence with one bit, conditional on that read being available.

For a mask of positive weight j, P= w 2^-m and Q=(w/2)^j (1−w/2)^(m−j). Their likelihood ratio is monotone increasing in j. Let J be the least integer >=1 such that

    j log((2−w)/w) >= m log(2−w) − log w.

At the all-zero mask P>=Q by convexity (or a direct power expansion). Thus the exact total variation distance is

    TV(P,Q)=1−w+w 2^-m−(1−w/2)^m
          + w Pr{ Bin(m,1/2)>=J } − Pr{ Bin(m,w/2)>=J }.

If J>m the tail probabilities both vanish. Equal likelihood at the threshold contributes zero, so the ceiling convention causes no ambiguity.

At fixed 0<w<1, this distance tends to one as m increases: the two positive-weight binomial fractions concentrate at 1/2 and w/2, while the all-zero atom under P has positive mass and Q's zero mass vanishes. Thus even matching *every* one-lane marginal leaves asymptotically complete information loss.

## 2. Sharp logarithmic guard horizon

Let k grow with m so w tends to zero. Since TV(P,δ_0)=w(1−2^-m)<=w,

    |TV(P,Q) − [1−(1−w/2)^m]| <= w.

Therefore if m/(1+2^k) -> λ in [0,infty], then

    TV(P,Q) -> 1−exp(−λ/2),

with the value one at λ=infty. This is an exact scaling law for a marked finite radical bank followed by increasing bank size; the original prime-density interpretation remains an iterated limit with the bank fixed first.

For fixed desired tolerance ε in (0,1), the crossover is k=log2 m−log2(−2 log(1−ε))+o(1) up to integer rounding. Thus maintaining only the correct marginal after k all-zero observations is still insufficient until about log2 m physical high-return reads. Exactly one accessible guard bit bypasses that growing budget. The probability of the all-zero transcript after k fixed or adaptive high-lane reads is (1+2^-k)/2; every other transcript certifies C=1. Hence unconditional expected residual TV tends to half the same crossover. These are predictive law distances, not claims about simultaneous uniform Chebotarev in growing banks.

## 3. Gaussian contrast does not repair missing guard

Take any deterministic zero-sum weights a_i with sum a_i²=1 and max|a_i| tending to zero as m grows. The centered linear contrast sum a_i I_i conditional on C=1 tends to N(0,1/4), by the infinitesimal independent Bernoulli central limit theorem. Conditional on C=0 it is exactly zero. Unconditionally its limit is therefore (1/2)δ_0+(1/2)N(0,1/4), not the Gaussian N(0,1/8) suggested by treating the centered Gram covariance alone as the whole law. Even projecting out the common mean direction retains this higher-order mixture. The two-time and corrected-Haar MRB fluctuations in the earlier archive are different processes; this result identifies the exact missing latent variable in the *finite arithmetic radical* carrier.

The hidden guard is a sharper concrete example of why an exact prime mask cannot be homogenized by its first or second moments, and why local comparison and shared overlap should be kept together. It is not an arithmetic proof of the irrationality of MRB.
