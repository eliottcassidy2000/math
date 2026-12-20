# Optimal binary local reports and exact blind bits on the omission density ladder

[Euler's all-order cutoff cumulants](https://github.com/eliottcassidy2000/math/blob/283602397293196f4ad906f7607e0100bb965945/research/euler-erdos-omission-local-ledger-higher-cumulants.md) show that a suitable three-valued valuation report can hide the cutoff signature. For binary reports the answer depends sharply on the local factor: no nonconstant binary report is blind at any odd prime; at two both lanes have a blind bit, but the negative lane needs infinitely many valuations to describe it exactly. One can also identify the strongest binary report without guessing which valuation threshold to use.

Use the [local ledger](https://github.com/eliottcassidy2000/math/blob/1280006df5ea766dcf9f1882d73e01bb9ed0de2f/research/erdos-omission-density-ladder-joint-local-covariance.md) with masses m_(p,j) and signed local scores eta_(p,j)=m_(p,j)b_(p,j). The sum of scores is zero. For a report F=1[v_p in S] the correction is a(S)=sum_(j in S) eta_(p,j).

The first-order joint law holds in total variation with error O(X^-1/2) for any fixed finite **set of primes**, even when each report uses infinitely many valuation classes. To see this, sum the absolute convolution norms at Re(s)=1/2 over all marked valuation tuples in the earlier proof. For each prime the numerator coefficients form a geometric tail there, and the common Euler-factor inverse relative to the original kernel has an absolutely convergent series. In the negative lane replace the local factor at two before dividing out the original kernel, as before; the extra factor is a finite polynomial. This makes the previous convolution errors summable over all tuples. It justifies applying the local scores to infinite subsets, and Euler's multilinear cumulant argument then applies to these bounded binary reports.

## When a binary report can be blind

At every odd p the only positive score is at j=0, and every other score is strictly negative. A set omitting zero either is empty or has negative score. A set containing zero must include every negative term to reach zero. Therefore no nonconstant binary report is blind at an odd prime.

At p=2 in the positive lane, eta_1/log 2=1/9 and eta_2/log 2=-1/9. Thus the bit [v_2 is 1 or 2] is exactly blind to the first cutoff correction, and all its mixed cumulants with distinct primes are O(X^-1/2).

At p=2 in the negative lane the positive scores divided by log 2 are 11/36 and 5/18 at j=0 and j=1. The negative magnitudes are (j-11/6)2^(-j) for j>=2. Their sum over positive even j is
```
 sum_(r>=1) (2r-11/6)4^(-r) = 8/9 - 11/18 = 5/18.
```
Hence [v_2=1 or v_2 is positive even] is blind. No finite nonempty subset of valuation classes is blind: if it contains exactly one positive score, its denominator has a factor 9, whereas any finite sum of negative magnitudes has denominator dividing 3 times a power of two; if it contains both positive scores, cancellation requires all negative scores. A set containing neither positive score is trivial or strictly negative. Taking complements also excludes nontrivial cofinite blind reports.

## Strongest competing reports

The maximal |a(S)| is the sum of the positive scores, attained by the positive-score set or its complement. At odd primes this is the usual divisibility bit and the magnitude is 2p log p/(p+1)^2. At two the optimal bit is instead **divisibility by four**, in both lanes: the magnitude is (5/9)log 2 in the positive lane and (7/12)log 2 in the negative lane. Divisibility by two is suboptimal. For two distinct primes, the signed joint law minus the product of its true marginals is, in total variation norm,
```
 -(eta_p tensor eta_q)/(log X+D_lane)^2 + O(X^-1/2).
```
Thus the TV distance has leading constant 2 A_p A_q, where A_p and A_q are the two maximal score magnitudes. The two optimal binary reports attain this full leading TV distance: they retain the signs of the two factors and lose none of their leading mass. These are local probes of limiting-density incidence counts, not cryptographic tests or estimates for finite graph hosts.
