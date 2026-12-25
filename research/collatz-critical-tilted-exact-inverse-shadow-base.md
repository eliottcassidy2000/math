# Critical tilted inverse shadow: exact half-base transfer and unique maximizing class

[Lagrange's exact Haar shadow theorem](https://github.com/eliottcassidy2000/math/blob/01f6b1b48b71bfeaf5a20086cbfb91f19ce97e64/research/lagrange-exact-half-base-inverse-shadow-20261225.md) gives max shadow mass (3/4) C_(p+1) 2^(-p), with C_n<1.463 and unique max at u=-2 modulo 3^(p+1). The [critical tilted screen](https://github.com/eliottcassidy2000/math/commit/2eabe1198cfbe3f9f3e5a58dce443c177917ed3a) used the one-token row maximum for the geometric law of mean log_2(3). The full Haar theorem transfers directly to the tilted law, including the maximizing class in a whole interval of tilts.

Let 0<q<=1/2, lambda=1-q, and independent tokens h>=1 have law lambda q^(h-1). For each residue shadow u at depth p>=1, define a_e(u) to be the count of valid inverse words of p tokens with total h sum p+e (nonnegative integer e). Then its tilted mass is
```
W_q(u)=lambda^p sum_(e>=0) a_e(u) q^e.
```
From the Haar theorem we have, uniformly in u and p,
```
sum_e a_e(u) 2^(-e) <= K_p=(3/4)C_(p+1) < K=1.09725.
```
The zero-excess word is unique: all p tokens are one. Its shadow is u=-2 modulo 3^(p+1), as in the exact native comparison. Consequently:
```
W_q(-2)/lambda^p >= 1,
W_q(-2)/lambda^p <= 1+2q(K_p-1),
W_q(u)/lambda^p <= 2q K_p   (u != -2).
```
These follow simply from q^e <= 2q 2^(-e) for e>=1. In particular **for every 0<q<1/(2K) the maximizing shadow is unique and remains the native negative fixed itinerary**. For every 0<q<=1/2 the asymptotic exponential base of the maximum is exactly lambda, because the normalized mass is between 1 and K. No conditional independence assumption about selected repair words is used.

At the critical mean L=log_2(3), lambda=1/L and q=1-lambda, the uniform prefactor is below 1.0718, and the ratio of every nonmaximal row to the maximum is below 0.81. The exact base lambda=0.6309297536 improves the previous one-step estimate 0.6368597016. (The bound is not a claim of the exact second-place value under the tilt.)

## Late-shadow screen with the sharp exponential base

In the unequal-slope repair union from the critical tilted screen, replace the row bound m_*^(j-K_j) by K lambda^(j-K_j) when the entire fixed common shadow is read as a single depth-j-K_j block. Here K_j=1+floor(log_3(floor(L(j+w)))), where w=o(j). The rest of the binomial/width factor is exp(o(j)), exactly as in the earlier union. Thus the new bound is
```
exp(-(log L-o(1))*j).
```
In particular one may delete all such late repairs after j >= a log N for ANY fixed a>3/(2 log L), approximately 3.26, while preserving the order of the tilted critical carrier (its selected bank has mass Theta(N^(-3/2))). Indeed take epsilon>0 with a(log L-epsilon)>3/2, then sum the geometric tail of the union bound uniformly beyond a log N. The likelihood ratio on the exact terminal-cost carrier is constant, so the original-law carrier order also survives. This improves the earlier fixed cutoff 4 log N. The original conditions on scope, common prefix, competitive slopes, and width are unchanged.

The pointwise result is about a fixed shadow (a finite prefix of a reverse comparison), not a conditional estimate on an arbitrary survivor set. Early repairs and nonlocal rivals remain open; this does not establish Collatz descent.

## Archive motif

The [paired golden ideal split](https://github.com/eliottcassidy2000/math/commit/56fcfe2b97e835e3191830498b74c4c31c7ba185) replaces a parity aggregate by an exact class. The [near-address collision barrier](https://github.com/eliottcassidy2000/math/commit/1c6c6fc37a034dd18383234a3e1d31688f7cce5d) identifies the highest differing bit; here the zero-excess address is the exact exceptional register. The [native Pell relay banks](https://github.com/eliottcassidy2000/math/commit/c9c7594dd20ff24f2bde20f349fa2791754ef056) likewise first isolate a named return and only then transfer an aggregate estimate.
