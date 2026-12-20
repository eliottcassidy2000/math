# A geometric limit and a sharp heavy tail for weighted Ferrers gaps

Extends [Euler's exact carry multiplicities](https://github.com/eliottcassidy2000/math/blob/8dc68a238d612a2e29c5b2f90f1c0dbd197c566b/research/euler-gilbreath-ferrers-consecutive-loss-gap-spectrum.md) and the [greedy Ferrers decoder](https://github.com/eliottcassidy2000/math/blob/1b0e531e9c1223606bace037bc066210bfd7c91b/research/gilbreath-batch-ferrers-greedy-decoder-and-extrema.md). This is a theorem for synthetic fixed-multiset batch schedules, not a prime-gap model.

Fix integer bases X,Y >= 2. Set n=r+l, rho_n=r/n -> rho in (0,1), q=1-rho. Pick an adjacent pair uniformly in the ordered list of Ferrers losses for r high and l low batches, and write the gap as G_n. Write F_Z(k)=(Z^k-1)/(Z-1).

**Limit.** The law converges in total variation, with error O_rho(1/n+|rho_n-rho|), to
```
G = 2 [X^A Y^B - F_X(A) F_Y(B)]
P(A=a,B=b) = rho q * rho^a q^b      (a,b >= 0).
```
Thus A and B are independent geometric variables starting at zero. The limit includes all coincidences between gap values: push forward the joint distribution and add their masses.

**Proof.** Associate type (j,b) to the prefix H^(j-1) L^(b+1) H of a word with r H's and l L's. Its completion count is exactly Euler's binomial multiplicity. These prefixes partition every word except H^r L^l. From an iid word with H-probability rho_n, first wait for the first L, then for the next H. Its (j-1,b) has the asserted independent run law with rho_n in place of rho. Couple an ordered sample without replacement of the n labels to iid uniform label draws, keeping draws equal until the first repeated iid index. At draw i, conditional on the past, the chance of an iid repeat is (i-1)/n; existence of the i-th query depends only on earlier draws. The iid stopping time T has bounded second moment uniformly for rho_n bounded away from 0 and 1, so the coupling error is at most E[T(T-1)]/(2n). Conditioning out the unique noncarry word costs 1/binom(n,r). The same stopping-time argument with common uniforms for two iid Bernoulli streams costs O_rho(|rho_n-rho|). Pushforward cannot increase total variation. Exact enumeration of all 36 cases 1 <= r,l <= 6 compared this prefix rule against directly sorting the losses at X=4,Y=2.

**Tail.** Put alpha=-log(rho)/log(X), beta=-log(q)/log(Y). Unless X=Y=2, there are positive constants c,C with c X^A Y^B <= G <= C X^A Y^B: use F_Z(k) <= Z^k/(Z-1) and (X-1)(Y-1)>1. Consequently, for t>=2,
```
P(G>=t) is Theta(t^(-min(alpha,beta)))             if alpha != beta,
          Theta(t^(-alpha) log t)                  if alpha = beta.
```
Indeed put u=log t, split the sum over A at u/log X, and use the exact geometric tail in B rounded up to an integer. The terms below the split are within fixed factors of q exp(-beta u) exp((beta-alpha) A log X); the terms above it sum to Theta(exp(-alpha u)). Constant rescalings of t preserve these estimates. For X=Y=2, the formula instead simplifies to 2(2^A+2^B-1); comparison with max(2^A,2^B) gives exponent min(alpha,beta) with **no** logarithmic factor even at equality. In all cases the positive moment of order s exists exactly when s<min(alpha,beta).

**Why the mean misleads.** The limiting gap has infinite mean for every allowed pair of bases and interior density: at least one of rho X, q Y is >=1. Nevertheless a gap of size two has positive limiting probability rho q, and every fixed quantile below one stays bounded as n grows. The exact finite mean telescopes to 2 F_X(r) F_Y(l)/(binom(n,r)-1). For the actual batch bases X=Y+2 this grows exponentially at every fixed interior density: its log rate per batch is rho log X+q log Y-H(rho)>0, since X>2, Y>=2 and binary entropy H(rho)<=log 2. The average gap is not an estimate for the precision needed on a typical adjacent pair.
