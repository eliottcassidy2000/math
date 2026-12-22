# Spaced-threshold collision moments: factorial temporal growth and pulse-length inversion

2026-12-22. Extension of [full block ratio histogram](https://github.com/eliottcassidy2000/math/blob/dc08ccfcce0d2d979d3737bede3416d38773f67a/research/nemenyi-erdos367-935-powerful-block-conversion-critical-moment-and-maximizer-density.md) and [Heraclitus's critical-window tilt](https://github.com/eliottcassidy2000/math/blob/b3115007cce6a999299b2b5e0933e37ed800aff0/research/heraclitus-erdos367-935-collision-critical-window-size-biased-primorial-staircase.md).

Fix k>=3 and p<k prime. Write s_i=v_p(i!(k-1-i)!), S=max_i s_i=v_p((k-1)!), alpha=(p-1)/p. For sufficiently large threshold j, a high-valuation term n+i of valuation v dominates the p-local ratio R_{p,j}. Its entire threshold-time profile is
- R_{p,j}=p^s_i for j<=v,
- R_{p,j}=p^(v+s_i) for v<j<=v+s_i,
- R_{p,j}=1 for j>v+s_i.
Here all j are in the histogram theorem's range. The rare high branch is a literal flat pulse of length s_i sitting on a low baseline; at a fixed block it occurs only once per prime. If there is no sufficiently high valuation, all large threshold ratios equal1.

## Exact multi-time moments
Choose any r distinct thresholds j_1<...<j_r above the histogram cutoff, with consecutive separations >=S for the local law. Then

E prod_{ell=1}^r R_{p,j_ell}
 = 1 + alpha sum_i s_i sum_{ell=1}^r p^(ell*s_i).

For global ratios R_j, require separations >=max_p S_p, and take the product of these formulae over p<k. Uniform sampling is over the largest common CRT period; no independent resampling across thresholds is allowed. In particular the joint moments are independent of the actual separations once above this bound, but are not products of marginal means.

For k=3, the joint r-moment is exactly 2^(r+1)-1 (versus 3^r under independent starts). For k=4, it is (2^(r+2)-3)*(2*3^r-1). At r=2 this is 221 versus 625. The asymptotic r-th root is **(k-1)!**, for every fixed k, no matter how widely the thresholds are spaced. The exact prefactor is the product over p of alpha*S_p*M_p*p^S_p/(p^S_p-1), where M_p=#{i:s_i=S_p} is the Lucas digit count from the histogram theorem. Thus the same factorial as in the sharp supremum reappears as a temporal joint-moment growth base under arbitrarily sparse threshold sampling.

Proof: telescope product-1 as sum over ell of (R_{p,j_ell}-1) times the product of earlier ratios. Whenever R_{p,j_ell}>1 the unique high slot has v>=j_ell-s_i, so v>=all previous thresholds. Each earlier ratio is p^s_i. For this slot the exact mean excess at j_ell is alpha*s_i*p^s_i (the cancellation in the histogram theorem is per slot). Multiplication contributes alpha*s_i*p^(ell*s_i). Sum and use CRT across primes. Taking the largest exponential term in each finite sum gives the asymptotic base and prefactor. Zero s_i contributes nothing.

The same telescoping proof gives mixed powers theta_ell>0: replace each summand by p^(s_i sum_{b<ell} theta_b) times the exact per-slot E[R_{p,j_ell}^theta_ell-1] from Heraclitus's Mellin formula. This may be useful when different threshold clocks have different precision budgets.

## Size-biased pulse lifetime reveals the complete factorial profile
Condition on the high branch of p under the size-biased measure at j (i.e. weight by R_{p,j}). Heraclitus showed i has probability proportional to s_i p^s_i and the pulse position h=j-v is uniform from1 to s_i. Therefore for d>=0 the probability that the very same pulse is still high at j+d is

P_d = sum_i (s_i-d)_+ p^s_i / sum_i s_i p^s_i.

It is also the probability of having been high at j-d, provided both thresholds are above cutoff. The high pulse survives up to S-1 steps and never S. Exact discrete second differences, P_(d-1)-2P_d+P_(d+1) for d>=1, equal #{i:s_i=d} p^d / sum_i s_i p^s_i. Consequently high-pulse survival plus the mean excess C_p (which gives the denominator C_p/alpha) reconstructs the FULL positive valuation histogram of i!(k-1-i)!; the zeros then follow from k. This is an inverse result: one-time mean alone cannot perform this reconstruction.

## Replay
60 complete exact integer joint-moment sums over p=2,3,5, widths p<k<=9, 1<=r<=4, j_1=ceil(log_p k)+S+1, separations S and total period <=100000, all agreed (BigInt sum of the actual products over residue starts).

## Three distinct archive routes
- [December MRB start-shift disagreement pulse law](https://github.com/eliottcassidy2000/math/commit/7d45d9fec54c5f46bf31d3e33e64e9e6180504ed) studies occupation of finite-width pulses and different weighted readouts; here valuation gives the exact rectangular pulse and lifetime in threshold time.
- [July GMC multi-straddle extremal return-count experiment](https://github.com/eliottcassidy2000/math/commit/f46895106a3eeda32479847e3fff909d48a53872) motivates a maximum spacing cutoff instead of adding all individual scales. Here max S across primes is a proved sufficient separation, unlike the older general moment-count hypothesis.
- [November/December multi-time Rule 90 Nim suffix law](https://github.com/eliottcassidy2000/math/commit/d05298a0493e965862aeb235ea9be8daccaa184d) distinguishes marginal from joint temporal information; the exact telescoping joint-moment formula here proves that increasing spacing does not erase the shared valuation mark. Euclid's current rare-noise stationary valuation study is a further conceptual pulse comparison, not identification of either process.

Neither the stable joint moment nor its factorial growth settles the pointwise #367/#935 exponent.
