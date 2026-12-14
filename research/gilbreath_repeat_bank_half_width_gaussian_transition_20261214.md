# The half-bank transition has a Gaussian window

The [repeated closed-parity bank](https://github.com/eliottcassidy2000/math/commit/b70fff68479beebf5ea8e14dd1ceaa19137430ad) gives a logarithmic bracket. Here the **odd-weight exact-row bank** is optimized at every finite size, and its critical window is determined. The larger problem allows arbitrary new component laws; that problem is not solved by this result.

Fix N old bits (dyadic for the Gilbreath interpretation). Each bit is read R times through independent Bernoulli(p) XOR noise, p≠1/2 in (0,1). Complement observations if needed to assume p<1/2. Denote the exact product law for old word x by P_x. An exact-row bank contains some of the laws P_x; its approximation to an omitted word can be any randomized mixture of retained laws. TV is measured separately for each word. Let δ_(N,R) be the TV distance between P_0 and the uniform average of the N one-bit-flipped laws.

## Optimal finite compression among exact-row banks

For any target x, **no mixture of other exact rows can approximate it better than δ_(N,R)**. XOR x into the decoded observations so the target becomes zero, temporarily allowing the zero old word among competing rows if needed. Symmetrize any alternative mixture over coordinate permutations. This never increases distance from P_0, and produces a mixture of uniform Hamming shells j≥1.

In each coordinate let L_i be the likelihood ratio of a flipped coordinate against an unflipped one. It increases with the number of reported ones in that coordinate. The likelihood-ratio test for the uniform shell j=1 is
```
             A = { sum_i L_i > N }.
```
This event is coordinatewise increasing in those counts. Coupling larger shells by taking successive initial segments of one random permutation of coordinates, and using common independent uniforms for every read, shows the shell-j probability of A is at least the shell-one probability, for all j≥1. Thus every symmetrized mixture has TV at least Q_1(A)−P_0(A)=δ_(N,R). For a nonzero even x, all its one-bit neighbors are nonzero and odd, so keeping the odd-weight rows attains that distance simultaneously at every omitted x.

Consequently **all 2^N−1 exact rows are necessary if ε<δ_(N,R)**, while **2^(N−1) rows already suffice if ε≥δ_(N,R)**. This includes the borderline by definition and is a statement about exact-row banks, not a proof that arbitrary forecast components need the full width at this threshold.

## Gaussian critical window

Let D=(1−2p) log((1−p)/p) and V=4p(1−p) log²((1−p)/p); logs here are natural. Under a flipped coordinate, log L_i has mean RD and variance RV. For any fixed z with
```
             (RD−log N)/sqrt(RV) → z ,
```
the optimal odd-bank error δ_(N,R) tends to Φ(z). Thus the transition is centered at R=log N/D with a square-root-log N window, not just a fixed-factor bracket.

Under the null the N likelihood ratios are independent of mean 1. Write S_N=N^(−1)Σ_i L_i; then δ=E_null[(1−S_N)_+]. Take a_N→∞ with a_N=o(sqrt(R)) and truncate the L_i below N exp(−a_N). The variance of the normalized sum of the truncated L_i is at most exp(−a_N). Its mean is the flipped-law probability that log L_i≤log N−a_N, which tends to Φ(−z) by the usual CLT. The contribution between thresholds N exp(−a_N) and N exp(a_N) has expectation equal to the flipped-law probability of that strip, tending to zero by the same CLT. Above the upper threshold at least one term appears under the null with probability at most exp(−a_N), by Markov and a union bound. Hence S_N→Φ(−z) in null probability. The bounded function (1−S_N)_+ then has the claimed limiting mean.

## Sharper sufficient scale for arbitrary banks

Let h=2 sqrt(p(1−p)), and e_R the majority decoding error for a single bit, with fair ties. With t=p/(1−p), Stirling and the asymptotic geometric ratio t of consecutive binomial tail masses give
```
 e_R ~ sqrt(2/(πR)) h^R · {
   1/[2(1−2p)]              if R is even;
   sqrt(p(1−p))/(1−2p)      if R is odd.
 }
```
For even R start at the tie mass and sum half that mass plus its upper tail. For odd R the first error mass has an extra factor sqrt(t), and the geometric multiplier is 1/(1−t). Ratios are dominated by t, justifying the sum. The coordinatewise decoder succeeds everywhere with probability (1−e_R)^N. When this exceeds 1/2+ε, the exclusive decoding-event argument in the earlier proof forces all states even in an arbitrary mixture bank. In particular the sufficient scale is [log N−(1/2)log log N+O(1)]/(−log h), with an explicit parity-dependent O(1) transition constant. This refines the sufficient decoder scale, but does not make it meet the exact-row threshold log N/D.

All of this concerns the repeated noisy channel arising from the iid closed gate. There is no approximation being asserted for consecutive primes.
