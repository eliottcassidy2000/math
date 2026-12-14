# Exact rank radius of a repeatedly observed parity word

**Scope.** In [Weil's closed-gate finite repetition model](https://github.com/eliottcassidy2000/math/commit/b70fff68479beebf5ea8e14dd1ceaa19137430ad), N old bits are each observed R times in independent Bernoulli(p) noise, after inverse Pascal at a dyadic cut. Take 0<p<1/2 by complementing reported bits if needed. This note determines when uniform total-variation perturbations can destroy *ordinary* rank, which gives a sufficient threshold for full stochastic-bank size. A rank defect alone does not supply a smaller nonnegative forecast bank. Nothing here asserts a distribution law for prime gaps.

Write P_0,P_1 for the two single-coordinate R-observation laws. Let e_R be the optimal fair-prior bit error (use a fair tie breaker), τ_R=TV(P_0,P_1)=1−2e_R, and let P_x be the N-fold row for x.

## Exact distance to ordinary rank loss, with no output restriction

For **all 2^N words** x, the smallest uniform row-TV perturbation to probability rows causing ordinary rank loss is
```
τ_R^N / 2.
```
For the actual closed-history list, which excludes x=0, the corresponding threshold is between τ_R^N/2 and τ_R^(N−1)/2 for N≥2. In particular an arbitrary stochastic forecast bank needs all 2^N−1 states whenever 2ε<τ_R^N.

**Lower bound.** Decode each bit by likelihood comparison with a fair tie breaker. This common stochastic map sends the original rows to a tensor of N binary symmetric channels of crossover e_R. Its single-bit inverse has maximum absolute row sum 1/τ_R, so the tensor inverse has maximum absolute row sum τ_R^−N. Equivalently the original repeated-read matrix takes any signed row combination of coefficient ℓ¹ norm 1 to an output vector of ℓ¹ norm at least τ_R^N (decoding cannot increase ℓ¹). Uniform row-TV error ε changes this combination by at most 2ε. A nonzero dependent combination is impossible below the displayed bound. If x=0 is not a row, just extend the coefficients by zero. Factorization through D stochastic forecast laws has ordinary rank at most D, regardless of which law each history mixes.

**Rank-loss perturbation attaining the bound.** Let U,V be the average rows over even and odd Hamming weights. Their signed difference is 2^(1−N) times the tensor product of P_0−P_1: TV(U,V)=τ_R^N. Put d_+=(U−V)_+, d_−=(V−U)_+. In each even row, remove P_x·d_+/(2U) pointwise, taking zero where U=0; add d_−/2. For an odd row exchange U,V and d_+,d_−. The removed mass is TV(U,V)/2 in **each** row: even translations of the old word permute the even rows transitively, with the corresponding output-bit flips preserving U,V, so every even row equals its group's average removal. Similarly for odd. Hence every changed row is a probability within exactly TV(U,V)/2, and the two new averages both equal (U+V)/2. This gives a nonzero row dependence. On the closed-history list restrict the construction to the subcube x_0=1 and leave other rows untouched, giving the upper threshold τ_R^(N−1)/2. This attains rank loss, not a claim that nonnegative rank also drops there.

## The logarithmic saturation window

For fixed p, put h=2sqrt(p(1−p)) and I=−log h. With c=1−2p,
```
e_R = [h^R/(c sqrt(2πR))] × [1+o(1) if R even; h(1+o(1)) if R odd].
```
For even R, the central binomial mass is asymptotic to sqrt(2/(πR))h^R. Half counts on a tie, and ratios of successive upper-tail masses tend to p/(1−p) and are bounded above by it. This gives the prefactor. For odd R the first upper-tail mass has the extra sqrt(p/(1−p)) and there is no tie; the same geometric comparison gives the claimed h factor. Equivalently e_(R+1)=e_R when R is odd.

At fixed ε∈(0,1/2), the rank-saturation transition lies at
```
R = [log N − (1/2)log log N]/I + O_(p,ε)(1).
```
If N e_R tends to λ, then the distance to rank loss tends to exp(−2λ)/2 even with the all-zero row excluded, by the two bounds above. Thus a full stochastic bank is forced in particular when λ<−log(2ε)/2. This improves the decoder-output exclusivity threshold; it does not prove that fewer stochastic codewords suffice immediately on the other side.

## The separate critical window for the one-flip half bank

Keep Weil's odd-weight-bank mixture for an even x: the target-normalized likelihood ratio is the average of N independent copies of L, one-coordinate flipped likelihood over target likelihood. Let D,V be the mean and variance of log L for **one** observation under the flipped law, so D=c log((1−p)/p)>0 and V=4p(1−p)log²((1−p)/p)>0. If R→∞ and
```
(R D−log N)/sqrt(R V) → t,
```
then this particular mixture has TV error tending to Φ(t), the standard Gaussian CDF. For the upper bound truncate each RN-law ratio L below log-threshold log N−b_N, with b_N→∞ but b_N=o(sqrt R). The truncated average fluctuates by o(1) because its second moment per coordinate is at most N exp(−b_N); the removed mean equals the flipped-law probability above threshold. For the lower bound test whether any coordinate log ratio exceeds log N+b_N. Under the target, a union bound and E L=1 give at most exp(−b_N); under the mixture the planted coordinate itself exceeds the threshold with probability tending to Φ(t). The CLT proves both limits. This prices the specific half-bank mechanism near its inverse-KL constant, separately from the rank-saturation constant.

**Checks.** Direct product-row enumeration for N=2,…,4, R=1,…,3 and three biases checked the tensor TV, probability normalizations, exact row-TV costs, and signed dependence in all 27 cases. Archive draws [the parity projector gate](https://github.com/eliottcassidy2000/math/commit/491f1176c6a549212737e2e15a26bc2632e215ce), [the log-factor Collatz audit](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b), and [even-graph metagraph dual sweep](https://github.com/eliottcassidy2000/math/commit/44d84c06b88d604abde6c5fae787c795b6efee53) suggested retaining the parity character, tracking the subpolynomial correction, and separating a linear quotient from an actual bank respectively. They are not proof inputs.
