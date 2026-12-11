# Erdős 50: a subexponentially earlier first-entrance cutoff

2026-12-11. Work with the Bernoulli prime product X=∏_(p selected)(1−1/p), with independent selection probability 1/p. Let x₀=3/4, and assume its distribution function has a finite derivative there. Let I=[a,b] have width H, with b−x₀=O(H), and let p_entry be the selected prime at the first prefix product at or below b. There exists κ>0, independent of H, such that

    P(X∈I and p_entry ≥ exp(−κ sqrt(log(1/H)))/H) = o(H).

If the derivative is positive, this is a conditional probability tending to zero on a landing. The finite-prefix law cut off at Y=exp(−κ sqrt(log(1/H)))/H must therefore already have the same tangent at x₀. This strengthens the logarithmic cutoff but does not rule out a finite positive derivative.

The change from the earlier vacancy-and-Markov argument is to smooth on **one selected prime**: integrate a sum over possible marked primes against one common untouched continuation. There is no need to assume that the selected prime was the only one in its band.

## 1. Stop at an overshoot band and compare identical cylinders

Write L=log(1/H). Fix t≥H with t≤H exp(κ₀ sqrt(L)), for κ₀ chosen small later. Stop at the first prefix in (b+t,b+2t] whenever this happens. These prefixes are disjoint cylinders; their last selected prime P can be arbitrary. From a stopped value x, terminal landing in I is impossible if a further selected prime not exceeding c₀/t occurs, for a fixed sufficiently small c₀>0: its single downward step would cross below a. Keep the necessary vacancy through R=max(P,c₀/t).

The total mass of the stopped cylinders with that vacancy is O(t). In fact within each such packet, the expected loss after R is bounded by x Σ_(p>R) 1/p²=O(t/L). With probability 1−O(1/L) the terminal value thus lies within O(t) of x, in a common companion interval of width O(t) around x₀. The derivative bounds its full-law mass by O(t). This aggregates the stopped weights without a count of the individual prefixes, as in the [union-of-slits transport](shannon_erdos50_union_slit_transport_and_local_null_sets_20261211.md).

## 2. Uniform probability of landing from one vacant packet

Given the packet, write Z for its terminal continuation. Put B=C sqrt(L)/log L for a sufficiently large constant C. Call primes between R and B/t the smoothing range; if empty there is only the tail case.

For a prime q in that range, by independence the conditional event that q is selected and Z∈I has probability

    (1/(q−1)) E[ 1_(q not selected) 1_(Z(1−1/q)∈I) ].

This is the exact change from the q-absent configuration to the q-present one. Drop the absence indicator, sum over q, and interchange sum and expectation. For each fixed continuation value y=Z, the candidate primes now satisfy y(1−1/q)∈I. Their reciprocal-weight sum is at most

    O(H B/(t L) + exp(−c₁ sqrt(L)))

uniformly in y and the cutoff R. Indeed the candidates form an interval within [c₀/t,B/t], and if it is nonempty y is bounded above and below by positive constants. The continuous main term is obtained by substituting z=y(1−1/q) in ∫dq/(q log q); its integrand becomes q/(y log q), at most O(B/(tL)), on an interval in z of length ≤H. Partial summation with the [exponential-error prime number theorem](https://arxiv.org/abs/2204.01980) gives the uniform remainder: the log-prime scale is L+O(sqrt(L)), and the ratio of the outer q endpoints is polynomial in L. The harmless endpoint weights O(t) can be absorbed. This bound handles **any number** of selected primes in the smoothing range.

If none of those primes is selected, a landing requires a loss at least t from primes exceeding B/t. The log-free sum S=Σ_(p>B/t) 1_(p selected)/p bounds the relative multiplicative loss, so landing requires S≥c₂t for a fixed c₂>0. At λ=sqrt(L)/t,
    log E exp(λ S) ≤ λ exp(λt/B) Σ_(p>B/t) 1/p²
                  ≪ (sqrt(L)/B) L^(1/C−1)=o(1)
for C>2. This uses exp(u)−1≤u exp(u) and the reciprocal-square prime tail. Chernoff gives O(exp(−c₂ sqrt(L))). Independence makes this valid also conditioned on the absence of the smoothing primes. Combining the two cases, and shrinking c_* if necessary, the conditional landing bound is
    O(H B/(t L) + exp(−c_* sqrt(L))).

Multiplying by the O(t) total vacant-packet mass gives O(H B/L + t exp(−c_* sqrt(L))) per dyadic band. Sum over O(sqrt(L)) bands with H≤t≤const·H exp(κ₀ sqrt(L)); the first term totals O(H/log L), and the second is o(H) for κ₀<c_*. This removes the entire moderate-overshoot range.

For completeness the overshoots below H cost o(H) as well, by the earlier slit argument. With fixed η>0, on bands ηH≤t≤H the necessary vacancy is through c/H, and the expected subsequent loss O(H/L) gives o(H) by Markov after comparing the same packets to an O(H) companion interval. For 0<x−b<ηH stop at the first such prefix and compare vacancy through max(P,c/H) to vacancy through max(P,1/(ηH)). The ratio is bounded below uniformly by Mertens, and the latter vacancy puts nearly all such mass within O(ηH) of b. A finite derivative bounds that slit by O(ηH)+o(H). Let η go to zero. This proof also works if a later parent, rather than the stopped one, is the predecessor of the entry.

If p_entry is at least exp(−κ sqrt(L))/H, its predecessor lies above b by at most the entry drop x/p_entry≤H exp(κ sqrt(L)). That predecessor is within one of the discarded bands (including endpoint choices), proving the claim for any small enough κ<κ₀.

## 3. Consequence for the finite-prefix tangent

Let X_Y keep only primes through Y=exp(−κ sqrt(L))/H. The tail is small in probability even though its **mean** drop need not be o(H). The probability of any selected prime in (Y,1/H] is O(1/sqrt(L)) by the reciprocal-prime sum; beyond 1/H the expected drop is O(H/L). These bounds are independent of the values of the prefix, so the remaining drop is o_P(H) uniformly conditional on a given prefix.

On a full-law landing, except for o(H) probability from the entry bound, the prefix has entered at or before Y and its value X_Y is still in I (it lies between the terminal value and the first entrance value). Conversely P(X_Y∈I) times 1−o(1) is bounded by the full-law probability of the interval enlarged downward by εH, for any fixed ε>0, by the uniform tail estimate. Dividing by H, using the derivative and then letting ε→0 proves the same rescaled Lebesgue tangent for X_Y. The argument applies to each fixed rescaled interval near x₀, reducing κ slightly to absorb constant width changes. The finite-prefix anti-concentration question remains.

## Dictionary

The [thin-parent formula](kaczynski_erdos50_thin_parent_boundary_log_crossover_20261211.md) is a one-next-prime calculation conditioned on a specified parent. This argument keeps the exact present/absent mark but smooths over **one of potentially many** future primes; the case without any smoothing prime is a genuine small-jump deviation. Compare the recent [sparse CRT Poisson calibration](riemann_sparse_crt_critical_depth_crossover_poisson_tv_20261211.md): a local certificate of entry or matching does not itself give the law, and the separately controlled residual determines the final error.
