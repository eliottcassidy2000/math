# The exact maximum and minimum conversion atoms live on different exponential scales

The [Gaussian law](https://github.com/eliottcassidy2000/math/blob/e2abe13819ebb6a24773624e08344b0b8b4c3261/research/erdos-powerful-block-growing-width-typical-gaussian-seam.md) and concurrent [order-k deviation law](https://github.com/eliottcassidy2000/math/blob/cb4279e60ec73867324937eae07faf36e1cdceba/research/gauss-erdos-powerful-conversion-large-deviations.md) describe the interior. At the *exact extremizers* there is an asymmetry. For uniform starts on the CRT period of the k-term conversion factor C=Q_k/P_k,
```
P(C=max C) = exp(−(J+o(1)) k/log k),
P(C=min C) = exp(−(1/2+o(1)) k),
J = log 2 + ∫_0^(1/2) −log({1/x}) dx.
```
Values at exact integer reciprocals are immaterial in the integral. This concerns the overlap factor, not the conjectured powerful-part upper bound.

## Exact local probabilities

The events factor by prime, since maximizing (minimizing) a sum forces each independent summand to maximize (minimize). Ignore p≤k^(3/4): a nonzero local probability is at least p^(-2), so their total log contribution is o(k/log k). For larger primes put x=p/k and q={1/x}. The number c of p-multiples is floor(1/x)+Bernoulli(q). Conditional on c, their consecutive quotients contain one p-divisible term with probability c/p, and otherwise none, since c<p in this range.

For x≤1/2, the maximum requires c=ceil(1/x) and no p² hit; its probability is q(1−ceil(1/x)/p) if q≠0, and 1−c/p if q=0. The minimum requires c=floor(1/x) and a p² hit; its probability is (1−q)floor(1/x)/p. For x>1/2 the maximum requires two hits and no p² hit, of probability (1/x−1)(1−2/p); the minimum requires just one hit, of probability 2−1/x. All the extra no-p² factors collectively have negligible logarithm since Σ_(p>k^(3/4)) k/p²=O(k^(1/4)).

## Upper atom: uniform integrability at a sawtooth

By the PNT the normalized log probability on any compact set avoiding the sawtooth jump points converges to the integral. The logarithmic singularities need a separate bound; using only weak convergence would be insufficient. On a dyadic prime block P≤p≤2P, with P≥k^(3/4), each condition 0<{k/p}<δ cuts out O(k/P+1) intervals, each of length O(δ P²/k). An individual interval can be enlarged to that scale before using the [Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/mvmffv.pdf#page=6), in its ordinary short-interval form, so for k^(-1/4)≤δ≤1/2 the total prime count is O(δ P/log k). The same bound holds for the one singular branch 0<k/p−1<δ above k/2. The few exact integer hits can be omitted (q=0 then has no logarithmic loss).

By dyadic slicing in δ, the contribution of probabilities below fixed δ to the scaled log moment is O(δ log(1/δ)), uniformly as k grows: below k^(-1/4) use the count at the cutoff and the worst log loss O(log k). This proves convergence to J; the elementary integral of −log(1/x−1) from 1/2 to 1 is log 2.

## Lower atom: the missing p² hit prices half the primes

On any fixed band ε<p/k<1/2 away from the finitely many jump points, dividing each negative log probability by log k gives 1+o(1), because the minimizing residue must contain a p² hit. Above 1/2 the same normalized quantity tends to zero away from the jump. The normalized quantity is bounded by two everywhere (each nonempty event contains one residue modulo p²). Cut out narrow neighborhoods of the jumps and then let ε go to zero, applying the PNT. The integral of the limiting step function is 1/2. The minimum ratio can therefore be far rarer than the maximum even though both are obtained by independent local optimizing choices.

## Transfer and a useful distinction

If a window contains N consecutive starts and the period is R, every residue occurs N/R+O(1) times. Summing only over the desired residue set gives **relative** error O(R/N) for *every nonempty event*, without comparing its probability to the additive total variation error. Thus both exact atom estimates hold in actual windows with k≤(1/2−ε)log N, including at the rarer lower atom. This relative observation is specific to a full periodic address bank, not a claim about the empirical powerful parts themselves.
