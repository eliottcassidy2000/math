# Integer totient collisions on three scales

December 10, 2026. The [random marked collision law](erdos50_marked_totient_replica_collision_law_20261210.md) identifies all integer-order collision moments of the limiting law. Here is a transfer to actual integers, an explicit scale at which that transfer is false, and the exact ultra-fine regime. This does not assert a finite positive derivative at any point of the limiting law.

Fix k≥2 and finitely many nonzero rational residue vectors v_a as in the random model, including a nonzero rational mark for each prime dividing the modulus. For n≤X write W(n)=Σ_(p|n) −log(1−1/p) v_(p mod M). Draw N₁,…,N_k independently uniformly from {1,…,floor X}; use max mutual distance in any fixed norm. Write
    P_X(h)=Pr(max_(i,j) ||W(N_i)−W(N_j)||≤h),
    J_k=∏_p(1+(p−1)^(−k)).

## 1. Actual integers share the random model on a shrinking scale

As h=h(X) tends to zero, uniformly for
    log(1/h) ≤ [log X · log log log X]/[(k+2) log log X],
one has
    P_X(h) ~ e^(−kγ) J_k /(log(1/h))^k.
Here and below the logarithmic bounds are for sufficiently large X.

Take y=X^(1/u), u=(k+1)log log X/log log log X. The [Tenenbaum Kubilius bound](https://tenenb.perso.math.cnrs.fr/PPP/EK.pdf) gives total variation O(u^(−u)+X^(−1/2)) between small-prime divisibility of one uniform integer and independent Bernoullis of parameters 1/p for p≤y (take the indicator image of the joint valuation law; see also [Gorodetsky's introduction](https://doi.org/10.1007/s10476-026-00178-w)). Tensorization contributes at most k times that bound. Since u log u=(k+1+o(1))log log X, this is o((log X)^(−k)). Rounding X to an integer does not affect the bound.

For an actual integer there are at most u prime factors above y, so its omitted tail norm is O(u/y) uniformly, which is o(h) in the stated regime with large slack. The random omitted tail has mean norm O(1/y), so the probability it is larger than h/10 in any copy is O_k(1/(hy))=o((log X)^(−k)). Compare the truncated events to the full independent events at h/2 and 2h. Both give the same leading term by the random collision law, while the approximation errors are smaller than its mass throughout the claimed regime.

## 2. At fixed polynomial scales the independent coefficient can be too small

For every fixed 0<a<1,
    liminf_(X→∞) (a log X)^k P_X(X^(−a)) ≥ a^k J_k.
For a>e^(−γ) this lower bound alone rules out the independent-model coefficient e^(−kγ)J_k at h=X^(−a). No upper bound matching the displayed lower bound at fixed a is claimed.

Fix a small-prime ceiling Q. For each possible subset S of primes at most Q, construct samples n=g p with prime support of g exactly S and p>X^a(log X)^2. First restrict g to any fixed finite list; these choices give disjoint samples for each g and S, since p is the unique prime above Q. The vectors from a common S have exactly the same small-prime part and the single large-prime vectors each have norm O(1/(X^a(log X)^2)). Thus any k such samples from a common S collide. For fixed g, the prime number theorem gives (1+o(1))X/(g log X) choices: the lower cutoff removes o(X/log X). The k-copy contribution, after scaling by (log X)^k, is at least (Σ_g 1/g)^k. Enlarge the finite list of g, which recovers ∏_(p∈S)(p−1)^(−1), and then sum over S before letting Q grow. This yields J_k. The gain over the random coefficient comes from a deterministic family with one large prime in each sample, not from an assertion that all close samples are of that form.

## 3. At ultra-fine scale, equality of radicals gives an exact asymptotic

Choose a positive integer D clearing all direction denominators, and let B=max |D(v_a)_j| over all marks and coordinates. If 0<h<1/(D X^(2B)), then
    P_X(h) ~ K_k X^(1−k),
    K_k = (1/ζ(2)) Σ_(m₁,…,m_k≥1) [1/max_i m_i] ∏_(p|m₁···m_k) 1/(p+1).
For a norm other than the coordinate maximum, multiply the cutoff by any fixed c>0 such that ||z||≥c max_j|z_j|. In the unmarked scalar case D=B=1, so h<X⁻² suffices.

Indeed exp(D W_j(n)) is rational with numerator and denominator at most X^B: it is a product of (p/(p−1)) to integer powers of absolute value at most B. Distinct values in one coordinate have log separation at least X^(−2B), since the two cross-products are distinct integers at most X^(2B) and |log U−log V|≥|U−V|/max(U,V). Thus at this scale a close pair must have equal marked vector. The largest differing prime gives injectivity on finite prime supports as before, so all samples must have one common radical r.

For every k-tuple with common radical write n_i=r m_i, where r is squarefree, divisible by T=rad(m₁···m_k), and r≤X/max m_i. For fixed m_i, the number of such r divided by X tends to the summand in K_k, since the natural density of squarefree multiples of squarefree T is ζ(2)^−1∏_(p|T)1/(p+1) (elementary squarefree inclusion-exclusion). The same normalized count is bounded above by 1/(T max m_i). This is summable: replace 1/max m_i by (m₁···m_k)^(-1/k), and factor the sum over primes. The local factor is
    1 + [ (1−p^(−1/k))^(−k)−1 ]/p = 1+O_k(p^(−1−1/k)).
Dominated convergence proves exactly the displayed asymptotic. Thus the ultra-fine collision law is independent of the choice of nonzero rational marks, although the largest scale where this equality-only behavior holds can depend on the marks.
