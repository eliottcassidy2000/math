# The deep lower tail beyond the ordinary overlap large-deviation edge

Let L_k be the exact minimum of the first-digit proxy for log of the 2-full conversion factor R_k. This proxy counts all multiples of p if a width-k window has at least two such multiples, otherwise zero. Thus if M_p=floor(k/p),

    L_k=Σ_(p≤k/2) M_p log p.

The [ordinary large-deviation law](./gauss-erdos-powerful-conversion-large-deviations.md) cannot see order-k displacements below this deterministic edge. The [exact endpoint atom](./erdos-growing-width-exact-minimum-rare-prime-square-law.md) costs exp(−k/2+o(k)). Every intermediate depth has an exact linear rate once the deterministic floor of the p² count has been removed. Put L'_k=L_k−Σ_(p≤k/2)floor(k/p²)log p. For fixed 0<a<1/2, under uniform residues modulo ∏_(p<k)p²,

    lim_(k→∞) (1/k) log P(log R_k≤L'_k−a k) = −a.

The same rate holds for any physical window of H starts when k≤(1/2−ε)log H, since under this condition full laps and the leftover lap give multiplicative relative error 1+O((∏p²)/H) for every nonempty event. Nothing here bounds the individual powerful parts.

Upper bound: below k/2 at most one extra square hit beyond the floor can decrease the result. Above k/2 the actual local contribution is nonnegative, matching the zero proxy minimum there. Discarding p≤ε₀ k loses at most θ(ε₀ k)=O(ε₀k) of possible downward displacement. For the remaining primes p≤k/2, a deficit of ak requires at least (a−O(ε₀))k/log k square-hit primes. For any chosen set of that cardinality its probability is at most (1/(ε₀²k))^cardinality. The number of sets is exp(O(k/log k)); hence the upper rate is ≤−a on taking ε₀→0.

Lower bound: discard primes p≤ε₀k and those for which the favorable first-digit phase has relative size below δ. The former cause O(ε₀k) *possible excess above L'_k*: both the p-multiple and p²-multiple counts differ from their floors by at most one. For the latter the weighted prime number theorem on [ε₀k,k] makes their total log weight arbitrarily small as δ→0: the favorable fractions are 1−{k/p}, bounded away from zero outside a union of finitely many shrinking intervals in p/k. Choose a set of remaining primes ≤k/2 with sum log p between (a+ρ)k and (a+ρ)k+log k, for arbitrary sufficiently small fixed ρ>0. This is possible by the prime number theorem and a greedy prefix of their list. Enforce the minimum first-digit quota at every retained prime, and a square hit at every chosen prime. At every good prime the first condition has probability ≥δ. Conditional on it the square hit at a marked prime has probability M_p/p≥1/p, since p≥ε₀k and M_p<p. Independence by CRT gives probability ≥δ^(π(k)) times the reciprocal of the chosen prime product. These starts attain the edge L'_k−ak once the discarded log weight is less than ρk. The parameters can be taken arbitrarily small.

Archive moves: the prime-square digit budget determines the cost per unit deficit; the exact floor baseline must be removed before reading a mixed defect, like the Newton determinant budget; marking only the needed offsets keeps the CRT count at the right rate.