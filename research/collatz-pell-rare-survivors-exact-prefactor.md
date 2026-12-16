# The rare-survivor prefactor for square-marked Pell banks

The [sharp-tail theorem](https://github.com/eliottcassidy2000/math/blob/d58a785f59110bd501aee64fb539b41357a0cc77/research/collatz-square-marked-pell-transition-sharp-tails.md) gives the right order for rare survivors below the [growing-rung transition](https://github.com/eliottcassidy2000/math/blob/cd30140db3001ec4a766e54a9c7b57146ea967e0/research/collatz-square-marked-pell-ladder-first-drop-phase.md). There is also an explicit, rapidly convergent prefactor. It keeps the discrete endpoint phase and the clearance of the *reversed* continuation, rather than counting only the binomial endpoint. Both length-32 joins stay fixed.

Write c=log₂3, A=(2k+1)c−(3k+3), and let r be the number of extra shortcuts. Assume A/r belongs to a fixed compact subinterval of (0,1−c/2). Use complete banks sufficiently high that the coefficient test equals the genuine first-drop test. Let K count the odd bits in the query (fair binomial), and put
```
p_r=(1−A/r)/c,    q_r=(1−p_r)/p_r,
b_r=floor(r p_r)+1,    δ_r=A+c b_r−r.
```
Here δ_r∈(0,c], and K=b_r is the smallest odd count compatible with strict survival at the endpoint. Let G_p(x)=Pr(max over t≥0 of S_t < x), for a walk with increments c−1 with probability p and −1 with probability 1−p, S_0=0. For every x>0 this is an ordinary infinite-walk clearance probability. In this use p belongs to a compact subset of (1/2,1/c), so the walk has negative mean uniformly.

The survivor fraction, uniformly in the specified range, is
```
Pr(K=b_r) · [ Σ_(j≥0) q_r^j G_(p_r)(δ_r+cj) + O((log r)^2/r) ].
```
In particular the expression retains the exact fractional phase even when a limiting δ happens to be a reachable walk height. Do not replace the strict comparison by a weak one at a limiting phase. As a numerical procedure for the prefactor, truncate both j and t: each tail costs an exponentially small absolute error on these compact parameter ranges.

## Proof

On a word with K=b_r+j, its final displacement in the gain convention is cK−r, so its final clearance is x=δ_r+cj. To survive every prefix the maximum of its reversed suffix sums must be strictly smaller than x. This is an exact equivalence: the reversed t-step sum is the final displacement minus the displacement at time r−t. Conditional on K, the reversed bits are a uniform permutation of K ones and r−K zeros.

There is a fixed small λ>0 and η<1 such that the moment of exp(λ gain) is at most η for a Bernoulli bit of mean p when p stays within a small fixed neighborhood of the allowed p_r. The same bound to the t-th power holds for a fixed length-t draw without replacement from such a population. Indeed expand (1+w)^Z for w=e^(λc)−1≥0 and Z the number of ones drawn: a specified subset of l draw sites is all ones with probability (K)_l/(r)_l≤(K/r)^l. Multiply the resulting Bernoulli bound by e^(−λt). Therefore the probability that any reversed sum at time t>T reaches x≥0 is O(η^T), uniformly. This holds also for the iid walk in G_p.

Couple the first T bits sampled without replacement with T draws with replacement from the population, by resampling only when an index repeats. The error is O(T²/r). The with-replacement draws are iid with mean K/r, and can be coupled to iid mean p_r with error O(T(j+1)/r). Thus for j≤C log r and T a sufficiently large constant times log r the survival conditional on K=b_r+j is
```
G_(p_r)(δ_r+cj) + O((log r)^2/r),
```
uniformly in the threshold, including near any jump. The binomial mass ratios from K=b_r are uniformly bounded by powers of a constant less than 1, since b_r/r stays bounded above 1/2. For j=O(log r), their product differs from q_r^j by O(q_r^j (j+1)^2/r), by expanding each exact successive ratio (r−K)/(K+1) around q_r. Terms with j>C log r contribute O(r^−2) for a suitable constant C, in both sums. Summing the conditional comparison proves the formula.

For a finite sanity check on the sign convention, consider a continuation 011 with A=1/2. Its final gain 2c−3 is positive, but the very first even step drops through the boundary. Reversing gives gains c−1,c−1,−1; their maximum 2c−2 exceeds the final clearance A+2c−3. The endpoint alone would have kept that word. No assertion about a particular Pell seed or about universal Collatz follows.
