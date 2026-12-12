# Rule 30's Markov mask budget, and the first memory length that defeats endpoint decoding

2026-12-12. Continue [Euler's binary Markov extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797050211673619) and [the biased iid reward law](kaczynski_rule30_biased_optimal_literal_reads_fluctuation_20261212.md). The observation is one adjacent-OR characteristic mask followed by literal input reads, not the two-mask inverse. All transition probabilities used below are strictly between 0 and 1.

## First-order Markov: exact gap law, ring transform and fluctuations

Let a=P(1|0), b=P(0|1), c=1−b and d=1−a. The posterior of each free interval between forced ones is the independent-set law with fugacity λ=ab/c²: an isolated hidden zero replaces two 1→1 steps by 1→0→1. Complementing the known endpoint proof, this observation also supplies an exact **regenerative** model. Each zero edge pins two consecutive zeros. The suffix after its second zero starts from the same one-bit Markov state, even at overlapping zero edges; thus successive marked gaps and their conditional decoding rewards are iid.

As before let R_n(u) be the total weight of length-n path configurations with query-count mark u under the endpoint policy, and
```
 F(z,u)= (1+uλz)/(1−uz−uλz²).
```
A return of length 1 is one 0→0 step, length 3 is walking 100 from the reset state, and a return of length n+4 contains n free sites between two forced ones, then the last two fixed zeros. Therefore the exact joint transform of length L and cost R is
```
        G(z,u)=d z + ab d z³ + ab d c z⁴ F(cz,u).
```
In particular E L=(a+b)/(bd) and the expected optimal read density simplifies to
```
              μ = a/(a+b) · [c²+ab(1+c)] .
```
Indeed F_u(c,1)=[ab/c+c+ab]/(bd)² and E R=abdc F_u(c,1). This is equivalent to the local six-site subtraction in Euler's note. The exact normal variance is E[(R−μL)²]/E L with all moments from the displayed rational transform. It is positive because a unit-length zero-cost gap occurs with positive probability. Standard renewal-reward convergence applies since the gap length has an exponential tail. The same limit holds on a finite line segment read as a ring: all changed costs lie in the tight, exponentially bounded gaps at the cut.

For a second distinction, define the cyclic Markov law on width w by weights ∏ P(x_i,x_(i+1)) normalized by tr(P^w)=1+(1−a−b)^w. This is not exactly the cut-stationary law at finite w. For w≥4 its exact read-count PGF is
```
 ([z^w] zG_z(z,u)/(1−G(z,u))
        + c^w u (R_(w−1)(u)+λR_(w−3)(u))) / tr(P^w).
```
The cyclic zero-marking proof is unchanged, now with transition probabilities around the ring. In the all-one mask the isolated zeros replace two c steps each, so the extra term uses c^w and exactly the same first-query recurrence. Exact enumeration checked 54 ring PGFs across three asymmetric chains, six widths and three cost weights. For every real u>0 the dominant root ρ(u) of G(ρ(u),u)=1 is simple and lies strictly before the path-transform pole; the gap support is aperiodic. Thus the cyclic log moment generating function per site converges to −log ρ(exp(t)) for every real t. In particular the finite law determines both mean fluctuations and exponential tilts without assuming a later Rule 30 row has the same Markov distribution.

## Order two is the first memory length where an interior read can win

Use a stationary, positive second-order binary chain with transition parameters
```
  A=P(1|00),  B=P(1|01),  C=P(1|10),  D=P(1|11).
```
For a free interval of length three, the left two-bit context is 01 and the next two fixed bits on the right are 10. Removing factors common to all assignments, its five possible hidden-zero configurations have weights
```
       empty:  B D³(1−D)
       first or last alone: (1−B) C B D(1−D)  (weight w₁ each)
       middle alone: B² C(1−D)²                  (weight w₂)
       first and last: (1−B)³ C²                  (weight w₁₃).
```
These are simply the five products of transition weights between the fixed contexts. Nothing in the outside mask changes their relative probabilities since the contexts are pinned. Let Z be their sum. Querying the middle first has weighted saving 2w₂ against reading all three sites: a hidden zero there pins both endpoints. Querying either endpoint first saves w₁+w₁₃+max(w₁,w₂), since it pins the neighbor if occupied and otherwise leaves one adjacent pair. Thus the middle strictly wins **iff w₂>w₁+w₁₃**.

For the literal stationary chain A=C=D=1/2, B=3/4, the five weights in units of 1/256 are 12,6,18,6,1. The optimum is to query the middle, with expected cost 93/43 instead of 104/43 for the best endpoint-first strategy. Such a free interval has positive probability. Combined with the first-order theorem, this proves that memory two is the least homogeneous Markov order allowing a strict interior advantage, not just that arbitrary spatial biases can spoil endpoint decoding.

There is a useful surviving order-two subclass. If B=D, any transition out of a current one is independent of its earlier bit, and a transition out of a current zero inside the free interval must take 10→01. Thus on every free interval the only effect of adding an isolated zero is the constant factor C(1−D)/D², even when A≠C, so the endpoint theorem remains exact. We do not classify all order-two chains with endpoint optimality at every length.
