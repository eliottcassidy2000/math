# The full weighted half-gap wheel limit is a rational-state matcher

[Euclid's fixed-wheel frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/4edc52fc179ef55b1db82f6c8edfe275195b29e2/abstract-concepts/half-gap-wheel-defect-frontier-four-state-lap-transfer.md) uses a finite max-plus transfer. [Littlewood's marked Poisson limit](https://github.com/eliottcassidy2000/math/blob/d686a99094669466eafe37b95a6c6fb37913b52a/research/littlewood-gilbreath-growing-wheel-marked-poisson-clock.md) gives the zero-defect speed as the wheel grows. The two combine at **every** defect penalty, using exact state pruning rather than assuming the greedy maximizer remains optimal.

For a fixed periodic half-gap parity target of period p, choose a subsequence of eligible sites and score k−λe for k selected sites and e mismatching consecutive half-gaps. There is an immaterial convention of a virtual first predecessor, whose phase and color can be chosen freely. Normalize the optimum per unit length by the wheel eligible-site density, taking the long-run limit **first at each fixed wheel**. Then as the wheel grows the normalized support function converges to the expected optimum per input letter for an IID fair binary stream. At rational λ the limiting support function is rational and exactly computable by a finite Markov chain. This determines the whole convex tradeoff by supporting lines, not just its first segment. For the alternating target:
    
| penalty λ | limiting reward per eligible site |
|---:|---:|
| 0 | 1 |
| 1/2 | 789/988 |
| 1 | 229/340 |
| 2 or more | 1/2 |

At λ=1 the equal-penalty optimum uses an exact forty-state recurrent chain. Choosing all sites or insisting on no defects each gives only 1/2 at this penalty. The chain allows dropping named sites while retaining phase; that distinction is responsible for the larger value.

## Bounded seam error

For integer weights A>0,B≥0, score selected sites by A and charge B per mismatch. State = previous mod-4 color and next target phase. A word updates the 2p scores by skipping or retaining each letter. Let M(w) be the maximum with free initial and final states. Starting instead in any particular state costs at most **C=(p−1)A+B**: copy a free optimum after discarding at most p−1 initial chosen letters until the next phases agree. The first retained letter may see a different previous color, costing at most B more; after that the copies coincide. Thus
`M(u)+M(v)−C ≤ M(uv) ≤ M(u)+M(v)`.
The same inequality gives the IID finite-block bounds `(E M_n−C)/n ≤ limit ≤ E M_n/n`.

Below the present best score minus C, a state can be erased without changing the optimum on **any future continuation**: copy its future selections from the current best state with seam loss at most C. Induction justifies erasing simultaneously after every letter. After subtracting the running best score, the finite alphabet is the integers from −C to 0 plus the erased symbol. Fair random input therefore gives a finite Markov chain with integer rewards. Rational stationary/Cesàro reward follows by solving finite rational linear equations, including class-entry probabilities if needed. At the listed penalties the exact replay uses one recurrent communicating class. Convexity in λ and the bound e≤k≤number of letters make the support functions 1-Lipschitz, so the rational algorithm determines all real penalties as well.

## Spatial wheel transfer and arithmetic scope

Write ρ for the wheel eligible density. As in Littlewood's proof, average length-H blocks over all spatial starts modulo the period. The seam bound gives `|H·R_y−E M(block)|≤C` for the optimal long-run weighted rate R_y; arbitrary origins share that rate since discarding a fixed segment only changes a bounded prefix and starting state. On H=floor(L/ρ), the marked Poisson theorem turns E M(block) into the IID-word expectation at Poisson(L) length. The expectation passes to the limit because the score is between zero and A times the count and the normalized windows have bounded second moments. After division by L send L to infinity: the seam cost is at most C/L, and Poisson length and fixed length give the same limit since appending k letters changes the free optimum by at most Ak.

There is also an explicit conditional prime version: if a random translate in [X,2X] has the corresponding fair marked Poisson limit on windows of length floor(L log X), with uniformly bounded second moments at each fixed L, the same optimized subsequence score on [X,2X], normalized by X/log X, tends to this support function. Average shifted deterministic block partitions, apply the same C per seam, and discard end windows of length O(log X) at cost O(log X) before sending L to infinity. This hypothesis concerns marked prime short intervals, not just the uncolored count. The conclusion is about selection over a long interval, not a maximum run length or the integer Gilbreath leading wall.

## Alternating endpoint and strict mixed regime

For λ≥2, the [two-deletions repair](https://github.com/eliottcassidy2000/abstract-structures/blob/565c7aef073d9f843bb738493d7296567c9c0091/research/gilbreath-alternating-half-gap-endpoint-defect-repair-sharp.md) or the [self-converse suffix flip bound](https://github.com/eliottcassidy2000/abstract-structures/blob/5abea816775ab4ab5d665d67216bdf7decd29ce2/abstract-concepts/gilbreath-half-gap-flip-self-converse-matcher.md) dominates every candidate by an error-free one, up to a harmless endpoint. The zero-defect fair-letter speed is 1/2. [Littlewood's first-segment construction](https://github.com/eliottcassidy2000/math/blob/5738bdcd804371be4abc50d027cf5b540a5ba272/research/littlewood-gilbreath-alternating-wheel-first-defect-edge-marked-limit.md) implies the weighted score is strictly above 1/2 for every λ<2.

It is also strictly above the take-all baseline 1−λ/2 for every λ>0. For a disjoint fixed block, prescribe two length-L runs of half-gap bits, each entirely wrong for one of the two alternating phases. Thus one run is all wrong regardless of the incoming phase. In that run, delete the first and last internal vertices. Two pairs of gaps merge and the L−4 unchanged middle gaps become correct, since the phase between the deletions flips. At least L−2 defects disappear, while the loss is just two selected sites. The final color and phase are unchanged. Take L≥5 with λ(L−2)>2; the favorable marked block occurs with positive IID probability for every phase. Independent disjoint blocks give strictly positive average improvement. This is a distribution-level benchmark; it does not show that the optimum is a run of actual consecutive primes.

[Exact integer replay](gauss-gilbreath-weighted-growing-wheel-markov-replay.js).
