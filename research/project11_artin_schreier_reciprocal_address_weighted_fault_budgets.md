# Exact weighted-trace fault prices for Artin–Schreier reciprocal addresses

Let p be prime, R=Z_p, f(X)=X^p−X−1, and z a root in the unramified degree-p extension. The input is one of the p marked reciprocals x_s=1/(z−[s]), s∈F_p, where [s] is its Teichmüller lift. A query applies a chosen R-linear trace-one retraction to x_s and reports one scalar at the stated precision. This is an address-observer model, not a claim that an arbitrary fourth-face residual is one of these reciprocals. It uses the [exact reciprocal selectors](https://github.com/eliottcassidy2000/math/blob/a34ad6a3624d9d439b252816fe500cdf239799ab/research/project11_witt_weighted_trace_sharp_moment_reciprocal_budget.md) and differs from a named raw-coordinate query.

## Which scalar response words are available?

At first precision and odd p the response word r=(r_s) ranges over **exactly** the affine hyperplane Σ_s r_s=−1. Necessity follows by the logarithmic derivative of X^p−X at z modulo p. Sufficiency follows by taking a linear combination of the selector evaluations indexed by α∈F_p: evaluation at [α] of the power-basis representative sends x_s to −1 when s=α and to zero otherwise modulo p. The selector coefficients are −r_s and add to one. Any integral coefficient lifts with sum exactly one give an actual trace-one retraction.

Consequently one first-digit read cannot identify the address for odd p: a permutation of all p answers would have sum zero. For any specified pair of addresses there is a read with that pair as its only collision: choose a multiset obtained from the p possible answers by dropping t and doubling t−1; its sum is −1. Assign the double value to the desired pair and all other values distinctly.

## Exact budgets for odd p, including adaptive lower bounds

| Goal | p=3 | p≥5 |
| --- | ---: | ---: |
| No fault | 2 | 2 |
| One erasure | 3 | 3 |
| One wrong reply | 5 | 4 |

All upper bounds are fixed banks. Use different colliding pairs at successive addresses. Two distinct pairs give minimum distance at least one, three distinct pairs give distance at least two, and four distinct pairs give distance at least three. If p=3 and distance three is needed, use the three possible pairs with multiplicities 2,2,1.

No read can resolve one erasure in two total queries, since the first may be erased and then a single read cannot identify all labels. For one wrong reply and p≥5, the first query has some collision pair. On that common truthful first reply both labels have the full lie left, and two further queries cannot separate them (splice the first answer from one label and the last answer from the other). At p=3 every possible query has exactly two truthful symbols, with one pair and one singleton. On the first answer shared by the pair there are two labels with one lie available and the singleton with its lie already spent. For each subsequent query, restrict the adversarial answers to its two truthful symbols across the three labels; only this restricted adversary is needed. In three remaining queries, the two untouched labels each need four distinct transcripts and the already-spent label needs one, for nine total in eight available binary leaves. Thus four total queries fail even adaptively.

## One extra Witt digit changes the clean price

Modulo p² choose the coefficients of the exact selectors so that their sum is one, and their response residues have just one collision pair. If that pair still collides modulo p², add p to one corresponding coefficient and subtract p from a third coefficient. The exact selector values on their own addresses are units, so this breaks the one collision without altering any first-digit value. Thus one mod-p² scalar identifies all addresses for odd p; with repetitions, two or three reads suffice and are necessary for one erasure or one wrong reply respectively. At p=2 a first-digit word may already be injective.

This is a small instance where trace-one normalization, rather than entropy or the number of available scalars, creates the last ambiguity. None of these prices says the normalized donor's actual defect is a simple reciprocal.
