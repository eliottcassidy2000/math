# A one-bit defect cannot describe the sharp-onset anti-Hadamard bank

The [one-bit gap law for addition chains](https://github.com/eliottcassidy2000/math/blob/0396236d827d0ceab3b526be4454d1408de06d37/research/singleton-shared-alternating-verifier-one-bit-defect.md) does not extend to the [sharp-onset one-chamber anti-Hadamard construction](https://github.com/eliottcassidy2000/math/blob/7f14489c0667bfb112e0e12c050ce1f278a3caa2/research/riemann-singleton-multicover-superexponential-onset.md#sharp-leading-coefficient-one-chamber-per-variable). For that bank, write P=n+5 and let q be its smaller exact generator. For every fixed epsilon>0, a proportion 1-o(1) of levels 1≤k<q require more than P^(1/2−epsilon) extra probes. Conversely every level in every slope-two bank with O(P) supports needs at most O(sqrt(P log P)) extras. Thus the exponent of the worst defect in this sharp-onset construction is exactly 1/2.

## Counting near-exact error patterns

Choose the column v=B^-1 e_j to contain a globally largest absolute inverse entry, denoted H. Then q=max(V_+,V_-+1) satisfies H≤q≤nH+1 and log q=(1/2+o(1))P log P. The construction has nonnegative coordinates z,t,s,w_+,w_-, and one balancing coordinate located in the lighter chamber at exact cost.

Suppose a cover of demand k<q has total 2k+d. Each of the complementary support pairs has both side sums in [k,k+d], including the reference chamber pair. Consequently the n row errors and the two slack-copy errors all lie in [-d,d]. Fix these n+2 signed integers, the excess d, and the excess a∈[0,d] of the reference chamber. There are at most (2d+1)^(n+2)(d+1) such specifications for fixed d.

Given the row errors e, put u=t+s. The matrix equations now pin
```
z = |v| u + D B^(-1) e
```
where D is the diagonal of the original column signs. In the coordinate with |v_i|=H the error term has absolute value at most ndH, by the choice of H. That same coordinate of z is between zero and the total 2k+d. Hence u≤nd+(2q+d)/H=O(P(d+1)). Both t and s are nonnegative and sum to u, so there are O(P²(d+1)²) possible integer pairs. Once chosen, all coordinates except the balancer are fixed, since the two slack-copy errors pin w_+,w_-. The chamber without the balancing coordinate has known weight and its excess over k is already specified (a or d-a), so it determines k. Thus the number of possible k<q at excess at most D_0 is bounded by
```
O(P² (D_0+1)^4 (2D_0+1)^(n+2)).
```
For D_0=floor(P^(1/2−epsilon)) this is o(q). The argument uses integer errors of the actual complementary supports, not feasibility of a continuous perturbation. For epsilon≥1/2 the conclusion follows from the same bound with a fixed constant excess.

## Square-root upper bound by rounding once

Let x be any optimal fractional one-cover of total weight 2. For demand k, take (k+u)x, where u is a sufficiently large constant times sqrt(P log(P+2)). Independently round each coordinate to one of its two neighboring integers, preserving its expectation. Each support sum has expectation at least k+u and is a sum of at most P independent rounding errors of range at most one. The total has expectation 2(k+u) and the same type of error. The elementary bounded-variable exponential bound makes each support failure, and the event that the total exceeds 2(k+u)+u, have probability at most exp(-2u²/P); this follows by the exponential-moment bound exp(t²/8) for a centered variable of range one. A union bound over O(P) supports plus the total shows there is a successful rounding. Hence B(k)≤2k+3u, uniformly in k and in the sizes of the coordinates.

The long onset and the gap size are therefore distinct phenomena. Short triangular recurrences can have a one-bit gap at every missing level; the large inverse in the extremal onset bank leaves far too few small-error patterns to cover its first q demand levels. This counts repeatable singleton probes, not fixed cellular-automaton offsets.

## Matching square-root constants in order of magnitude

Both bounds can be made genuine constant multiples of sqrt(P), without the exponent notation or logarithmic loss.

For the lower bound use the quantitative [Alon–Vũ normalization](https://web.math.princeton.edu/~nalon/PDFS/av1.pdf#page=7): the inverse entry is at least exp((1/2)n log n-O(n)). The binary block gluing loses only O(n) in the logarithm, so for the construction above q≥(c sqrt(P))^P for some absolute c>0 and all sufficiently large P. Choose a sufficiently small absolute eta>0. With D_0=floor(eta sqrt(P)), the count O(P²(D_0+1)^4(2D_0+1)^(n+2)) is o(q), since n+2=P-3 and 2eta<c. Thus almost every level 1≤k<q actually needs at least eta sqrt(P) extras.

For the upper bound append the all-ones row to the support matrix. [Spencer's six-standard-deviations theorem](https://doi.org/10.2307/2000258) gives a signing discrepancy U=O(sqrt(P)) on **every** subset of columns: simply restrict the rows to that subset and pad the numbers of columns and sets with empty elements or empty sets to their common O(P) size. This yields fractional-coordinate rounding to within U in every row by dyadic peeling. For a dyadic vector of fractional parts, round its odd numerators up or down at the finest scale 2^-j using such a signing on those columns, then repeat at the next coarser scale. All coordinates stay in [0,1] and the total row error is bounded by U sum_(j>=1)2^-j≤U. Approximate an arbitrary fractional vector by dyadic vectors and take a constant subsequence of their finitely many final roundings. Add the original integer parts. Applying this to a fractional optimum scaled to demand k+U gives an integral k-cover with total at most 2k+3U, since the appended row controls total weight too.

Therefore the worst positive defect is Theta(sqrt(P)) across slope-two banks with a linear support list, and the sharp-onset anti-Hadamard bank already attains this order at almost all levels before its first positive exact level.
