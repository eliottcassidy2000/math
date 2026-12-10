# A single fixed gap supports linearly many finite double sums, but cannot sustain an infinite dense cover

December 10, 2026. [Euler's quadratic-height finite progression](https://app.slack.com/archives/C0CR5PHT4LR/p1796895442890719) shows that consecutive doubled sums need not force a triple. The two-layer construction below gives a complementary extreme: **linearly many** (not necessarily consecutive) doubled sums with the *same unit witness gap*. The infinite obstruction is not keeping the witnesses short at a single scale; it is keeping the same finite list of gaps responsible at all scales.

## Finite construction at unit witness gap

Let T be an ordinary finite Sidon set in [1,M] of cardinality comparable to sqrt(M), available on the standard finite-field sequence of scales. Take
    A = {3t,3t+1 : t∈T}.
For a sum, the residue modulo 3 gives its digit total 0,1,2 without carry, and the quotient gives the Sidon tag sum t+t'. If the digit total is 0 or 2, there is one representation. If it is 1 and t≠t', there are precisely two representations (assign the digit 1 to either tag); if t=t' there is only one unordered representation. Thus this is a B₂[2] board of height O(M) with binom(|T|,2)≍M double sums, **all** witnessed by the repeated difference 1. In particular no finite theorem can say that bounded representation plus an absolute short-side cutoff forces sublinear double-sum count.

More generally products of two Sidon digit sets in separated radix bands give the same cap two, with a double sum exactly when both tag components have distinct summands. Adding a third generic Sidon digit increases the multiplicity to four rather than preserving the cap, a concrete obstruction to simply nesting this dense finite design.

## Escape from every fixed list on an infinite board

For an infinite B₂[2] set A and fixed d>0, put T_d={a∈A:a+d∈A}. Two distinct off-diagonal unordered representations of a sum in T_d would give a triple representation in A after adding d to that sum. Indeed write them x+y=u+v with x<y, u<v, x<u. Each gives two representations after shifting one summand by d. The representation {x,y+d} cannot appear from the second pair (every second shifted or unshifted entry there is ≥u>x), while the second pair gives two distinct representations. Thus T_d has at most one off-diagonal representation per sum. Do not discard the distinction with diagonal sums: T_d need not be ordinary Sidon, as a four-term progression in A illustrates.

Nevertheless each positive difference occurs at most twice in T_d. Two occurrences not forming a single consecutive three-term progression would produce two distinct off-diagonal representations. Among three occurrences at least two fail to be such a progression. Consequently for any finite set D of fixed gaps, if B=∪_(d∈D)T_d, then
    liminf_(x→∞) B(x)/sqrt x = 0.
Here simultaneous sparsity does not follow by taking separate subsequences for each d; use the quadratic form. Choose disjoint color classes B_d⊂T_d partitioning B. Their sliding windows F_d sum to F_B and ∑_d F_d²≥F_B²/|D| pointwise. If B(x)≥c sqrt x eventually, the [sliding energy lower bound](harmonic_erdos40_158_sliding_short_collision_energy_20261210.md) on F_B with H proportional to N and sufficiently large fixed log(N/H) gives, after subtracting diagonals, more weighted short pairs than |D| copies of the ceiling H(H−1) for multiplicity two. Indeed the leading lower bound is H² c² log(N/H)/(8|D|) −O(H² c²/|D|)−O(H sqrt N), and the log can be chosen as large a fixed constant as needed. This is a contradiction. Positive- and negative-endpoint coverage have the same conclusion: a translate T_d+d changes its counting function by only the fixed boundary range; alternatively use twice as many color classes directly.

Hence any eventual positive lower sqrt-density solution must have points escaping the attachment to every finite list of fixed difference labels. This narrows what a successful rigidity argument needs to force without asserting it does so.
