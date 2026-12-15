# Arbitrary deletions from a two-node Hasse packet: exact matching rank

The [Ferrers rank theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md) does not price arbitrary missing derivative orders. This is a two-node replacement. It connects the missing reads to the Pascal nonintersecting-path determinants of [Gessel and Viennot](https://www.sciencedirect.com/science/article/pii/0001870885901215), rather than silently filling a missing box in the staircase.

Take the full monomial range 0,...,d. At 0 retain any subset R of Hasse orders and at δ≠0 retain any subset S. Work over a field of characteristic zero first. The first bank pins exactly the columns R. Subtract those from the second bank; its residual matrix has columns E={0,...,d} minus R and rows S, with entries binom(e,s) δ^(e−s), zero when e<s.

**The rank is |R| plus the maximum size of a matching assigning distinct orders s to distinct degrees e with s<=e.** In particular let e_1<...<e_b be E and assume the full unknown vector is recoverable. If only the second bank can lose rows, the minimum number of deletions that breaks recovery is exactly
```
min_{1<=j<=b} (number of s in S with s<=e_j − j + 1).
```
When E is empty second-bank deletions cannot hurt. This formula is about identical recovery for every input; it is not just dimension preservation of a generic report.

**Proof.** In any square residual minor the nonzero δ-factors pull out by rows and columns, so the support is determined by binomial determinants. Draw paths from (0,−s) to (e,0) with steps (1,0) and (1,1); their count is binom(e,s). Intersecting families cancel in the determinant by exchanging tails at the first common vertex. For sorted distinct orders and degrees, a nonidentity matching must intersect: an upper source ending farther right than a lower source has to be at or below the lower path when that path reaches the horizontal axis. The identity matching admits disjoint paths precisely when each sorted s_i<=e_i. For sufficiency explicitly take each height at position x to be max(−s_i,x−e_i); both arguments strictly decrease with i until the earlier path ends. Thus the determinant is a positive integer in exactly the stated cases. Existence of a maximal minor is equivalent to the matching rule. To cover all b degrees the necessary and sufficient inequalities are # {s<=e_j}>=j for every j, since these neighborhoods nest. The fewest deletions to violate one is the stated slack plus one.

## Finite-prime precision has another obstruction even without collisions

The same path interpretation gives the exact p-adic determinant score for every minor: add s_δ (sum e_i−sum s_i) to the p-valuation of the number of disjoint path families, where s_δ=v_p(δ). Minimize those scores at each size, as in the [unpunctured two-node precision formula](https://github.com/eliottcassidy2000/math/blob/7aa03f85115391784efa9bad6176334c3875f3c3/research/ramanujan_project11_two_node_hasse_precision_smith.md). Unlike in consecutive packets, taking p larger than *all* degrees does not assure good reduction.

For every p>=5 let d=p−1 and keep all orders at 0 except 2 and p−1, while at δ=1 keep just 0 and 2. The two surviving degrees are 2 and p−1. The residual minor is
```
[ 1                1 ]
[ 1    binom(p−1,2) ]
```
and its determinant is p(p−3)/2. It loses exactly one Smith digit although the nodes are distinct modulo p and all the orders and degrees are <p. At p=5 the ranks are five over Q and four over F_5. Thus the small-prime penalty after arbitrary row deletions is not a node-collision penalty at all: it counts whole path configurations.

This transfers the underlying marked-order bookkeeping, not a geometric claim about the full translated Witt cut or the prime tape.
