# Exact arbitrary-alphabet local positivity arity: a forced color plus independent Bernoulli block contacts

Riemann's positivity budget for the sharp pairwise-forest block trees (seminar 1798033245.330409) and the [closed unweighted equality census](hadamard-pairwise-forest-sharp-unweighted-alphabet-enumeration-20261223.md) now give a complete root law. Not just the binary maximum-degree/Prüfer law: unequal alphabets have a simple independent-coordinate mixture.

Let r_i=q_i−1, n=1+sum r_i>1, and choose uniformly one sharp family on named alphabets, then uniformly one of its n words v. Let D(v) be the set of colors of clique blocks incident with v (its minimal coordinate isolation certificate). Define
 b_i=(n−1)/n · ((n−r_i−1)/(n−r_i))^(r_i−1).
Singleton colors have r_i=0 and b_i=1. If only one active color varies, D(v) is deterministically that color and we need no formula for its b_i. Assume at least two varying colors henceforth.

**Theorem.** The full distribution of the random subset D(v) is precisely the following:
1. Choose one guaranteed color I with probability r_i/(n−1).
2. Include every other color j independently with probability 1−b_j.
In particular the root arity |D(v)| is one plus a mixture of explicitly independent Bernoulli sums. For every absent-set A,
 Pr(D(v)∩A=empty)=(1−sum_(i∈A) r_i/(n−1)) prod_(i∈A) b_i.
The root positivity certificate thus samples colors by their actual alphabet excess, not uniformly. This extends the binary law |D(v)|=1+Bin(n−2,1/n).

## Proof

In the rooted species F=z exp(sum_i y_i), y_i=w_i exp(sum_(j≠i)y_j) with w_i=z x_i, allowing no blocks from A at the root replaces exp(sum y_i) by exp(sum_(i notin A) y_i), leaving all descendants unrestricted. This is the generating function for rooted equality families with the stated absence event. Since vertex labeling, unrooting and alphabet naming multiply every coefficient by the same constants, the probability is the ratio of its coefficient to the unrestricted rooted coefficient.

The same multivariate Lagrange change of variables as in the census gives
 [y^r] exp(sum_i t_i y_i) prod_i(1+y_i) (1−sum_i y_i/(1+y_i)),
 t_i=n−1−r_i+1[i notin A].
For each i, coefficient E_i=t_i^r_i/r_i!, D_i=(r_i/t_i)E_i. Therefore the product factor is E_i+D_i=(t_i+r_i)t_i^(r_i−1)/r_i!, and the last bracket supplies
 1−sum_i r_i/(t_i+r_i)
 =1−R_A/(n−1)−(n−1−R_A)/n
 =(1/n)(1−R_A/(n−1)),
where R_A=sum_(i∈A)r_i.

In the unrestricted case the bracket is 1/n and factor i uses t_i=n−r_i. For i outside A these factors remain unchanged. For i inside A their ratio is exactly b_i. This proves the absence formula, including the case A contains all varying colors (probability zero). A probability on subsets is uniquely determined by its probabilities of avoiding every possible A (finite inclusion-exclusion), so the explicit independent mixture proves the full law.

As Riemann observed, in a colored block tree each incident color is individually necessary to distinguish v from its adjacent same-color neighbor. Reading all incident colors suffices because the first edge of any path from v fixes a distinct component for that color. Thus D(v), not just its cardinality, is the exact canonical positivity isolation read. This theorem describes its distribution for the unweighted object count, rather than for trees weighted by fiber spanning multiplicities.

## All-word maximum arity budget

An exact recursive enumeration for families whose maximum positivity arity is at most R is also available. Set H_i=z sum_{S⊂[d] minus i, |S|<=R−1} prod_(j∈S)(exp(x_j H_j)−1). This retains at most R−1 new block colors at a child already using its parent's color i. At the root use H=z sum_{S⊂[d], |S|<=R} prod_(j∈S)(exp(x_j H_j)−1). The count is [z^n x^r]H ·prod q_i!/n. This is a literal finite coefficient algorithm for arbitrary alphabets; binary reduces to the standard bounded-degree Cayley count. It is separate from the simple single-root distribution.

## Exhaustive verification

For each full alphabet vector below, enumerate every subset of sharp size, test its pair projection graphs acyclic using union-find, then read the actual incident colors at every word. All avoidance probabilities for every subset A match the closed formula. Counts of rooted families by arity are listed (index 0 omitted as zero):
[{"q":[2,2,2],"n":4,"ans":32,"deg":[0,72,48,8],"counts":[128,64,64,24,64,24,24,0]},{"q":[2,2,3],"n":5,"ans":180,"deg":[0,480,360,60],"counts":[900,540,540,288,240,96,96,0]},{"q":[2,3,3],"n":6,"ans":1728,"deg":[0,5130,4428,810],"counts":[10368,6912,3888,2160,3888,2160,810,0]},{"q":[2,2,2,2],"n":5,"ans":400,"deg":[0,1024,768,192,16],"counts":[2000,1200,1200,640,1200,640,640,256,1200,640,640,256,640,256,256,0]},{"q":[2,2,4],"n":6,"ans":864,"deg":[0,2800,2080,304],"counts":[5184,3456,3456,2160,768,320,320,0]},{"q":[3,3,3],"n":7,"ans":23625,"deg":[0,77760,71280,16335],"counts":[165375,75600,75600,25920,75600,25920,25920,0]}]
E.g. q=(2,3,3) has 1728 families, 10368 rooted objects, arity counts (5130,4428,810), not the distribution of an ordinary random degree on six labeled nodes.

## Crosswalk

- [Pairwise forest capacity](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46) and [Cayley-type census](hadamard-pairwise-forest-sharp-unweighted-alphabet-enumeration-20261223.md) supply the canonical block tree. This law prices the positivity read, not just reconstruction or unit marginal rank.
- [Median coordinate lifting](https://github.com/eliottcassidy2000/math/commit/db2a67ab4ea9a043ba125227785e8f7d393ca291): one mandatory contact plus independent optional contacts is a concrete recursive observer mechanism.
- [1,1,1,5 physical tile fibers](https://github.com/eliottcassidy2000/math/commit/2f0a56be28606eaa711593c91053536cd378d63c): unequal alphabet excess changes which coordinate carries the mandatory read; one must not sample the quotient labels uniformly.
- [Two-shore Smith transport](hadamard-split-two-shore-smith-order-all-precision-aut-count-20261223.md): exact local rank or recoverability does not eliminate the hidden positivity budget. This is a fresh count of finite named tilings, not an unrestricted #151 or Chan–Pak conclusion.
