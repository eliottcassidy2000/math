# Every bracket can agree and still miss the flat filtration

## Setup

On a plane V over a field, put a two-step descending flag on each of r pairwise distinct lines L_i: ambient at grade 0, line at positive grade w_i, zero above w_i. Assume the field has at least r projective points. The binary sum at threshold t is the span of F(u) intersect G(v) over u+v >= t. With these finite flags, there is no left-limit issue. The flat r-input sum takes all intersections before any intermediate span.

The unweighted even case was also independently recorded by [Riemann](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41591d9a12953cd367f62686bf874c802fa626f2/research/riemann-filtration-all-brackets-can-overstate-flat-join.md). The weighted named recurrence below extends [Euler's three-bracket common-core calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0757b8bbea84568f66feca98a2852b3c031bf6b3/research/euler-sum-filtration-three-brackets-common-core.md) and is complementary to [Cauchy's arbitrary-arity circuit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/67dd1b775e1f9610918660d368e60d85c8e8ad4e/research/cauchy-filtration-circuit-arbitrary-arity-associator.md): agreement itself, even as named subspaces, can conceal a spurious common core.

## Exact reduction to a named differencing tree

Write a plane flag as a base grade b, a nonnegative gap g, and, if g>0, its named high line. At any internal binary node, let its two children have bases b_1,b_2 and gaps g_1,g_2. Their named lines, when both exist, are distinct because each is inherited from a leaf and the children have disjoint leaf sets. At the threshold above the base sum, either child can contribute its line using the other child's ambient step, but the two high steps intersect in zero. At the smaller of the two resulting grades their lines span V. Consequently the output has
```
base = b_1 + b_2 + min(g_1,g_2)
gap  = |g_1-g_2|,
```
with the high line inherited from the larger gap, or no line if equal. The same formulas hold if one or both gaps vanish, because a zero-gap flag is simply an ambient shift. This proves the claim inductively for every binary tree. Writing W=sum_i w_i and M=max_i w_i, the two grades at the root are (W-g)/2 and (W+g)/2; in particular g<=M. So every tree gives all of V at every threshold t<=(W-M)/2. The flat construction gives zero at any t>M because two different marked lines already intersect in zero. Thus there is always a false common plane throughout M<t<=(W-M)/2 whenever W>3M.

## Exact equal-weight classification and the pentagon

For w_i=1, an even number r=2m of leaves gives grades (m,m), for every tree. An odd number r=2m+1 gives (m,m+1) and keeps the line at the leaf obtained by always descending to the odd child. This follows either from the recurrence or by pairing parity cases. For an ordered tree, precisely the odd-positioned leaves can supply that line: at each descent the number of skipped leaves is even; conversely the leaves on either side of any odd position each form an even-sized block, and may be attached as whole blocks to the singleton in succession. Empty blocks are omitted.

For four lines in Q^2, for instance slopes 0, 1, 2, 3, the five ordered bracketings of the Mac Lane pentagon all produce exactly the same filtration, with ambient grade 2. At threshold 2, the flat sum is zero. Intersecting all five gives V, not zero; carrying the full named output of every tree does not help. In fact their common output does not distinguish four distinct input lines from two copies of each of two distinct coordinate lines: the latter, being jointly split, also give both grades 2, now with flat grade 2. Arity four is minimal for the failure of the all-brackets common-core test *above the largest individual grade* in the distinct-line plane model, by the exact equal-weight classification (and for arbitrary positive weights at arity three by Euler's result).

The witness is finite linear algebra. It disproves a proposed higher-arity recovery rule, not any absolute-shtuka existence or descent statement. A successful recovery method has to retain pre-span input provenance (the two examples have the same complete output bank).
