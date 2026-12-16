# Near-optimal deletion-proof Gilbreath catalogues are d-ary partitions

Let d≥2, let r≥1 be the number of spare labels, and normalize x₀=0. Impose strictly all-up signed differences through order d on every ordered d+1-subset of the resulting d+1+r labels. Let D be the [known exact minimum span](https://github.com/eliottcassidy2000/math/blob/0bbb723dca1dedc6d5a6bb1d7213fc6eafaba611/research/gilbreath-deletion-proof-catalogues-exact-diameter-all-depths.md). The [uniform asymptotic](https://github.com/eliottcassidy2000/math/blob/ca68496d95448f6910bb725708886d6de3837d9b/research/gilbreath-catalogue-spare-label-uniform-asymptotic-and-hardest-word.md) prices D; the following prices the catalogues just above it.

**For 0≤E<d^r, the exact number of catalogues of span D+E is the number of partitions of E into powers of d.** All of them have exactly the same universal prefix y₀,…,y_d. At E=d^r the same partition rule still holds, with its new largest part d^r corresponding to a single unit of slack at y_d rather than a tail slack.

## An exact threshold for prefix changes

Use the nonnegative slack variables in the anchored inequalities from the all-depth theorem. In its linear response to one unit of prefix slack, the gap at the slack site is one and all subsequent prefix gaps are nonnegative, satisfying g_(i+1)≥(i−1)g_i. Thus g_d≥1 for any such response (including the two initial inequalities). At the first tail step the same bound implies g_(d+1)≥d−1. Subsequent response gaps multiply by exactly d. The total effect on the last label is therefore at least
```
                 1 + (d−1)(1+d+…+d^(r−1)) = d^r.
```
The last prefix slack, at y_d, gives precisely this weight: there the response is zero earlier, x_d changes by 1, and all later labels change by successive powers of d. Earlier prefix slacks have strictly larger cost. For d≥4 and a slack no later than d−1, either g_d≥d−2≥2 by the response bound, or the same follows by propagating from the initial gaps. At d=2,3 the only remaining initial responses can be checked directly from the two- and three-point prefixes: for a slack at x₁ the x₂ response is 2, and at d=3 a slack at x₂ has x₃ response 2. A response already at least 2 in x_d together with tail gaps ≥d−1 gives strictly more than d^r.

Hence E<d^r leaves all prefix slacks zero. For E=d^r there is exactly one additional possible prefix assignment, with a unit only at the last prefix inequality and no tail slack.

## Every tail partition is actually legal

With the optimal prefix fixed, write the tail inequalities with nonnegative integer slacks s_u:
```
x_(d+u) = d x_(d+u−1) − C_d + 1 + s_u,   1≤u≤r.
```
The extra span is exactly sum(u=1..r) d^(r−u) s_u. These are genuinely feasible independent choices, not just relaxed lower-bound parameters. To see this, retain the verification in the all-depth theorem. The first tail gap grows by s₁; thereafter
```
             g_(d+u+1) = d g_(d+u) + s_(u+1) − s_u.
```
At each step g_(d+u)−s_u is positive, by induction, and the gap ratio is at least d−1. This is at least every ratio used in the paired-binomial minimization of the earlier labels in a test of order at most d. Every endpoint beyond the prefix satisfies the order-d affine bound by construction, and that bound dominates the lower orders for x≥y_d. Thus every deletion still passes. Increasing y_d by one alone also preserves the prefix tests (it is their final label), and preserves the first-tail ratio: the first tail gap increases by d−1 while g_d increases by one. The rest of the argument is unchanged.

The count is the coefficient of z^E in product(j=0..r−1)(1−z^(d^j))^(-1). When E<d^r all omitted factors are irrelevant. At E=d^r, the new partition with one part d^r is supplied by the single feasible prefix perturbation. This classifies near-minimal *integer catalogues*, not near-minimal prime blocks.
