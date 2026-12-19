# Every sharp layer cutoff for distinct pinned tree marks

The [sharp two-layer theorem](https://github.com/eliottcassidy2000/math/blob/994d86fda89dd2a4f9fe9f17cd0a2338d6482335/research/moonshine-pinned-tree-sharp-two-layer-mark-cutoff.md) extends to **all** layer counts. Use capacity P=p^a, one pinned unit at each of k distinct vertices, and nonnegative edge weights. At scale p^j charge an edge exactly when its cut mass is not divisible by p^j.

**Theorem.** For 1≤t≤a and k≤t(p−1)+1, one can attain the exact optimum with no charge below the top t scales. In fact any feasible pattern of uncharged edges at the top t scales can be preserved while making all finer scales free (some other edges may also become uncharged). For each t<a there is a weighted star with exactly t(p−1)+2 marks where *every* optimum pays at scale number t+1. Thus every boundary is sharp, starting with p marks, then 2p−1, then 3p−2.

## Propagate the extra demand up a nested forest

At P all edges separating marks are charged. Work on their Steiner tree S; for each of the next t−1 scales, remove from S the edges uncharged at that scale. The resulting components refine at every step, since a cut divisible at a coarser scale is divisible at a finer scale. Ignore components without a mark. Equivalently keep the whole ambient tree until cutting so component mass is always well defined, then omit empty components from the demand recursion. Boundary cuts imply that the total mass of each component is a multiple of its associated scale.

For t≥2, use the components at the finest retained scale P/p^(t−1) as leaves of a hierarchy. A leaf with m marks originally needs at least one unit of that scale; call this lower demand l=1. To put at least one finer chunk P/p^t at every mark, instead set h=ceil(m/p). At each parent apply ceil(sum child demands/p) to l and h separately. Units at the top of this hierarchy have size P/p. The sum of top l values is at most p by feasibility of the original pattern. The sum of top h values suffices for the new placement: give the assigned chunks down each level, put any surplus at a mark of the component, and use all unused root chunks at any mark. All charged-cut constraints under consideration are preserved as divisibilities, and all vertex masses are multiples of P/p^t. With t=1 and k≤p, simply give one P/p chunk to every mark.

The key estimate: at a node of depth d counted **upward from leaf depth 1**, if h>l then the number m of marks below it is at least h+d(p−1). At a leaf, h>1 implies m≥p(h−1)+1≥h+p−1. At an internal node with h>l, some child had a discrepancy and brings excess ≥(d−1)(p−1) by induction; every other child has at least as many marks as its h. The sum of child h is ≥p(h−1)+1≥h+p−1 since h≥2. This proves the estimate. If the new sum of top demands exceeds p, at least one top node has a discrepancy. Its depth is t−1, so k≥p+1+(t−1)(p−1)=t(p−1)+2. Below that threshold the new demands fit. Applying this to a minimizer of the truncated objective proves the theorem for the full sum.

## A tiered star meets every threshold

For j=1,...,t−1 put p−1 marked leaves in tier j, and put p+1 marked leaves in the final tier t. Each tier-j spoke has weight W_j, with W_t=1 and W_j>a times the sum of all lighter spoke weights. Each marked leaf must have positive mass. In every optimum, the tier-j leaves for j<t each get exactly P/p^j. Inductively the remaining mass before tier j is P/p^(j−1). Hence each of its leaves, with other marked leaves still present, already pays the first j larger scales. Paying any additional scale would cost at least W_j, more than every possible combined later-tier charge, while an allocation with the specified tier masses exists. Thus all tier-j leaves must receive positive multiples of P/p^j; there are p−1 of them and any additional whole chunk would exhaust the residual mass and leave lighter marks unfunded.

The p+1 final leaves share at most P/p^(t−1); all are strictly below it and pay the first t scales. If all but at most one were positive multiples of P/p^t, then p such multiples would already consume the entire residual budget, leaving no mass for the last leaf. So at least two leaves pay scale t+1. This is attained by giving p−1 leaves P/p^t and splitting the last such chunk between the two remaining leaves as P/p^(t+1) and (p−1)P/p^(t+1). Even putting arbitrary free mass at the center cannot evade the lower bound. No further scale need be charged.

An exact integer star-allocation DP confirmed both the optimum and the strict gap to t-layer-only placements in these [p,t,full optimum,restricted optimum] cases:
```
[[2,2,18,26],[2,3,102,113],[2,4,830,844],[2,5,8871,8888],[3,2,36,47],[3,3,388,403],[3,4,6150,6169],[5,2,90,107],[5,3,1920,1943]]
```
The hierarchy reconstruction preserves a nested family of exact cut divisibilities, not a parity-only shadow. It concerns allocations on a pinned tree, not actual-prime first crossings or a construction of an absolute shtuka.
