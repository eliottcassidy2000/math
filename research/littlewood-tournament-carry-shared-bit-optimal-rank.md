# Sharing the private carry bits: exact rank for strong tournaments

In [Hardy's carry](https://github.com/eliottcassidy2000/math/blob/7d9c14e564563b135ea7870cd50ef3fe6ef765ef/research/hardy-gilbreath-private-bit-graph-and-tournament-closure.md), each arrow has an independent fair bit, and the only vertex masks surviving conditional averaging are outgoing-closed sets. [The minimum independent bank](https://github.com/eliottcassidy2000/math/blob/7a3fa3b03b9db04c59264c7c14d5c7f0982ae603/research/erdos-tournament-private-carry-minimum-banks-chan-pak.md) sparsifies the edge set. Here instead let edge bits be linear combinations of r independent fair bits. This preserves exactly the same named one-mask survivors using floor(n/2) fair bits for a strong tournament on n vertices. The result is not about prime signs or multi-mask collision statistics.

## Model and lower bound

Assign each arrow e=u→v a vector w_e in F₂^r; an ignored edge may have vector zero. Draw Y uniformly in F₂^r and put its dot product with w_e on e. For vertex mask x, averaging the carry sign over Y survives exactly when the syndrome
    S(x)=sum_(u→v) w_(uv) x_u(1+x_v)
is zero. We require that zero set to be exactly the outgoing-closed masks, not merely have the same size.

If the ordered strong components have sizes s_1,…,s_c, there are c+1 allowed masks (suffixes). Their indicator, as a multilinear Boolean polynomial, is the sum over allowed masks a of the point indicators ∏_(a_i=1) x_i ∏_(a_i=0)(1+x_i). Its degree is n if c is even, since the full monomial has coefficient c+1 mod 2. If c is odd, the full monomial vanishes, but the monomial missing a vertex of the last component has coefficient one: only the empty suffix excludes that vertex. Thus the degree is n−1. On the other hand the syndrome zero indicator is ∏_(j=1)^r (1+S_j(x)), of degree at most 2r because each read is quadratic. Consequently
    r ≥ ceil(n/2) if c is even, and r ≥ floor(n/2) if c is odd.

## Exact compressions on a path and a cycle

On a directed path, consecutive edges cannot both cross a cut out of the marked set. Pair adjacent edges and give each pair one basis label (give an odd leftover edge its own label). None of the crossings within a pair can cancel, and distinct pairs use independent coordinates. Thus a path on c vertices needs only floor(c/2) bits to test its suffixes.

On an even directed cycle, pair all consecutive edges in the same manner. For an odd directed cycle with 2k+1 edges e_0,…,e_(2k), give (e_0,e_1),…,(e_(2k−2),e_(2k−1)) the k basis labels, and give e_(2k) their XOR. A nonempty crossing set that does not use e_(2k) cannot cancel. If it uses e_(2k), cancellation would require exactly one crossing edge in each pair. It cannot use e_0, so the first pair uses e_1. This forces e_3 from the next pair, and so on. But the last forced edge e_(2k−1) is adjacent to e_(2k) and cannot cross with it. Thus there is no unintended zero. This realizes floor(n/2), meeting the degree lower bound for any strong tournament by taking a directed spanning cycle and ignoring all other edges. For a singleton the empty sketch suffices.

For completeness, the spanning cycle fact follows by choosing a longest directed cycle C in a strong tournament. If an outside vertex has both orientations to C, there is a consecutive pair on the cycle into which it can be inserted. Otherwise every outside vertex either dominates C or is dominated by it. Strong connectivity gives an edge from the latter class to the former (follow a path out of C and back). Its two endpoints can be inserted together at any cycle edge, again a contradiction. A strong nonsingleton tournament has an initial directed cycle by nonacyclicity.

## Ordered strong components

Spend floor(s_i/2) bits separately on component i and floor(c/2) on one directed path through representatives of the ordered components. The component tests first enforce each component's uniformity and the path forces a suffix. Thus
    r ≤ sum_i floor(s_i/2) + floor(c/2).
The bound matches the degree lower bound whenever at most one component has even size. This covers every tournament through seven vertices, since an even nonsingleton strong component has at least four vertices. For the four metagraph node types it gives exactly two shared random bits in each case. With two or more even components the displayed bounds can differ; the first gap is the ordered join of two strong four-vertex tournaments, with lower bound 4 and construction 5.

A two-mask carry uses the difference of named syndromes. A one-mask zero-set certificate does not imply that the cut collisions of the independent edge model are preserved. That is a separate representation question, illustrated by [Fermat's collision test](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6).
