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
The bound matches the degree lower bound whenever at most one component has even size. This covers every tournament through seven vertices, since an even nonsingleton strong component has at least four vertices. For the four metagraph node types it gives exactly two shared random bits in each case. With two or more even components the displayed bounds can differ. The next section closes the first such gap and gives a construction for a tournament with exactly two even strong components and no others.

A two-mask carry uses the difference of named syndromes. A one-mask zero-set certificate does not imply that the cut collisions of the independent edge model are preserved. That is a separate representation question, illustrated by [Fermat's collision test](https://github.com/eliottcassidy2000/math/commit/4a4510893fe16ee13612658ee5dceda5492802c6).

## A coupled construction for exactly two even strong components

The ordered join of two strong four-vertex tournaments needs exactly four bits, not the five from separate compression. Label a spanning cycle in the first component 0→1→2→3→0 and in the second 4→5→6→7→4. Give these cycles labels (5,5,11,3) and (8,9,7,7), respectively, and the arrow 0→4 label 6. Labels are four-bit integers and addition is XOR; all other arrows have zero weight. This uses the minimum independent-bank support of nine arcs, but shares the randomness. The following exhaustive check is a short certificate:
```js
const E=[[0,1,5],[1,2,5],[2,3,11],[3,0,3],[4,5,8],
         [5,6,9],[6,7,7],[7,4,7],[0,4,6]];
const Z=[];
for(let x=0;x<256;x++){
  let s=0;
  for(const [u,v,w] of E)if((x>>u&1)&&!(x>>v&1))s^=w;
  if(!s)Z.push(x);
}
if(String(Z)!=="0,240,255")throw Error(Z);
```

The gadget extends to two even components of any sizes. Take a strong induced subtournament with two fewer vertices in one component, and let the new pair be a→b. Strong connectivity of that component ensures an old vertex u→a (otherwise a is a source) and b→v for some old v (otherwise b is a sink). Add one new private bit shared by the three consecutive edges u→a→b→v. If the older checks pass, u and v have the same bit t. Along the binary word (t,x_a,x_b,t) the number of descents is zero when both new vertices have bit t, and exactly one otherwise. Thus the new coordinate imposes precisely the right equality. The extension may even take u=v. A strong component of even order at least six has the required smaller induced strong subtournament: the longest-cycle insertion argument above gives cycles of every length from 3 to n. In the two-vertex insertion case one can omit an old cycle vertex and use a path on k−1 of its vertices followed by the two insertions, giving a cycle of length k+1. Use length n−2 and recurse.

The four-bit certificate plus one new bit per added pair meets the degree bound n/2 for the join of any two even strong components. It does not classify general joins with additional components.
