# Which endpoints meet on a reflection-paired black line?

**FINITE-EXACT.** At five vertices there are eight blue lines, six paired black lines joining a mixed class to a converse pair, and six joining two mixed endpoints, including two loops. The third kind, with a converse pair at both ends, has its first occurrence at six vertices and already supplies 157 of the 240 paired black lines. By ten vertices it supplies 17,146,295,744 of 17,179,607,040.

**PROVED.** A line with two mixed endpoints has a parity condition on the *locations* of its frame edges. Choose a reversing involution at each end. Wherever their two matchings on the vertex labels form an alternating polygon of length divisible by four, an odd number of its diameters must be consecutive edges of the displayed Hamiltonian path. Together with the other orbit constraints below, this gives an exact test for both endpoints. Explicit families at all sizes show that both mixed–mixed and mixed–converse-pair lines separately grow at quadratic binary exponent \(1/4\).

The [combined drawing](five_vertex_quotient.svg) uses the same labels on both layers. The [sharp asymptotic for mixed endpoints](RARE.md) also identifies the order-\(n\log n\) term.

## Reading the five-site graph

Fix the frame \(P=(0,1,\ldots,n-1)\). A tiling \(t\) orients its consecutive arcs forward and chooses the remaining chord orientations. Its complement \(Ct\) changes every chord. Reflection \(Rt\) reverses the order of the frame and takes converse of all arcs. It preserves each merged node. A blue line has \(Rt=t\). Every black line pairs freely with its reflection. The endpoint types used below are **M**, a self-converse node incident with black, and **N**, a merged pair of distinct converse isomorphism classes. Pure-blue nodes have no black incidence. The earlier [reflection-paired quotient and n=5 drawing](../merged_metagraph_black_quotient_bridges_20261020/n5_paired_black_quotient.svg) and [THM-796, tiling/line/node incidence](../../../01-canon/theorems/THM-796-three-sorted-recursive-tiling-line-node-incidence.md) supply this quotient and its degree rule. Orbit reconstruction including the sheet information at N–N edges is in the [reflection-voltage theorem](../session166_planar_metagraph_20261103/reflection_voltages/REFLECTION_VOLTAGES.md).

Write \(9_1,9_3\) for the two nine-tiling nodes with respectively one and three blue tilings. Then the full five-site black list is

| Endpoint type | Paired lines, in tiling masses |
|---|---|
| N–M | \(2\!-\!9_1\), and \(10\) joined once each to \(13,11,9_1,9_3,5\) |
| M–M | loops at \(11,13\), and \(11\!-\!13,\ 13\!-\!9_1,\ 9_1\!-\!9_3,\ 9_3\!-\!5\) |
| N–N | none |

Mass and height have different roles here. At the N nodes of masses 2 and 10 the ordinary Hamiltonian counts of **each** constituent class are 3 and 5. The M node of mass 5 has ordinary count 15. A loop counts once as a line and twice toward its degree. The eight blue lines connect the eight self-converse nodes and the three pure-blue nodes are omitted from the black list. The complete graphic and its class labeling are inherited; the endpoint tests and constructions below use an ordered-frame coordinate independently of that labeling.

## Census from the source and its opposite

Put \(c=\binom{n-1}{2}\), \(D=2^c\), \(b=2^{\lfloor(n-1)^2/4\rfloor}\). There are \(D\) tilings and \(b\) reflection-fixed tilings. Let \(A\) count tilings whose underlying tournament is self-converse and \(J\) count tilings for which *both* ends are self-converse. For \(n\ge3\),
\[
          Q_{MM}=(J-b)/4,\qquad Q_{MN}=(A-J)/2,\qquad
          Q_{NN}=(D-2A+J)/4 .
\]
Indeed a black paired edge consists of four flags \(t,Ct,Rt,CRt\); none coincide since the longest chord detects a complement. An M–N edge has two flags at M, and M–M has four. Blue lines account for \(b\) joint flags. These formulas retain loops and multiplicity.

| \(n\) | \(A\) | \(J\) | \(b\) | M–M | M–N | N–N |
|---:|---:|---:|---:|---:|---:|---:|
|3|2|2|2|0|0|0|
|4|6|4|4|0|1|0|
|5|52|40|16|6|6|0|
|6|240|84|64|5|78|157|
|7|7,308|2,264|512|438|2,522|5,104|
|8|58,712|5,640|4,096|386|26,536|496,342|
|9|4,507,860|210,584|65,536|36,262|2,148,638|64,907,580|
|10|67,748,400|1,203,040|1,048,576|38,616|33,272,680|17,146,295,744|

The census forms the union of the affine sets of tilings admitting a particular reversing involution. Every self-converse tournament admits such an involution: its ordinary automorphism group has odd order since an involution cannot preserve the arc between two transposed sites. The extended group has twice that order and hence contains an involution, necessarily reversing. A reversing involution fixes at most one site. For its edge equations there are one or two slots per orbit, independent until a slot is pinned by the frame. Enumerate those affine completions and mark the union. Intersect it with its image under complement for \(J\). At order ten, grouping by prefixes allows the 68,719,476,736 possible tilings to be counted while holding at most two complementary prefix blocks at once. The program uses the earlier five-site census only to label the entries of the first table; all endpoint-category counts in the second table come from these affine constraints.

## Two reversing involutions and the alternating-cycle test

For an unordered pair \(e=\{i,j\}\), \(i<j\), write \(x_e=0\) for a forward arc, and pin \(x_e=0\) on the edges of \(P\). Let \(f_e=[e\notin P]\) and \(\epsilon_\pi(e)=[\pi(i)>\pi(j)]\). A prescribed involution \(\sigma\) reverses the source and \(\tau\) reverses the complement exactly when
\[
 x_e+x_{\sigma e}=1+\epsilon_\sigma(e),\qquad
 x_e+x_{\tau e}=1+\epsilon_\tau(e)+f_e+f_{\tau e}
 \quad(\bmod 2).
\]
Form a graph on the unordered pairs using its \(\sigma,\tau\) links. When an involution fixes a pair it swaps its two sites and its equation is automatic. Omitting these self-links leaves alternating paths and alternating even cycles, including pairs of parallel links. Each component must have consistent transported bits on any closed circuit and consistent zeroes at the frame slots. These conditions are sufficient by choosing a bit on the first slot and propagating. A compatible component without a frame slot contributes exactly one free bit.

On an alternating cycle, take the composite of the indicated permutations once around the circuit. It fixes the initial unordered pair; let \(\eta\) be one when it exchanges its two endpoints. The necessary and sufficient circuit condition is
\[
                         \#\{e\text{ in the circuit}:e\in P\}
                             \equiv\eta\pmod2.
\]
The constant ones cancel over the even circuit. The sum of the \(\epsilon\)'s is \(\eta\) because it counts order reversals during transport. The \(\tau\)-links cover all circuit slots exactly once, so the sum of their two \(f\)'s counts every chord slot. Its parity equals the number of frame slots.

In particular, take one alternating polygon of length \(4j\) of the two involutions on the **original vertex labels** and consider its \(2j\) diagonally opposite pairs. Their slots form one alternating circuit. Number polygon sites cyclically so the \(\sigma\)-pairs are \(\{0,1\},\{2,3\},\ldots\) and the \(\tau\)-pairs follow between them. A double step moves a site two places forward or backward, depending on parity. After \(j\) double steps the two endpoints of the starting diameter exchange. Hence \(\eta=1\), proving the odd-diameter rule. At five sites a concrete black example uses \(\sigma=(0\,4)(1\,2)\), \(\tau=(0\,2)(1\,4)\), with both fixing 3. Their square has cyclic order \(0,4,1,2\); exactly one of its diameters, \(\{0,1\}\), is in the frame. One compatible source has backward chords \(\{0,2\},\{0,4\},\{1,3\},\{1,4\}\). The polygon here records two symmetries of opposite tilings. The shared directed square required for a physical one-arc unit crossing has a different definition.

If both ends had the *same* reversing involution, that permutation would preserve the set of changed edges and hence the path edge set. The only nonidentity automorphism of an undirected path is its reversal. The common-involution criterion is therefore exactly blueness. Black M–M edges require genuinely different reversing involutions.

## Pointwise constructions at every size

**Mixed to mixed.** Begin with either of the following cores, extending both permutations across each new pair of extreme labels by swapping that pair and translating all old labels one step. In the table \(h\) is the dimension of the simultaneous affine solution set; the column after it is the dimension after one extension.

| Order | \(\sigma\) | \(\tau\) | \(h\) | first extension | cycles of \(\sigma\tau\) on the core |
|---:|---|---|---:|---:|---:|
|5|\((0\,1)(3\,4)\)|\((0\,3)(1\,2)\)|0|1|1|
|6|\((0\,1)(2\,3)(4\,5)\)|\((0\,5)(1\,2)(3\,4)\)|1|3|2|

These base checks on at most eight sites are finite systems of the displayed equations, reproduced in the checker. In both cores \(\sigma\) composed with the global frame reversal has order two. A source admitting \(\sigma\) therefore cannot have a reflection-fixed tiling, since that composition would be an ordinary tournament automorphism. The same composition remains an involution on every extension.

For the dimension transition, let the new extreme sites be \(L,U\). Their joining chord gives one free bit. Among pairs with one old and one new site the alternating components correspond to the cycles of \(g=\sigma\tau\) on old sites: two steps from a slot \(\{L,i\}\) send \(i\) to \(g(i)\) or \(g^{-1}(i)\). None of these circuits swaps endpoints because an old site never becomes new. Except at the two newly pinned frame edges, all equations on a circuit are homogeneous. After the first extension the previous extreme sites are paired by both involutions, so the two new pinned edges occupy the same two-slot circuit. Their two equations identify the pinned bits with each other, consistently. All other circuits contribute one bit each. The total increase is consequently the number of cycles of \(g\). The first extension in the table has that increase as well. Each extension adds two fixed points to \(g\).

It follows that there are at least \(2^{k^2}\) black M–M flags at order \(5+2k\), and \(2^{k^2+k+1}\) at order \(6+2k\). Dividing by four bounds the number of paired lines from below. Each construction operates directly on oriented edges with one choice per unpinned component.

**Mixed to a converse pair.** There is an injection from *every self-converse framed tiling* on \(m\ge1\) sites into the paired M–N lines on \(m+4\) sites. Use the five-site frame with backward chords \(\{0,4\},\{1,4\},\{2,4\}\). Its reversing involution is \((0\,2)(3\,4)\), fixing 1. Replace site 1 by the input tiling in a contiguous block, comparing it uniformly with the outside sites as site 1 did. The whole source is self-converse. Both extreme sites beat this block and originally have outdegree three, so their outdegrees after replacement are both \(m+2\).

To see why the opposite end fails to be self-converse, write \(d=n-1\). For a self-converse source with extreme outdegrees \(a,b\), the opposite end has a symmetric score multiset *exactly* when \(a+b=d\) or \(a=b+1\). Its baseline converse score vector has the required symmetry. Keeping the frame edges rather than reversing them increases the first degree from \(d-a\) to \(d-a+1\), decreases the last from \(d-b\) to \(d-b-1\), and leaves all interior degrees unchanged. The net upward changes across the cuts between consecutive score values are \(+1\) at \(d-a\) and \(-1\) at \(d-b-1\). Symmetry of the new histogram requires these changes to cancel at one cut or be negatives across reflected cuts, giving precisely the two alternatives. The same criterion follows directly by reflecting the four altered histogram terms.

For the constructed source, \(n=m+4\) and \(a=b=m+2\). Both alternatives fail. Reflection of its source flag has extreme degrees \(1,1\), hence is outside the constructed family. The other two flags are at the N end. Reading the internal block recovers the input; no quotient edge is counted twice. In particular \(Q_{MN}(n)\ge A_{n-4}\) with the evident convention \(A_1=1\).

**Asymptotic consequence.** At \(n\) sites there are at most \(n!\) candidate reversing involutions, each having at most \((\binom n2+\lfloor n/2\rfloor)/2\) unordered-pair orbits before pinning the frame. This bounds \(A\le2^{n^2/4+O(n\log n)}\). Conversely \(A_m\ge2^{\lfloor(m-1)^2/4\rfloor}\) from reflection-fixed tilings. The two constructions and the upper bound thus prove separately
\[
 \lim_{n\to\infty}\frac{\log_2 Q_{MM}(n)}{n^2}
 =\lim_{n\to\infty}\frac{\log_2 Q_{MN}(n)}{n^2}=\tfrac14 .
\]
The N–N category comprises \(1-2^{-n^2/4+O(n\log n)}\) of all paired black lines, in the sense that the exceptional proportion has logarithm \(-n^2/4+O(n\log n)\). An unmerged fiber is odd and an N mass is twice an odd number; these parity facts describe the node degrees. The predominance of N–N lines uses the count of compatible reversing involutions and the explicit two-endpoint families.

Run \(\texttt{python3 -B quotient_replay.py --max-n 10}\) in this directory. It computes both endpoint masses independently of tournament-isomorphism enumeration, reconstructs the five-site names from the inherited atlas, and checks the two involution constructions and the diameter condition on all black two-ended witnesses through order seven.

