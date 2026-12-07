# One primitive-triple chain, two meanings of a physical lift

Let \(L(m,n)=(2m-n,m)\) be the parabolic Berggren move on Euclidean parameters. On \(m-n=1\), its forward ray is \((r+1,r)\), with consecutive values \(r=1,2,\ldots\). With \(t=2r+1\),
\[
(a,b,c)=(t,(t^2-1)/2,(t^2+1)/2),\qquad d=(t^2+3)/4,
\]
so \((a,b,c)=(t,2d-2,2d-1)\). The triple is primitive. This is the [inherited Moore spectrum chart](../moore_triples_branch_modes_20261202/README.md), now compared with an actual ordinary Hamilton-path construction along the same ray.

## 1. The Moore spectral gate and the Chan–Pak read

For a diameter-two Moore graph with degree \(d>2\), write the two restricted adjacency eigenvalues as \(r,-r-1\). Then \(d-1=r(r+1)\) and their gap is \(t=2r+1\). They must be integers: otherwise conjugacy makes the two multiplicities equal, and trace forces \(d=2\). Their multiplicity difference satisfies \(t(f-g)=d(d-2)\), whence \(16d(d-2)=(t^2+3)(t^2-5)\equiv-15\bmod t\). Thus the [Hoffman–Singleton test](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) singles out exactly \(t=3,5,15\) on this infinite primitive ray. These are \((3,4,5),(5,12,13),(15,112,113)\), but spectral acceptance does not prove the last graph exists.

Writing \(m-n=1\) as a marked invariant, the integral map \((m,n)\mapsto(2m+n,m+2n)\) preserves it and triples \(t\). Hence \(5\to15\to45\to\cdots\) really is a subsequence of the same primitive ray, and ordinal sum with a directed triangle realizes this multiplication of Hamilton heights starting at 5. In contrast the second tripling already fails the Moore test, since \(45\nmid15\). This operation on Euclidean parameters is not a single Berggren letter, nor the earlier [two-label quotient where tripling is the middle branch](../chanpak_ternary_buckets_20261122/BERGGREN.md). It preserves the *Euclidean-parameter difference*, not the primitive leg difference. At \(t=15\), the [Moore trade gap](../moore57_trade_and_transversal_20261207/TRADE-GAP.md) and tournament parity put opposite constraints on the two consecutive sides: 112 is the conditional first Moore edit distance, 113 is not a Moore edit distance, while 112 is not a Hamilton-path count and 113 is. The site-change metric and the path statistic are different operations.

## 2. A repeatable exact tournament lift on an infinite subchain

For integers \(a_0\ge2\) and \(\ell\ge2a_0+2\), use a transitive spine of \(\ell\) vertices and one apex. Let the apex beat just the zero-based sites \(0,a_0,\ell-a_0\); all other spine vertices beat it. Call this \(W(a_0,\ell)\). The tournament is strong, since it has the directed cycle from apex to first spine site through the whole spine and back.

Here is a direct evaluation using the [odd-cycle formula](https://arxiv.org/abs/2307.05569). Every directed cycle uses the apex. A pair of sites \(i<j\) with contact bits \(1,0\) contributes \(2^{j-i-1}\) to \(H-1\), except at separation one where it contributes 2. Indeed the internal chosen subset has even cardinality for an odd cycle; for separation at least two half of the subsets have even parity. Sum \(2^{j-i-1}\) from each 1 to every later site and subtract its contribution to later 1s. The three 1-sites are isolated, so each adds precisely one adjacency correction, canceling the three minus ones in the geometric sums. Reflection of the last two 1-sites makes two pairs of terms cancel, leaving
\[
\begin{aligned}
H(W)&=1+2^{\ell-1}+2^{\ell-a_0-1}+2^{a_0-1}
-2^{a_0-1}-2^{\ell-a_0-1}-2^{\ell-2a_0-1}\\
&=1+2^{\ell-2a_0-1}(2^{2a_0}-1).
\end{aligned}
\]
Insert a zero between the second and third 1. This is a **literal induced one-vertex extension** and sends \(H\mapsto2H-1\), with the next insertion respecting the same marked gap. It is not just a sequence of reselected isomorphism classes.

Set \(j=2a_0+1\) and \(t=2^j-1\), starting at \(\ell=j+1\). Then the successive counts are \(1+2^i(t-1)\). At \(\ell=2j-1\) and \(2j\) they are exactly \(d=(t^2+3)/4\) and \(c=(t^2+1)/2\). Thus for every odd \(j\ge5\) the same strongly connected tournament grows from the odd leg to the degree parameter and then the hypotenuse. It uses at most \(2j+1\) vertices. The triangle parameters are \((2^{j-1},2^{j-1}-1)\), so successive values \(j\mapsto j+2\) follow the primitive Berggren ray with indexed steps \(r\mapsto4r+3\). This selects an explicit infinite subchain, not all points on the parabolic ray. No point of this subchain can pass the Moore trace test (\(t\ge31\)). The preceding odd exponent \(j=3\) gives the triangle \((7,24,25)\): its odd leg is a known tournament hole, but the degree parameter 13 and hypotenuse 25 are both literal counts (25, for example, is \(H(100110)\) in the same apex convention). Nothing here claims a Moore graph of degree 13.

The sevenfold-prime readout is exact but narrow. If \(7\mid 2^j-1\), then \(j=3k\). For \(k\ge4\),
\[
 2^{3k}-1=(2^k-1)(2^{2k}+2^k+1)
\]
has both factors larger than 7, so dividing off one 7 still leaves a composite. For \(k=1,2,3\), the quotients are \(1,9,73\). Thus the *only* sevenfold-prime leg in the entire Mersenne-indexed ray is \(511=7\cdot73\), and \(j=9\) is in the physical subchain above. A literal witness for 73 is given in the replay. This makes clear why even a repeatable geometry does not supply all \(7p\) targets.

## 3. Degree 57 really has a missing induced-growth step

At \(t=15\), the arithmetic rule from \(t\) to \(c\) is three doublings of excess over one, \(15\to29\to57\to113\). **No tournament with 29 Hamilton paths embeds as an induced subtournament of any with 57**, regardless of the number of added vertices.

Here is a finite reduction with no unbounded-order census assumption. Tournament strongly connected components form an ordinal sum, and Hamilton counts multiply. A count-29 tournament therefore has one nontrivial strong component with count 29, all other components singletons (a nontrivial strong component has at least three paths). Its image lies inside a strong component of the count-57 host. Hamilton counts are nondecreasing under induced additions, since any existing Hamilton path admits at least one insertion of a new vertex, and erasing it recovers the old path. Thus the containing strong component has count at least 29, and it divides 57. It must have count 57. [Busch's bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) \(H\ge5^{(n-1)/3}\) bounds its order by 8. Canonical augmentation through order eight, pruning only counts greater than 57 by monotonicity, gives respectively 1,2,4,12,56,161,301 classes at orders 2 through 8 in that range. The [replay](replay.js) checks all subsets of all strong count-57 cases and finds no strong count-29 core. The earlier [port list](../chanpak_carry_banks_ports_20261115/README.md) had already seen the missing *one*-vertex digit; the induced-embedding obstruction rules out vertex batches as well.

There is a second incompatibility at the preceding Moore handoff. The physical ordinal tripling from \(5\) to \(15\) has separate count-3 and count-5 strong components of at least three and four vertices. Neither can be left outside the single nontrivial strong component of a count-29 host. This host core has order at most 7 by Busch, so would have to be exactly their union. The union is not strong. Thus that particular count-15 construction cannot be the source of an induced route to 29, even though another count-15 source can.

### Change the old contacts: a literal connected route around the obstruction

The following counts do occur on one sequence of physical boards. Restrict the displayed seven-site board \([62,28,120,48,32,2,59]\) to sites \(1,\ldots,6\) to see the count-15 parent; the full board has count 29. Then flip the disjoint arcs \(\{1,4\}\), \(\{2,5\}\). One order gives intermediate count 35 and the other gives 45; doing both gives 57. Finally append the vertex with mask 2 to the 57 board to obtain 113. The eight-site outgoing rows are \([190,12,216,176,162,134,187,2]\). All masks use zero-based site labels.

The two-refit square has counts \(29,35,45,57\), so the mixed correction is \(57-35-45+29=6\); adding the one-arc effects would miss exactly six. In the order (3-cycles, 5-cycles, 7-cycles, unordered disjoint triangle pairs) the four packets are
\[
 (5,4,1,2),\ (6,6,1,2),\ (7,9,2,2),\ (8,11,3,3).
\]
The mixed term comes from one extra 7-cycle and one extra disjoint triangle pair, with weights 2 and 4. Thus there is an actual connected detour \(15\to29\to35\to57\to113\), or the version through 45. It necessarily breaks the induced-growth requirement at the middle step. No claim of universal selection follows, and the degree-57 Moore existence question remains [open](https://arxiv.org/abs/2210.09577).
