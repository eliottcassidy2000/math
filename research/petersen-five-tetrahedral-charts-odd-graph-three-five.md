# The five-address Petersen tetrahedra and the 3→5 odd-graph transition

There are three meanings of the user's 3→5 here: number of sides, odd girth, and number of available named local charts. They meet in an exact graph dictionary without requiring all three to have the same classification.

## A tetrahedron inside the five labels, not just the number four

Write the Petersen graph as the disjoint-pair graph on the two-element subsets of \(X=\{\star,0,1,2,3\}\). Fix the exterior address \(\star\). The ten vertices split as four tetrahedron vertices \(\{\star,i\}\) and six tetrahedron edges \(\{i,j\}\) on the remaining addresses. In this chart the Petersen edges are exactly:
- vertex \(i\) joined to edge \(jk\) when \(i\notin\{j,k\}\), giving twelve nonincidences;
- each tetrahedron edge joined to its opposite edge, giving the remaining three edges;
- no edges between the four vertex-type sites.

Mark a tetrahedron vertex \(i\) as parent. Its three Petersen neighbors are the three edges in the opposite face. Complementing each within that face bijects these three edges with the three remaining tetrahedron vertices. This is an exact way to carry a parent-plus-three-child packet, preserving the parent mark and the permutations of the children. It is a finite chart, not a claim that the infinite Berggren tree embeds in the Petersen graph. The generic non-root Berggren vertex has one parent and three children, hence undirected degree four; after traversing an edge of a cubic graph there are only two nonbacktracking choices. The *rooted* Petersen chart has three choices before an incoming edge is selected.

There are exactly five such charts, one for each exterior address, i.e. the five tetrahedral facets of a labeled 4-simplex. Every Petersen edge joins disjoint pairs whose union uses four addresses. Its unique unused address gives the chart in which it lies in the opposite-edge matching. Thus the fifteen Petersen edges are partitioned canonically into **five triples** even though each chart can see the remaining twelve edges as nonincidences. The even permutations of the five labels act transitively on the charts (\(A_5/A_4\)); if a parent is also fixed, the stabilizer is cyclic of order three. Thus choosing a global orientation gives a cyclic order of the three children, but does not choose a first child.

## The exact infinite extension and the exact finite break

Let \(O_k\) have the \(k\)-subsets of \(2k+1\) labels as vertices, with disjointness as adjacency. It has degree \(k+1\). For \(A,B\) with \(j=|A\cap B|\),
\[
d(A,B)=\min\{2(k-j),\,2j+1\}.
\]
A walk over two edges changes at most one element, because its endpoints both lie in the complement of the middle set, a set of size \(k+1\). Conversely each one-element replacement is realized in two steps by the complement of the union. An odd walk of length \(2s+1\) needs its penultimate vertex disjoint from \(B\), hence it retains at most \(k-j\) elements of \(A\) and needs \(s\ge j\). That bound is attained by choosing a neighbor of \(B\) containing all \(k-j\) elements of \(A\setminus B\). This also gives diameter \(k\).

The odd girth is exactly \(2k+1\). Apply the same two-step bound before closing an odd walk at its start: the penultimate set must be disjoint from the starting set, so there have been at least \(k\) replacements. For a witness, take all cyclic intervals of length \(k\) and advance their starts by \(k\bmod(2k+1)\); consecutive intervals are disjoint and \(\gcd(k,2k+1)=1\). Thus \(O_1=C_3\) and \(O_2\) is Petersen, giving the literal **degree \(2\to3\), odd girth \(3\to5\)** within one construction. At fixed diameter two the degree-two Moore graph is instead \(C_5\), so its degree transition does *not* change girth.

For \(k\ge2\) these graphs also contain a six-cycle: take three \(k\)-sets formed by adjoining three different elements to a common \((k-1)\)-set, inserting the complement of each consecutive union between them. All six vertices are distinct. Thus the odd-graph family continues indefinitely but the Moore property cannot survive the same construction beyond \(k=2\), since diameter at least three would require girth at least seven. In particular \(O_8\) has the constructible prime odd girth 17 and still is not Moore. That cleanly separates the Fermat-polygon filter from the Moore cutoff.

## The numerical signs are separate but compatible

The three Euclidean regular tilings, with ordered face/vertex parameters \((p,q)\), give \((3,6),(4,4),(6,3)\). Positive angle defect is the strict inequality \(1/p+1/q>1/2\); its five integral solutions with \(p,q\ge3\) give the five Platonic solids \((3,3),(3,4),(4,3),(3,5),(5,3)\). This is a real change from three flat solutions to five spherical ones, not an enumeration of Fermat primes. The regular polygon filter is instead the Gauss–Wantzel prime-power criterion, so \(3\) and \(5\) are the first constructible prime polygon orders and \(17,257,65537\) are further known ones; the classification does not exclude more Fermat primes. The \(O_8\) example is a concrete reason a local angle or Moore argument cannot decide that count without a further arithmetic input.

For the weighted automaton, the local operators \(S^{-1}+3I+S\) and \(S^{-1}+5I+S\) agree mod two, but differ by the marked center \(2I\) mod four. The parity collapse is real. It does not identify the graph's branching, face incidence, or arithmetic order: these are separate named reads. Likewise the marked four-tournament comparison [preserves the overlap bit](https://github.com/eliottcassidy2000/math/blob/1f8974d364ec6b613dd4fe65cae2d104edcc4e3b/research/k4-hamilton-xor-and-rule90-sierpinski-overlap.md) in addition to the sign parity.
