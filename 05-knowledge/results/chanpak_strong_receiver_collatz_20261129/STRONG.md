# Selecting a receiver from three cyclic blocks

**PROVED with finite-exact input.** Let the receiver be any cyclic composition \(R=C_3[A,B,C]\) of three nonempty tournaments, with every arc from \(A\) to \(B\), \(B\) to \(C\), and \(C\) to \(A\). Every such receiver is strongly connected. Of the 51 previous chart/order/orientation candidates for a flip across \(E_{61}\), **40 fail for every choice of the three blocks**. In the remaining 11 cases, a successful composition requires a strongly connected component of order **at least 12 inside one block**. The receiver itself already has order 31 to 53. The bound concerns a proper part of it. [Previous receiver constraints](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md)

The single-color cyclic-run expansion is inherited from the [three-block path counter](../chanpak_chronological_core_changes_20261114/ONE_OUTLET.md). The hostile example for selecting by cycles alone is a cyclic blowup by three transitive blocks, where every size choice gives a positive odd cycle count but most requested cycle residues are impossible. The extra statistic used below is the whole ordered-cover profile of each block, together with the minimum number of cycles and singletons a packing inside it can have.

## A cycle residue and six exact integer readings

Write \(F_t(A)\) for ordered covers by \(t\) nonempty paths and \(W_A(q)=\sum_t\binom qt F_t(A)\), allowing empty members of a list of \(q\) slots. Let \(h_A=F_1(A)\) and \(p_{t,A}=F_t(A)/t!\). Directed Hamiltonian cycles are counted up to rotation. A spanning cycle makes some positive number \(t\) of laps in the order \(A,B,C\). Choosing a first \(A\)-run marks each cycle in exactly \(t\) ways. Hence
\[
 C(R)=\sum_{t\ge1}\frac{F_t(A)F_t(B)F_t(C)}{t}
 \equiv h_A h_B h_C+4p_{2,A}p_{2,B}p_{2,C}+72p_{3,A}p_{3,B}p_{3,C}\pmod {16}.
\]
Indeed for \(t\ge4\), \((t!)^3/t\) is divisible by 16. In particular **every cyclic composition has an odd number of Hamiltonian cycles**. Eighteen of the 33 prescribed nonzero residues in the previous search are even. All 18 require another quotient.

The six outer readings are accessible without reconstructing paths in the full receiver. Put \(J_A(s,r)=\sum_{i=0}^r(-1)^{r-i}\binom riW_A(s+i)\). This counts assignments of all vertices of \(A\) to \(s\) optional and \(r\) compulsory ordered path slots. For any positive \(q\),
\[
 W_R(q)=\sum_{i=0}^q\sum_{r=i}^{\min(|A|,|B|,|C|)}
 \binom qi\binom{q+r-i-1}{r-i}
 J_A(q-i,r)J_B(q-i,r)J_C(q-i,r).
\]
To prove it, attach variables \(X,Y,Z\) to nonempty runs in the three blocks and put \(P=XYZ\). Runs in one path follow the periodic word \(ABCABC\dots\). Summing over all runs, including the empty word, gives
\[
 \frac{(1+X)(1+Y)(1+Z)+P}{1-P}.
\]
For instance the coefficient of \(P^k\) for \(k\ge1\) counts the three possible starting sites of a path with precisely \(3k\) runs. Raise to the power \(q\) and expand. The other factors describe the optional and compulsory slots above. A choice of paths on their actual vertices determines a unique filling of each run. The identity also shows that permuting the three block profiles preserves all the readings.

For a transitive block of width \(d\), \(W(q)=q^d\). For an arbitrary block \(T\), let \(a_j\) be the total weight of packings of odd directed cycles with \(j\) parts including unused singletons, weighting each nontrivial cycle by two. Then \(W_T(q)=\sum_j a_jq^j\), with \(a_n=1\) and every other nonzero coefficient even. Thus each endpoint on arbitrary blocks is a trilinear combination of endpoints on transitive blocks, with coefficient \(a_i(A)a_j(B)a_k(C)\). The same assertion for the Hamilton-cycle number follows from the lap formula. [Odd-cycle expansion and ordered covers](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md)

## Actual strongly connected selections

**FINITE-EXACT.** The 51 cases give 6,383 combinations of outer data and unordered positive block widths. With all three blocks transitive, 746 meet their prescribed cycle congruence, and none reaches both targets. To reach every compatible nonzero cycle residue, keep two blocks transitive and make the third an ordered join of singleton sites and one strong seed on at most six vertices, including a one-site seed. Choose widths each at least three. Picking three disjoint triangles, each meeting all three blocks, proves that deleting two vertices cannot make these receivers transitive. The seed search retains those with uniform-context ideal one, and requires the first six excursion-weighted cover statistics of the full receiver to have gcd one as well. Thus every selected receiver also passes the common-module obstruction. [Uniform-context ideal](../session293_cycle_returns_20261113/control/MODULE_IDEAL.md)

There are **12,103** qualifying presentations among the 33 forced-residue cases, covering **all 15 whose residue permits an odd cycle count**. These are presentations by sizes and distinct seed profiles. For example choose widths \((5,16,14)\), and make the third block the ordered join of eight singleton sites and a six-site seed with outgoing masks \((2,4,9,35,15,23)\). The resulting 35-vertex receiver has
\[
 19{,}584{,}045{,}758{,}338{,}533{,}935{,}597\equiv5\pmod {12}
\]
Hamiltonian cycles. On the chart with contact masks 659 and 670, first upward branch, substitution site 4, its two actual counts in chart order are
\[
 2658516806513240119079329385742447193,\qquad
 2664404752922535395309437457843681991 .
\]
This minimizes the larger endpoint error among the 12,103 presentations. Both values exceed \(E_{61}+1\). This test selects actual receivers satisfying cycle, connectivity and primitivity conditions while leaving a substantial integer correction.

## A structural lower bound inside the blocks

**FINITE-EXACT, unrestricted block contents.** For prescribed widths \((a,b,c)\) write \(V(i,j,k)\) for the two outer readings on three transitive blocks. Subtract \(V(a,b,c)\) from the prescribed target pair. Every remaining term has nonnegative weight, divisible by \(2^t\) when exactly \(t\) of the three ranks are below their widths. Testing the resulting nonnegative cone and the integer lattice spanned by the scaled two-dimensional columns leaves 274 width triples across 11 cases. The one- and two-dimensional lattice tests use exact Euclidean reduction. The cone test compares determinant signs with every generating direction.

To see why small components fail even within the three blocks, give each internal strong component a size cap \(D=11\). Its packing ranks have the parity of its order. Each odd component uses at least one part, while each even component uses at least two. Ranks add across strong components. A strong component of order two does not exist; one of order three would be a directed triangle module in both outer tournaments. Its threefold rotation would divide both heights, whose gcd is one. Thus a minimum-rank bound is given by \(m(0)=0\) and
\[
 m(n)=\min_k\big(m(n-k)+1+\mathbf1_{2\mid k}\big),\qquad
 k\in\{1,4,5,\ldots,11\},\quad k\le n.
\]
Use this in the same lattice test. In particular, for widths \((2,2,35)\) in the order-39 chart with masks 113 and 956 and site 7, eliminating rank one of the third block already makes the lattice target impossible. In that case the third block would have to possess its own spanning directed cycle.

For the complementary size bound, let \(N(s,l)\) bound the number of directed \(l\)-cycles on an arbitrary \(s\)-set. The balanced-degree bound on cyclic triangles follows by subtracting transitive triples. For spanning lengths 5, 7 and 9 use the maxima 3, 24 and 249. Every order-seven tournament has at most 42 directed five-cycles. The small-order census verifies the values at five and seven, and the exact cycle spectrum gives 249 at nine. For other odd spanning lengths use the maximum path bound divided by the length, by cutting a directed cycle. For \(l\le k<s\), double-counting the containing \(k\)-subsets gives \(N(s,l)\le\binom sk N(k,l)/\binom{s-l}{k-l}\). [Cycle census](../../../session212/cycle-spectrum/README.md) · [Path maxima used through ten](../chanpak_1755_schoenfeld_torsion_20261129/RECEIVERS.md)

For a prescribed multiset of odd nontrivial cycle lengths, choose one cycle, bound the number of packings of the remaining vertices recursively, and divide by the multiplicity of the chosen length. Take the smallest of these bounds over the permitted first lengths. Sum over the types with a given packing rank and multiply each by its weight. Each coefficient is also at most the maximum total Hamilton path count. For an ordered join convolve the coefficient bounds and take the maximum separately at each rank over the possible first component orders. This gives integer bounds \(U(n,j)\) for a block with all strong components of order at most eleven. For three given widths each rank triple consequently has weight at most \(U(a,i)U(b,j)U(c,k)\). Project the resulting box onto the axes and onto the normals of its two-dimensional reading columns. The box and minimum-rank lattice together exclude all 274 remaining width triples. Arbitrary single blocks with a larger strong component remain possible.

From the repository root, run the following with Python 3. Both scripts use the frozen 51-case input next to them.

~~~sh
python3 -B 05-knowledge/results/chanpak_strong_receiver_collatz_20261129/strong_cyclic.py
python3 -B 05-knowledge/results/chanpak_strong_receiver_collatz_20261129/strong_receivers.py
~~~
