# Rebasing a binary quotient forces a nonzero mixed-prime Hamilton drift

Let the deck of a strongly connected binary cyclic-layer digraph be
\[
 A=P\times Q,\qquad Q=(\mathbb Z/2)^d,\quad P\text{ a finite }p\text{-group},\quad p\text{ odd}.
\]
A band has base \(b_i\) and may have alternative \(b_i\delta_i\). In \(V=P/\Phi(P)\), let \(E\) be the span of the hidden differences, i.e. those with zero \(Q\)-component.

**Theorem.** If \(d\ge3\) and \(\operatorname{codim}_V E\le1\), the digraph has a forward Hamilton cycle. There is no neutrality or safe-peeling assumption on the visible mixed-order bands. The bound \(d\ge3\) cannot be dropped for this forward-cycle assertion: a 36-vertex rank-two strongly connected example is below. Neither result settles undirected [Lovász](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture) generally.

The proof combines the [Frattini return test](https://github.com/eliottcassidy2000/math/commit/8e0146db14dc7f0dc0c616844c798a73867c3f46) with [Gauss's exact binary minimum-switch character product](https://github.com/eliottcassidy2000/math/commit/b44cb0bed21ce695e43af6ae7ad931d82776916b). The new move is to switch which matching is called the *base*, without changing any graph edges. This controls which marks meet the same character and can force the missing odd-prime drift.

## 1. Exact drift product for one choice of bases

The case \(E=V\) already follows from the Frattini test and the prime-order quotient cycle theorem. Otherwise identify \(V/E\cong\mathbb F_p\), and denote by \(a_i\) the scalar \(P\)-image of \(\delta_i\), by \(w\) the scalar sum of the base labels, and by \(u_i\in Q\) the quotient difference. For hidden bands \(a_i=0\). Let \(c=\sum_i b_{i,Q}\), \(G=Q/\langle c\rangle\), \(N=|G|\), and \(b=|\langle c\rangle|\). A visible direction is active if its image \(\bar u_i\) is nonzero in \(G\). These images span \(G\). We will use quotient Hamilton cycles with the minimum \(N-1\) switches relative to the chosen base.

Each lifted transposition orbit in a marked quotient band changes exactly two quotient edges, so adds \(2a_i\) to the scalar drift. Each geometric tree edge in direction \(\bar u_i\) has \(b\) distinct orbit labels in band \(i\). Thus, in \(\mathbb Q[z]/(z^p-1)\), the number of these quotient cycles in each drift class is given exactly by the coefficients of
\[
 z^{|Q|w}\frac{2^{N-1}b^{N-1}}{N}
 \prod_{\substack{\chi\in G^*\\\chi\ne0}}
       \left(\sum_{i:\chi(\bar u_i)=1} z^{2a_i}\right).
\]
This is the weighted character product with one indeterminate per band, specialized to the corresponding scalar marks. Every coefficient is nonnegative; the exponent is just the drift accumulated along the quotient cycle. The constant monomial counts quotient cycles that do not lift to a Hamilton cycle along that walk; every nonconstant class does. If \(P\) is cyclic and there are no hidden switches, the aligned lift of each quotient cycle is unique, so in that case these coefficients also give the corresponding number of actual Hamilton cycles.

In particular **two active bands with unequal marks suffice**. Their two directions admit a common character taking value 1 on both, whether the directions are equal or distinct. Hold every other factor fixed and change the choice in that one factor. This gives two different drift residues, since 2 is invertible mod \(p\), so at least one is nonzero. No cancellation or asymptotic equidistribution argument is needed. If all active marks are one common value \(a\), the unique drift among minimum cycles for those bases is \(|Q|w+2(N-1)a\).

## 2. Forcing two different marks by relabeling the bases

Rebase any set \(I\) of visible bands, exchanging its base and alternative. The graph is unchanged. Its labels now satisfy
\[
 c'=c+\sum_{i\in I}u_i,\qquad
 w'=w+\sum_{i\in I}a_i,\qquad
 a'_i=(-1)^{[i\in I]}a_i,\qquad u'_i=u_i .
\]
The last identity uses \(Q\)'s exponent two; on the \(P\)-side it suffices to work in the Frattini quotient. Active now means \(u_i\notin\{0,c'\}\). Strong connectivity implies that \(c\) and the \(u_i\)'s span \(Q\), and that \(w\) and the \(a_i\)'s do not all vanish (otherwise every return would be confined to a proper subgroup modulo \(\Phi(P)\)).

* If all \(a_i\) are zero, \(w\ne0\), and the base term \(|Q|w\) already lifts every quotient minimum cycle.
* If the active marks already disagree, use the two-mark argument.
* Suppose the active marks all equal a nonzero \(a\). If \(c=0\), choose three bands with independent directions \(u,v,u_3\) and rebase the first two. In the new frame \(c'=u+v\), the rebased band in direction \(u\) and the unchanged one in direction \(u_3\) are both active, with marks \(-a,a\). If \(c\ne0\), choose \(u\notin\langle c\rangle\) and \(v\notin\langle c,u\rangle\), possible since \(d\ge3\). Rebase only the band with \(u\). Then \(c'=c+u\) and the chosen \(u,v\) stay active, again with opposite nonzero marks.
* The remaining case has all active marks zero but some nonzero visible mark. That mark must have \(u_i=c\ne0\). Rebase any active zero-mark band with direction \(u\). At \(c'=c+u\) the two bands of directions \(c,u\) are both active with different marks.

This proves the theorem. It can use a mixed deck on which no individual Sylow is safe in the earlier greedy sense.

## 3. Sharpness and an explicit rebased cycle

For sharpness take \(A=\mathbb Z_3\times\mathbb F_2^2\), three zero base bands, and just two alternatives \((1,e_1)\), \((1,e_2)\) on bands zero and one. These two elements generate \(A\). Both have order six and each band has exactly two translation orbits, so there are exactly 16 products of perfect band matchings. The list of orbit lengths of \(0\) in their return permutations is
\[
 \begin{array}{c|rrrr} \text{length}&1&4&6&9\\ \hline \text{multiplicity}&4&4&5&3.\end{array}
\]
For literal replay, index a label by \((h,x)\in\mathbb Z_3\times\{0,1,2,3\}\). For \(d=1,2\) record the two orbits of the permutation \((h,x)\mapsto(h+1,x\mathbin{\mathrm{xor}}d)\). For each of the 16 choices of an orbit subset in both permutations, apply the first permutation only on its selected orbits, then the second only on its selected orbits, and measure return time to \((0,0)\). No length is 12, so the original 36-vertex layered digraph has no forward Hamilton cycle. This is not a counterexample for the underlying undirected graph.

For the rebasing mechanism itself use \(A=\mathbb Z_7\times\mathbb F_2^3\), three zero bases and differences \((1,e_i)\). In the original frame every quotient minimum cycle has drift \(2\cdot7=0\bmod7\), and neither Sylow is safe. Rebase bands zero and one. Here \(c'=e_1+e_2,\ w'=2\). Use one projected switch from the first band and two from the third, the two parallel switches and a transversal, giving drift \(16+2(-1+2)=4\bmod7\). In original labels \(x\in[0,7]\) for \(Q\), the actual choices are: band zero uses its alternative except at \(x=0,1\); band one always uses its alternative; band two uses its alternative at \(x=2,3,6,7\). The quotient start order is \(0,2,4,6,1,3,5,7\), and the 24-step scalar drift is 4. Exact replay visits all 168 vertices and closes.

Three archive draws: [March's Walsh factorization of tournament OCF](https://github.com/eliottcassidy2000/math/commit/3d72ca09cf120fafa1a9e2ad58cc6727ef5e689e) suggested taking the entire character product before specializing marks; [October's marked Paley trace packet](https://github.com/eliottcassidy2000/math/commit/1ba9d104df6ab893a948441fca3de1ca6695c202) distinguished signals that survive or disappear under an arithmetic reduction, here the two band marks modulo \(p\); and [November's tournament near-join](https://github.com/eliottcassidy2000/math/commit/de52befa0aee280e740bc9ba8d700d5a65847d76) suggested changing a base chart before repeating a counting argument that has stalled in the original chart. The binary dependency-decoder and the ternary orientation obstruction further motivated a coefficientwise positive transfer, rather than inferring a nonzero drift from marginal cycle counts.
