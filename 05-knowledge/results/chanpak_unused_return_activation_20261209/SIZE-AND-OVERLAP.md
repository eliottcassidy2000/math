# Orders, odd-cycle overlap, and the branching threshold

Companion to [the unused-return activation](README.md). These are exact structure and size statements; the conjectured cofinite spectrum is not proved.

## 1. Which order is being bounded?

If \(q\) is attained at all, there is no maximal order among unrestricted witnesses: add an arbitrary ordered prefix of universal sources. Instead strip every singleton strongly connected component (SCC) and call the remaining order **essential**. The SCCs occur in a unique ordinal order, and each Hamilton path is an independent concatenation of their paths. Hence the count is a product, stripping preserves it, and each non-singleton factor has order at least three.

[Busch's exact strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/#page=3) is \(5^{(n-1)/3}\) for \(n\equiv1\bmod3\), \(3\cdot5^{(n-3)/3}\) for \(n\equiv0\bmod3\), and \(9\cdot5^{(n-5)/3}\) otherwise, for \(n\ge3\). In particular \(n\le1+3\log_5 h\) at strong count \(h\ge3\). A component of count 3 is a directed triangle; for \(h\ge5\) the last inequality gives \(n<3\log_3 h\), since \((3/\log3-3/\log5)\log5>1\). Thus the essential order is at most \(3\log_3 q\), with equality precisely when all components are triangles (including the empty essential core at \(q=1\)). For primes and seven times a prime, the only possible witness after stripping is strong because 7 is not realizable as a factor. For prime 7 or the forbidden count 21 this is an implication, not existence. The true lower-order question requires maximizing \(H\) in fixed order or constructing efficiently: the elementary \(q\le n!\) gives \(n\ge(1-o(1))\log q/\log\log q\). The unrestricted minimum is attained at a singleton-free core for \(q>1\), if one exists.

This gives a finite exact decision algorithm for any particular \(q\): enumerate through \(\lfloor3\log_3 q\rfloor\), or use the stronger individual allowance if the factorization calls for a strong witness. Compute each count by subset DP. The proof of termination is not a proof that all large targets are accepted.

**Sharp capacities for a smooth family.** Let \(p\) run over \(3,5,11,17,19,29\), with capacities \(c(p)=3,4,5,6,6,7\) respectively. These are the largest orders permitted by Busch at those values, and all six have actual strong witnesses, shown as outgoing masks:
\[
\begin{array}{c|l}
3&2,4,1\\5&2,4,9,3\\11&6,12,8,17,7\\
17&2,4,9,19,39,15\\19&6,12,8,17,39,15\\
29&6,4,8,19,39,79,31
\end{array}
\]
Each contains the literal cycle \(0,1,\ldots,n-1,0\). For each of these primes \(c(p)-3\log_5 p\ge1/2\). Consequently, for a strong count formed from at least two such prime factors, with multiplicity, the sum of their capacities is at least \(1+3\log_5 h\). For one prime apply its exact allowance. Applying this to each SCC proves the exact maximal essential order
\[
 \max n_{\mathrm{ess}}(q)=\sum_p c(p)\,v_p(q)
\]
for every positive \(q\) supported on those six primes. The reverse inequality is the explicit ordinal product of the listed strong factors. This is not an exact least-order formula; assembling factors separately need not minimize order.

## 2. An \(s\)-cut cycle dictionary, with the open-path remainder

In a tournament of order \(s\ge3\), cut each directed spanning cycle at each of its \(s\) arcs. Every cut gives a different Hamilton path, and any given path in this image has a unique closing arc from last vertex to first. Thus
\[
 H=sC+O,\qquad O=\#\{\text{Hamilton paths whose first vertex beats their last}\}.
\]
It is the closing arc that is removed from the *route*, not necessarily reversed in the ambient tournament. Reversing a chord in the tournament changes all paths using that comparison. This gives a literal relationship to the degree-two Moore odd-cycle view: the \(s\) states around each closed route are cuts; the endpoint orientation singles out the additional open routes. It is not a partition of all paths into \(C\) copies unless \(O=0\). And a marked forced return can be cut once (as opposed to \(s\) times), as in the proved [cycle compiler](../../../session212/cycle-bridge/PROOF.md).

The activation keeps \(C\) fixed when moving its width split, but a later activation distinguishes those choices. The cycle count plus one scalar open-path remainder does not remember the next eligible splice.

## 3. Why entirely suppressing disjoint odd cycles also suppresses programmability

**Theorem.** Among tournaments with no two vertex-disjoint directed triangles, the number of distinct Hamilton-cycle counts at most \(X\) is \(O((1+\log(X+2))^7)\). The same polylogarithmic bound holds for Hamilton-path counts in the subclass where no vertex hits all directed triangles. The constants are absolute. In particular an integer-universal cycle compiler cannot avoid disjoint odd-cycle configurations on almost all its output counts.

A directed cycle has a directed triangle on a subset of its vertices, since tournaments without directed triangles are transitive. Thus in the stated class no two directed cycles are vertex-disjoint. If some vertex hits every triangle, deleting it leaves a transitive tournament; every spanning cycle must traverse that remainder along its unique Hamilton path, so \(C\le1\).

Otherwise the pairwise intersecting triangles have a collection with empty total intersection and union \(B\) of at most six vertices. If two triangles meet in one vertex, add a third missing that vertex; it hits the original two at different sites and adds at most one vertex. If every two distinct triangles meet in at least two vertices, write two as \(abc,abd\); triangles omitting \(a\) and \(b\) must be \(bcd,acd\), respectively. The union then has size four. Every \(v\in B\) is avoided by one selected triangle. The vertices outside \(B\) are transitive, and no triangle contains \(v\) and two vertices outside \(B\), since that triangle would miss the selected triangle avoiding \(v\). Therefore \(v\) has one monotone cut on the outside chain. At most seven intervals between the cuts remain, each a transitive module with constant exterior contacts. There are finitely many skeleton types with these six named marks and seven bands.

In a spanning directed cycle, between successive marked vertices the path is increasing on the outside chain. Each band has at most six runs. In a compressed cyclic word, a band of width \(w\) visited \(j\) times supplies \(j!\,{w\brace j}\) assignments to nonempty increasing runs. If any feasible cycle uses \(j\ge2\) runs and \(w\ge6\), then this factor is at least \(2^{w-j+2}-2\), by fixing one label in each of \(j-2\) runs and dividing the rest between the other two. Hence \(C\le X\) bounds every active width by \(4+\log_2(X+2)\). A band used only once in every feasible cycle can be truncated to width six whenever larger: this retains exactly the feasible compressed words and their multiplicities. Zero-cycle values add only one value. Counting width vectors gives the bound for cycles.

For paths in the no-common-vertex subclass, every nontrivial SCC contains a triangle; hence there is exactly one such SCC, and deleting the singleton SCCs preserves \(H\). The core still has the no-common-vertex property because every triangle is in it. Busch bounds its order by \(1+3\log_5 X\); now simply count width vectors. No claim is made about the density of path counts for the separate one-feedback-vertex subclass. This argument explains why allowing the odd-cycle ledger to contain interacting packs is not optional if a construction starts from universal cycle decoding.

## 4. How many new marks could pay for a cofinite grammar?

A fixed-root activation, even at unlimited depth, cannot give a cofinite grammar from a finite seed bank. Each activation adds \(j=\ell+r+2\ge4\) vertices with \(j-3\) ordered width splits. Its child of order \(n'\) has at least \(2^{n'-2}\) paths: in the main identity use \(P_2(D)\ge2^{|D|}\) from the empty cycle collection. Thus any child of count at most \(X\) has \(n'\le2+\log_2 X\).

If each step additionally admits \(b\) possible marked continuations, the presentation series, including the empty word and ignoring the fixed initial order, is bounded coefficientwise by
\[
 {\cal W}_b(z)=\frac1{1-bz^4/(1-z)^2}.
\]
For fixed-root \(b=1\), its unique smallest-modulus pole is \(z=\varphi^{-1}\); the coefficient growth \(O(\varphi^n)\) gives \(O(X^{\log_2\varphi})\) distinct counts. The denominator root is simple, and uniqueness on its circle follows since lengths 4 and 5 both occur. For \(1\le b<4\), take \(z>1/2\) still below the first positive pole and sum the series to get \(O(X^{-\log_2 z})=o(X)\). Exactly \(b=4\) reaches the binary information threshold in this presentation bound. This does **not** imply four marks actually yield \(2^n\) different counts or cover an interval: one must prove which choices survive projection to the path count. Four literal choices are available, for example, retaining \(a\) or re-marking \(s,t\), or the first vertex of \(I\). The critical branching calculation says why the split control by itself, even though it is exact and physically reusable, needs to be combined with re-marking or a richer template. The next useful target is a bounded inverse entry rule for that richer grammar.


## 5. The first actual re-marking decision is a dyadic digit

For a child \(Y=T_1\) of order at least five, the four representative deletions have the following cycle counts:
\[
 C(Y-a)=H(D-a)\quad\text{(odd)},\qquad C(Y-s)=C(Y-t)=0.
\]
Without \(a\), the only return over the ordinal spine uses \(t\to s\). Without \(s\), \(I\) has no incoming comparisons from outside \(I\); without \(t\), \(J\) has no outgoing comparisons. For \(i\) the first vertex of \(I\), if \(\ell\ge2\), \(C(Y-i)=H(D-a)+H(D)\) is even. If \(\ell=1\), then \(C(Y-i)=H(D-a)+H(D)-s_a(D)\), where \(s_a(D)\) counts paths starting at \(a\): on the new return directly from \(s\) into \(D\), these are precisely the paths rejected by the missing \(s\to a\). The mirror test at a right band of width one uses paths ending at \(a\).

For any tournament \(A\) of order at least three, the cycle-packing formula gives \(P_2(A)\equiv4C(A)\pmod8\) at odd order and \(0\pmod8\) at even order. All packs except a single spanning odd cycle contribute multiples of eight. It follows that at even \(|Y|\), re-marking \(a\) forces the next coefficient to have valuation exactly \(2\), re-marking \(s\) or \(t\) forces valuation at least \(3\), and re-marking \(i\) is decided by the one-bit boundary test above. At odd \(|Y|\) all marks have valuation at least \(3\), since \(C(Y)\) itself is even. This is an actual physical, selectable distinction between the prospective continuations, not just a count of branch names. For a requested deficit whose 2-adic valuation is \(v\ge4\), the even-order old-root route forces the next padding sum to be \(v-2\); the odd part of the deficit must still choose a compatible core. This is the remaining absolute-placement requirement, not a proof of cofinite coverage.
