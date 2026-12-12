# Near-minimum Chan–Pak cores have exact polynomial counts

2026-12-12. Revives [Session 133’s exact core floor](session133_fractran_spectrum_refinement_20261101/core_reduction/THEORY.md). By a core we mean a tournament with no singleton strongly connected components. We count ordinary unlabelled isomorphism classes, not marked or pointed classes. Let \(g(N)\) be the minimum Hamiltonian-path count among cores of order \(N\).

**Theorem.** For every fixed \(C\ge1\), the number of order-\(N\) core classes with \(H\le Cg(N)\) is eventually a quasipolynomial of period dividing three. It has an exact finite binomial-sum formula, and on each residue class modulo three its degree is given by just three numbers, from strong orders 4, 5, and 6. For each residue of \(N\), the entire set of ratios \(H/g(N)\) in the band also eventually stabilizes. This is a count of near-floor cores at a given order, not a proof of the Chan–Pak spectrum conjecture.

## The finitely supported defect word

Define \(w(U)=H(U)/3^{|U|/3}\) for a strong component. The directed triangle has weight 1. Put
\[
 \alpha=\frac{5}{3^{4/3}},\qquad
 \beta=3^{1/3},\qquad
 \eta=\frac53.
\]
By [Busch’s exact strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3), every nontriangle strong component has weight at least \(\alpha>1\), and the minimum weight among such components of sizes \(1,2,0\bmod3\) is respectively \(\alpha,\beta,\eta\), attained at orders 4, 5, and 6. Indeed each weight floor increases by \(5/3\) when the order increases by three. The minimum is also bounded below exponentially in the component order.

For \(N\ge6\), write \(r=N\bmod3\). Session 133 gives \(g(N)=\alpha^r3^{N/3}\). A core is an ordered join of its SCCs, so its normalized weight is the product of the component weights. Delete all triangle entries from the ordered list of SCCs, retaining a word \(U=(U_1,\ldots,U_d)\) of nontriangle isomorphism classes; call \(s=\sum_i|U_i|\) and \(w(U)=\prod_i w(U_i)\). With the empty word allowed, the constraints are exactly
\[
 s\equiv r\pmod3,\qquad w(U)\le C\alpha^r,\qquad s\le N.
\]
Each individual weight is at least \(\alpha\) and grows at least exponentially with its order. Thus for fixed \(C\) the admissible defect words without the last constraint form a **finite** inventory, independent of \(N\).

If \(s\le N\), insert the \((N-s)/3\) triangles in the \(d+1\) gaps of the ordered word. There are
\[
 \binom{(N-s)/3+d}{d}
\]
possible insertions. The unique ordered SCC decomposition recovers the word and gap counts, including when some defects are isomorphic. Sum this expression over the admissible words with \(s\le N\). Eventually this last restriction disappears, giving the asserted quasipolynomial. Each word contributes a single ratio \(w(U)/\alpha^r\), so the ratios themselves stabilize. The leading coefficient on residue \(r\), if the degree is \(D\), is the number of allowed words of length \(D\) divided by \(3^D D!\).

## A closed test for the degree

For a word of length \(d\ge1\), the least weight of residue \(r\) is
\[
 \alpha^d\begin{cases}
 1 & r-d\equiv0\pmod3,\\
 \beta/\alpha & r-d\equiv1\pmod3,\\
 \eta/\alpha & r-d\equiv2\pmod3.
 \end{cases}
\]
Start with \(d\) order-four components. Changing one to order five or six adds residue 1 or 2 and multiplies by \(\beta/\alpha\) or \(\eta/\alpha\). Any combination of both changes, or three equal changes, can be removed while preserving residue and decreasing weight. Two order-six changes cost more than one order-five change, and two order-five changes cost more than one order-six change: \((\eta/\alpha)^2>\beta/\alpha\), \((\beta/\alpha)^2>\eta/\alpha\). So one change suffices in the minimum. Orders above 6 cannot be cheaper at their residue. The degree \(D\) is thus the largest \(d\) passing this weight test against \(C\alpha^r\), with the empty word also allowed when \(r=0\). At \(C=1\) this recovers the original extremizer degrees \(0,1,2\).

## The band \(C=4/3\) explicitly

Since \(\alpha^2>4/3\), on residue \(r\) the length is at most \(r+1\). The degree test and the individual order floors leave only the following:
* \(N=3k\): all triangles, one class.
* \(N=3k+1\): one order-four defect (height 5) and the rest triangles, \(k\) classes.
* \(N=3k+2\), \(k\ge2\): two order-four defects, or one order-five defect of height 9 or 11, and the rest triangles. The corresponding heights are \(25\cdot3^{k-2},27\cdot3^{k-2},33\cdot3^{k-2}\).

There are two strong order-five isomorphism classes of height 9 and one of height 11. This can be replayed by enumerating the 1,024 orientation masks on five vertices, retaining the ones with all vertices mutually reachable, and canonicalizing against the 120 relabelings while counting directed Hamilton permutations. The full strong histogram is \(9:2,\ 11:1,\ 13:1,\ 15:2\). Hence the number of classes in the band on this last residue is exactly
\[
 \binom{k}{2}+3k .
\]
The exact height inventory and ordinary count are distinct outputs; no new globally forbidden integer is inferred.
