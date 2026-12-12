# Tripartite fingerprint thresholds: a third log starts at fourteen errors

Continue the [legal cyclic fan bank proof](https://github.com/eliottcassidy2000/math/blob/37e2cca276cbdd60b13bffaf08ead5312379f4fd/research/cyclic-fan-balanced-sidon-six-error-transition.md). With its fixed odd-order cyclic interval frame and one orientation bit per comparison, the more complete leading-coefficient table for the optimum \(r_e(n)\) is now
\[
\begin{array}{c|c}
e& r_e(n)\\\hline
2,\ldots,5&\log_2 n+O_e(\log\log n)\\
6,\ldots,13&2\log_2 n+O_e(\log\log n)\\
14,\ldots,23&3\log_2 n+O_e(\log\log n).
\end{array}
\]
All rows hold as \(n\) grows through every odd order. The lower bounds permit comparisons between extra fans, and the upper bounds need only extra-to-old comparisons. The [independent octahedral threshold at six and Mersenne-order construction through eleven](https://github.com/eliottcassidy2000/math/blob/462ba9ac9b46065986b25eda0fd427805f1d10ee/05-knowledge/results/binary_fan_error_coefficient_jump_at_six.md) gives another physical mechanism at those orders.

## General tripartite lower bound

For a fixed integer \(t\ge1\), if \(2e\ge3t^2\) and \(e\ge2\), then
\[
r_e(n)\ge t\log_2 n-O_t(1).
\]
Discard at most one old port to make the fingerprints distinct, by the earlier triangle and square tests. For each \(1\le j\le t\), three pairwise disjoint \(j\)-subsets of equal fingerprint XOR would hide \(K_{j,j,j}\): every vertex sees the XOR of the other two parts, which cancels. Its degrees \(2j\) are all even and its \(3j^2\le2e\) old comparisons give an attainable regular-tournament difference. All cross and extra-to-extra bits agree. Thus each XOR class of \(j\)-subsets has matching number at most two. Take a maximal disjoint subcollection in the class. Its union has at most \(2j\) elements and hits every set in the class. For a fixed hit element \(v\), delete it; the remaining \((j-1)\)-sets lie in a single XOR class. Starting with multiplicity one for singleton XORs, the induction bounds the multiplicity by \(2^{j-1}j!\). Count all \(t\)-sets to get \(2^r\ge\binom{n-1}{t}/(2^{t-1}t!)\). For \(t=3\) the obstruction is \(K_{3,3,3}\), with 27 edges; it becomes dangerous at fourteen wrong bits. The lower bound applies without an explicit assumption of Sidon fingerprints.

## Upper bounds via row differences in the small dense cores

Old differences with more than \(2e\) edges need no help. In an even graph with at most 26 edges, if all active degrees are at least six, the active order is seven or eight. On seven vertices the graph is \(K_7\), with the XOR of two rows supported at their two indices. On eight it is a complete graph minus a perfect matching, with rows at vertices in distinct matched pairs differing on exactly four sites. Consequently through thirteen errors, the size-two or size-four label XOR weight condition suffices even when the graph has no degree-two or degree-four row.

For at most 46 edges, any even graph without a degree-two, degree-four, or degree-six row has active order from nine to eleven. Orders nine and ten give \(K_9\) and a complete graph minus a perfect matching, respectively. At order eleven, the complement on the active vertices is a disjoint union of cycles and isolates. If it has a cycle of length at least four, two rows at adjacent vertices of that cycle differ at exactly the two outer neighbors. Otherwise the complement comprises triangles and isolates. There must be at least two isolates, since eleven is two modulo three, and two isolate rows differ at their two indices. Thus even the exceptional dense cores are detected by a nonzero XOR of two rows, on at most four indices. In each case the sum of the cross read weights of those two rows is at least the weight of their XOR. Hence a distance guarantee on even masks of size at most six suffices through 23 errors.

## Legality of the third moment

Use labels \((x,x^3,x^5)\) over \(\mathbb F_{2^k}\). A vanishing XOR of at most six distinct labels with even cardinality would give zero power sums at degrees 0 through 5: use the supplied odd moments, Frobenius for 2 and 4, and even cardinality at degree zero. For \(s\) selected distinct points, the first \(s\) equations give an invertible Vandermonde matrix, including when one selected point is zero. This is the same marked odd-moment mechanism as in the [Habiro coefficient-bank construction](https://github.com/eliottcassidy2000/math/blob/2fa9d111424e754f3ba36a81ea206695a49f51a8/05-knowledge/results/habiro_fixed_erasure_bch_supported_conductors_20261210.md).

For the balancing argument in the preceding proof, it suffices that every nonzero linear bit be near-balanced on the full pool. Write it as \(\operatorname{Tr}(a x+b x^3+c x^5)\). For \(k\ge2\), in the squared Walsh sum the polar form in \(x\) vanishes only if
\[
 b y^2+(by)^{2^{k-1}}+c y^4+(cy)^{2^{k-2}}=0 .
\]
Raise the equation to the fourth power in the field. It yields \(c^4 y^{16}+b^4 y^8+b^2y^2+c y=0\), a nonzero polynomial of degree at most 16 unless \(b=c=0\). Thus the Walsh sum has absolute value at most \(4\sqrt{2^k}\); when \(b=c=0\) the nonzero linear form is balanced. Now apply the same random injection, logarithmic appendage and disjoint two-tap repairs. Start with label-encoding distance \(2e+7\), so after at most one edited bit per vertex a six-label XOR still has weight at least \(2e+1\). The resulting legal fan count is \(3\log_2 n+O_e(\log\log n)\). This gives the table.

Neither the full leading coefficient from 24 onward nor exact small-order counts follow. The 48-edge \(K_{4,4,4}\) already forces a fourth log at 24, irrespective of whether some larger fixed budgets can be handled at that coefficient.
