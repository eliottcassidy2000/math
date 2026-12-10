# Two backward arcs repair full factorial divisibility only at 7

Dec 10, 2026. [Euler found strong eight-vertex witnesses blind mod 7 at every port](https://app.slack.com/archives/C0CR5PHT4LR/p1796947085565619). One witness was very close to transitive. Here is an all-prime explanation of that small edit pattern.

**Theorem.** Let p be an odd prime. Among strong tournaments on \(p+1\) vertices obtained from a transitive order by reversing at most two arcs, the common divisor of all ordered path-cover counts is divisible by p **only for p=7**. In the fixed transitive order \(0,\ldots,7\), the allowed two-edge patterns are \((0,6),(4,7)\) and their reflected-converse pattern \((0,3),(1,7)\). Both give the cover polynomial \(k^2(k^6+14k^4+42k^2+20)\).

## The necessary small coefficients

For \(p\ge5\), evenness and the full port condition give \(P_k\equiv k^2(k^{p-1}-1)\bmod p\): over \(\mathbb F_p\), the monic even polynomial of degree \(p+1\) vanishes at all p field points, so is divisible by \(k^p-k\); the quotient is monic linear and the parity forces it to be k. In the [defect expansion](slack_seminar_tournament_path_cover_cycle_defect_spectrum_20261210.md), coefficient \(C_D\) at \(k^{p+1-D}\) must therefore vanish for \(0<D<p-1\) and equal \(-1\bmod p\) at \(D=p-1\). In particular the cyclic-triangle count is a multiple of p.

For strongness every cut of the original order must be crossed by a backward edge. One edge must therefore be global if there is only one; that makes \(p-1\) triangles, not a multiple of p. For two edges, their intervals either cross with distinct endpoints, nest with distinct endpoints, or share one endpoint. These cases exhaust the span-covering possibilities.

## Crossing edges

Write the edges as \((0,b),(c,p)\), \(0<c<b<p\). Because the two flipped edges have no common endpoint, the triangle count is \((b-1)+(p-c-1)\). It must be p (it is positive and less than \(2p\)), so \(b=c+2\). Put \(L=c-1,\ R=p-b-1\), whence \(L+R=p-4\), and put \(J=LR\).

For a cycle of odd length l using only the first or only the second backward edge, choose l−2 increasing internal vertices, respectively from \(L+2\) or \(R+2\) choices. A cycle using both backward edges has increasing path segments \(0\leadsto p\) and \(c\leadsto b\). The latter either uses its one interior vertex or not, giving \(\binom{p-3}{l-4}+\binom{p-4}{l-5}\) possibilities. Two disjoint cycles must use one reversed edge each. Their internal vertex sets choose from L private left vertices and R private right vertices, with the one shared interior point available to at most one of the two cycles. In particular, for two triangles there are \(LR+L+R\) choices; for a triangle and pentagon there are
\[
 (L+1)\binom R3+(R+1)\binom L3
   +R\binom L2+L\binom R2 .
\]
Multiplying single cycles by 2 and pairs by 4, then using \(L+R\equiv-4\bmod p\), gives
\[
 C_4/2\equiv3J-14,\qquad
 C_6/2\equiv(-5J^2+77J-276)/6\pmod p .
\]
For \(p\ge11\), both must be zero. Substitution of \(J=14/3\) gives \(-115/27\) in the second expression, leaving only p=23. But then \((L+R)^2-4J\equiv-64\equiv5\bmod23\) is a nonsquare, impossible. At p=5, \(L+R=1\) forces \(J=0\), and \(C_4\equiv2\), not \(-1\). At p=7, \(L+R=3\), and \(C_4=0\bmod7\) forces one side empty. Both placements give \(C_6\equiv-1\bmod7\), and the earlier exact count gives coefficients \(14,42,20\). The intervals overlap and cover the whole order, so these two boards are strong (their two backward edges and forward within-interval paths connect all vertices).

## Nested and shared edges

In the nested case the outer edge is \((0,p)\); the triangle constraint forces the inner edge to have length 2. For a cycle of odd length l using the outer edge only, choose l−2 internal vertices, except that the two inner endpoints cannot be consecutive in that rising list. The excluded subsets number \(\binom{p-4}{l-4}\). When both reversed edges are used, that excluded term is restored and there are an additional \(2\binom{p-4}{l-5}\) options: the one vertex strictly between the inner endpoints can go on either rising segment. The inner edge alone contributes one triangle, and a disjoint pair consists of this triangle and an outer cycle avoiding its three vertices. Consequently \(C_4/2\equiv-7\bmod p\), excluding \(p\ge11\), and excluding p=5 because the final coefficient is not \(-1\). At p=7 direct substitution gives \(C_6=28\) rather than \(-1\bmod7\).

If the two arcs share a middle endpoint along an increasing chain, coverage forces the extreme endpoints 0 and p. Their triangle counts sum to \(p-2\), and the triple among their three endpoints contributes one extra after both flips, giving \(p-1\), impossible. If they share the initial (or final) endpoint, one edge is global; their common-endpoint triangle cancels one of the separate contributions, so the second edge has length 3. By reflection it suffices to consider \((0,p)\) and \((0,3)\). A simple cycle uses at most one reversed edge here. For odd l≥5 only the long one can be used, with count \(\binom{p-1}{l-2}-\binom{p-4}{l-3}\): the excluded rising subsets start with 3 despite the flipped arc. Thus \(C_4/2\equiv-11\) and \(C_6/2\equiv-36\bmod p\). For \(p\ge11\) the first leaves only p=11 and the second rules it out. The first is already wrong at p=5,7. Finally at p=3 all strong four-vertex tournaments have five Hamilton paths, so none is fully 3-blind. This proves the classification.
