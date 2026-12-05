# Exponential graphs, the MRB flat edge, and a five-vertex invariant

## The third arithmetic graph

The [summand and multiplicand growth notes](https://github.com/eliottcassidy2000/math/commit/e4173071bc62843ab41c1114b689fd1b3ab7fafe) classify additive saturation vs persistent holes under independent multiplication. Their [prime-exponent transport](https://github.com/eliottcassidy2000/math/commit/8cc23df0269909caa3bc9f39ed6149ea6a8abbd6) puts \(ab\) at the vector sum of the prime exponent vectors. A third graph uses the typed event \((a,k)\mapsto a^k\), \(a,k\ge2\). Keep the output arc \(a\to a^k\) marked by \(k\); the exponent is an external label, so the component statement below concerns base-to-output arcs, not a hypergraph joining the exponent vertex as well.

Write every \(n>1\) uniquely as \(r^e\) with \(r\) not a proper power and \(e\) the gcd of the prime valuations. Then:
- Within a ray \(r^e\), product is addition of exponents, and a power move multiplies the exponent. The exponential graph on that ray is exactly the directed divisibility order \(e\mid e'\), \(e<e'\); prime-exponent moves are its covers. All power moves preserve the primitive ray.
- The number of incoming marked power representations of \(r^e\) is \(\tau(e)-1\), counting the ordered roles of base and exponent. It is not the divisor count of \(r^e\).
- If one asks for a sum of two positive powers of \(r\) to remain exactly a power on that ray, the only possibility is \(r=2\) and \(2^i+2^i=2^{i+1}\). Divide by the lower power: for unequal exponents the remaining factor is 1 modulo \(r\), while equal exponents leave the factor 2. Thus no unequal-parent additive step stays in any pure power ray.
- \(a^b\) versus \(b^a\) reads \(u_a=\log(a)/a\) versus \(u_b\). The only tie at distinct positive integer bases is \(\{2,4\}\), by strict decrease of \(u_n\) for \(n\ge3\) and \(9>8\). In particular \(3^{1/3}>2^{1/2}=4^{1/4}>5^{1/5}\). More structurally,
\[
\frac{u_{a^k}}{u_a}=\frac{k}{a^{k-1}}\le1 ,
\]
and equality is exactly the flat power edge \(2\to4\). This pinpoints the plateau used in the [MRB alternating-gain strip](https://github.com/eliottcassidy2000/math/commit/d1eda55c7a931016abe43f373c6eeb23fa1595ad).

## Why five is special in two different ball-volume counts

The unit \(n\)-ball has volume \(V_n=\pi^{n/2}/\Gamma(n/2+1)\); see [DLMF](https://dlmf.nist.gov/5.19). The step-two ratio is \(V_{n+2}/V_n=2\pi/(n+2)\), so dimension 5 maximizes the odd subsequence, 6 maximizes the even subsequence, and \(V_5>V_6\) by \(\pi<16/5\). This is a different peak from the MRB one at 3.

The independent edge coordinates of an \(n\)-vertex tournament form an ambient Euclidean space of dimension \(\binom n2\), whose binary corners are the orientations. For \(n=5\), and only then for positive \(n\), half that edge dimension is \(n\). This puts the same \(5!\) that counts vertex permutations in the unit-ball formula \(V_{10}=\pi^5/5!\). The volume is for the continuous relaxation, not a count or a formula for the number of tournament classes.

## Exact geometry on the five-vertex board

Represent a labeled tournament by its real skew matrix \(S\), entry \(S_{ij}=1\) if \(i\to j\). Use the Euclidean norm \(\sum_{i<j}S_{ij}^2\) on its two-form. With \(e=\mathbf1/\sqrt5\) and \(W=e^\perp\),
\[
\Lambda^2\mathbb R^5=(e\wedge W)\oplus\Lambda^2W
\]
splits the ten coordinates into a four-dimensional cut part (determined by scores) and a six-dimensional cycle part \(\omega\). With an orientation on \(W\), Hodge star splits the latter into self-dual and anti-self-dual three-spaces; odd vertex relabelings interchange the two sides. Their order-independent norm gap is read by
\[
P(S)=\sum_{i=0}^4(-1)^i\operatorname{pf}(S_{\widehat{i}}),\qquad
\big|\|\omega_+\|^2-\|\omega_-\|^2\big|=\frac{2|P(S)|}{\sqrt5}.
\]
Indeed \(\omega\wedge\omega/2\) picks out the component of the ambient wedge square along the unit normal. Equivalently \(P\) is the Pfaffian after bordering \(S\) by a column of ones and its skew transpose. Each of the five 4-by-4 Pfaffians is odd, so \(P\) is odd and never zero. Relabeling by an odd permutation negates it and reversing every arc preserves it (it is quadratic in \(S\)); in particular an antimorphism of such a tournament is always even.

Exact census: enumerate the 1024 masks, coding arc \(i\to j\) for \(i<j\) by the corresponding bit in lexicographic edge order, then canonicalize by all 120 permutations. The following rows give canonical masks, score, \(H\), \(|\mathrm{Aut}|\), and \(|P|\):
\[
\begin{array}{r|c|r|r|r}
0&01234&1&1&1\\
2&11134&3&3&3\\
5&02224&3&3&3\\
11&01333&3&3&3\\
76&22222&15&5&5\\
4&11224&5&1&1\\
9&02233&5&1&1\\
40&12223&15&3&9\\
8&11233&9&1&3\\
10&11233&9&1&5\\
12&12223&11&1&1\\
41&12223&13&1&7
\end{array}
\]
\(H\) is obtained by checking the adjacency of consecutive vertices of each permutation; the automorphism count is the number of permutations preserving the mask. Thus the ordered pair (sorted outdegree sequence, absolute Pfaffian) determines the five-vertex isomorphism class. In the [old metagraph section](https://github.com/eliottcassidy2000/math/commit/1892c70ae6b707291b38acef0c8803faca9ad923), the four special nodes of tiling counts \(9,9,11,13\) now have absolute Pfaffians \(3,5,1,7\) in that order of increasing counts (the two nine nodes are distinguished by masks 8 and 10 here). Their score profiles are respectively \(11233,11233,12223,12223\); in particular both scalar counts failed to distinguish the two nines. The Hodge split does. This finite theorem does not establish reconstruction from the same observables at higher order.
