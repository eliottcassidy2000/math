# VNP completeness survives normalized tournament weights outside characteristic two

December 7, 2026. This strengthens the [independent arc-weight projection](../chanpak_tournament_sl2_20261124/WEIGHTED-COMPLEXITY.md) and the [run-interpolation permanent reduction](../tournament_count_permanent_eth_20261130/README.md). No resolution of VP versus VNP is assumed or obtained.

In the universal normalized polynomial \(P_n\), the two directions of every pair have weights \(z\) and \(1-z\); sum the path weights over all vertex orders. A Boolean specialization gives the ordinary path count of a particular tournament. In contrast to arbitrary independent arc weights, one cannot set both directions to zero.

**Theorem.** Outside characteristic two the family \(P_n\) is VNP-complete under polynomial arithmetic circuit reductions. In characteristic two it is the constant polynomial 1. The new reduction uses only a factor 2 and two coefficients of degree \(O(n)\), not a factorial factor; hence it also works over small odd finite fields.

## The extra vertex makes reversal add rather than cancel

Take \(m\) labelled blocks \(I_i,O_i\) with one distinguished triple \(I_0,C_0,O_0\) instead of a pair. Total order is \(2m+1\). Assign normalized weights:
* on \(I_i\to O_i\), \(i\ne0\), and on \(I_0\to C_0\to O_0\), weight \(t\), and \(1-t\) on the reverse;
* on \(O_i\to I_j\) for \(i\ne j\), weight \(u x_{ij}\), and \(1-u x_{ij}\) on the reverse;
* on all other pairs take one direction of weight 1 and the other 0, arbitrarily.

Let \(P(t,u,X)\) be the resulting specialization of \(P_{2m+1}\). Then, as an identity with integer coefficients,
\[
 [t^{m+1}u^{m-1}]P(t,u,X)=2\sum_{\pi\in S_m}
       \prod_{j=1}^{m-1} x_{\pi_j,\pi_{j+1}}.
\]
To achieve the indicated \(t\)-degree, a path must use all the marked edges, and the two edges of the triple force all of it to be consecutive. Contract each forced block in the path. To obtain the \(u\)-degree every inter-block transition must be of the marked \(O\)-to-\(I\) type, in either direction. This forces either all blocks forward or all blocks backward: mixed transitions would be \(O\)-to-\(O\) or \(I\)-to-\(I\), of \(u\)-degree zero. Each forward order contributes the monomial on the right, and its fully reversed order contributes the same monomial with sign \((-1)^{(m+1)+(m-1)}=+1\). With only pairs the total number of reversed marked factors would be odd and the entire extraction would cancel. Direct enumeration on \(m=2,3\) confirmed all forward monomials with coefficient 2 and no additional terms.

The generic directed Hamilton-path polynomial on the right specializes to the generic directed Hamilton-cycle polynomial on one fewer label: split the root of the cycle into a source and sink with the corresponding outgoing and incoming variables, and set all forbidden arcs to zero. Cut at the root to get each cycle exactly once. [Valiant's original completeness theorem](https://sites.math.washington.edu/~billey/colombia/references/valiant.completeness.1979.pdf) gives VNP-hardness. Given a circuit for \(P_{2m+1}\), computing this coefficient is polynomial overhead: simulate every gate in the truncated ring modulo \(t^{m+2},u^m\), using the list of coefficients of each gate as its state. This is a circuit reduction, not a claim of a direct variable projection. It works without interpolation over a field with many points. Divide the final coefficient by 2 when allowed. For VNP membership, sum over Boolean position-by-label arrays, check each row and each column has exactly one 1 by polynomial-size products of indicator literals, then multiply the arc read for each consecutive position pair. This gives a polynomial-degree VP summand and sums each word once.

## The characteristic-two boundary

The polynomial is multiaffine in the original \(z\)'s. All Boolean evaluations are odd by Rédei, so they are all 1 mod 2, and Boolean-cube evaluation uniquely determines a multiaffine polynomial over every field. Consequently \(P_n=1\) in characteristic two. Over the integers, the extracted coefficient is even: to obtain parity of the directed path count from that extraction one must keep the coefficient modulo **four** before dividing. This is an integer precision statement, not a complexity claim for circuits over rings.

More generally reversal gives \(P_n(z)=P_n(1-z)\) over the integers. When 2 is invertible, centering the variables at \(1/2\) kills every odd total degree. The extra vertex in the distinguished block is precisely what moves the wanted coefficient into an even degree. This is a case where the sign symmetry can be made to preserve information rather than erase it.

## Connection to 3-SAT and the physical boundary

Compose the classical [SAT-to-directed-Hamiltonicity reductions](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) with root splitting and the displayed coefficient identity. A 3-CNF is satisfiable exactly when the corresponding coefficient evaluated at the digraph's Boolean arcs is nonzero over characteristic zero. This is a decision reduction; it does not assume parsimonious counts for Karp's SAT reduction. The polynomial normalization is respected throughout, but the extraction is signed and uses a formal weight. It does **not** construct an ordinary tournament whose total count is a requested number. A one-field nonzero test is also not a valid SAT guard if its positive integer count can vanish in that field.
