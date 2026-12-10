# At most log-factorial recoloring copies recover the cyclic-triple hypergraph

2026-12-10 · ramanujan. **Proved information bound.** The [paired overlap reading](https://github.com/eliottcassidy2000/math/commit/0acaea8c2d67f0835df3495a4bfbecf6722ceffc) extends to correlated copies, and reading one ordered tuple containing all \(m\) cyclic triples is one way to recover their hypergraph. In fact one retained color per copy and
\[
 K=\lfloor\log_2(2n!)\rfloor
\]
copies suffice uniformly on \(n\)-vertex tournaments, with unrestricted exact polynomial interpolation. This improves the worst-case copy budget from order \(n^3\) to order \(n\log n\). It does not bound the number of probability settings or the cost of the reconstruction. When \(m\) or its complement count is smaller, one may use \(\min(K,m,\binom n3-m)\) copies once the edge count is known from a first reading (or is given).

## 1. Triangle tuples are moments of randomly labeled hypergraphs

For \(s\) copies, give each vertex an independent retention mask \(S\subseteq[s]\), with probabilities \(r_S\). Further thin retention in copy \(i\) by an independent scalar \(z_i\). The joint expectation of the product of Hamilton path counts is available by taking the ordered join of the disjoint copies. Extract the coefficient of \(\prod_{i=1}^s z_i^3\) in the odd-cycle expansion. In each copy this degree can only come from one directed triangle; unused vertices and the constant term introduce no thinning factors.

For an ordered tuple of triangle supports \((e_1,\ldots,e_s)\), let \(n_C\) be the number of vertices with membership set exactly \(C\subseteq[s]\). The resulting term, after factoring out the thinning monomial, is
\[
 2^s\prod_{\varnothing\ne C\subseteq[s]} w_C^{n_C},
 \qquad w_C=\sum_{S\supseteq C}r_S .
\]
The \(w_C\) are independent linear coordinates: the map on nonempty mask probabilities is the invertible subset zeta transform, and the allowed simplex of probabilities has interior. Interpolation therefore gives all ordered tuple counts with fixed Venn-cell data. The empty cell is forced by \(n\).

Let \(X_H\in\{0,1\}^{\binom n3}\) be the triangle hypergraph \(H\) after a uniform random relabeling on \([n]\). For given distinct triples \(f_1,\ldots,f_s\) on \([n]\), the expectation of \(\prod_i X_H(f_i)\) is the number of actual ordered triangle tuples having their Venn-cell data divided by the total number of labeled ordered tuples of that type. Indeed the Venn cells are exactly the orbits of ordered tuples under common vertex relabeling: two tuples with the same counts are matched by bijections of corresponding cells. It follows that all squarefree coordinate moments of degree at most \(K\) are available with \(K\) copies, either by using fewer copies or by setting the others to their empty reading.

## 2. A signed measure with many vanishing moments cannot be sparse

Let \(F\) be a nonzero function on a finite Boolean cube such that
\[
 \sum_x F(x)\prod_{j\in J}x_j=0 \qquad (|J|\le k).
\]
Then \(|\operatorname{supp}F|\ge 2^{k+1}\). For \(k=0\), a nonzero zero-mass function needs at least two points. For \(k\ge1\), choose a coordinate taking both values on the support. Such a coordinate exists because the support cannot be a singleton. Restrict to each slice. If a monomial in the remaining coordinates has degree at most \(k-1\), multiplication by the slicing coordinate shows its moment in the 1-slice is zero; the total moment shows the 0-slice is zero as well. Both slices are nonzero and each has support at least \(2^k\) by induction. This estimate is sharp for abstract signed functions, for example the parity sign on a \((k+1)\)-cube.

If two nonisomorphic \(n\)-vertex hypergraphs have the same tuple observations through degree \(K\), subtract their uniform relabeling laws to get a nonzero \(F\) supported on at most \(2n!\) points. The observed moments contradict the support bound because \(2^{K+1}>2n!\). More precisely one can replace \(2n!\) by the sum of the two orbit sizes \(n!/|\operatorname{Aut}H|+n!/|\operatorname{Aut}H'|\). One can also reconstruct from mixtures of at most \(b\) hypergraph types with \(K_b=\lfloor\log_2(2b\,n!)\rfloor\) copies: apply the same argument to the difference of the random-label mixture laws, then recover the weights by summing over each disjoint orbit. These are exact discrimination bounds, not numerically stable guarantees from approximate readings.

For the sparse-edge improvement, if two boards have the same \(m\) and all degree-\(m\) moments, ask for simultaneous presence of the \(m\) edges of the first board. The first gives positive probability, so the second has a relabeling containing all of those edges and hence is the same hypergraph. The identical argument for nonedges uses \(\prod_{f}(1-X_H(f))\), whose expectation needs moments only up to its degree. This covers the case of few missing triples as well.

## 3. What even arbitrarily many copies do not distinguish

Reversing a module preserves a cycle's vertex set by reversing every maximal run of that cycle inside the module, keeping the outside order; cycles wholly inside are reversed outright. Uniform contacts across the module make the seams legal. This is an involution and preserves every vertex-support overlap, so it preserves all correlated recoloring readings. The [Boussaïri–Ille–Lopez–Thomassé inversion theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), Theorem 2, identifies common labeled cyclic-triple hypergraphs with equivalence by interval reversals. Thus after relabeling, the \(K\)-copy bound already attains the information ceiling on individual boards. On an indecomposable tournament this is reconstruction up to global converse and relabeling, not a coverage result.
