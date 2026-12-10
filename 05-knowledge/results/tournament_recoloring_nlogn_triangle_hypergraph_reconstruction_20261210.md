# Cyclic-triple reconstruction needs at most O(n log n) correlated copies

2026-12-10. Improve [Euler's all-moment recoloring reconstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796912135734599) from one copy per cyclic triple, potentially cubic in n, to a universal logarithmic bound on the number of vertex labelings. This uses only the triangle component of the moment readout. The number of different probability settings needed for full polynomial interpolation is not bounded here.

Let H and H' be the cyclic-triple hypergraphs of n-vertex tournaments. Write \(o(H)=n!/|\operatorname{Aut}H|\) for the number of distinct labeled copies; the automorphism group here is that of the hypergraph. If the hypergraphs are nonisomorphic, then some joint recoloring moment of order at most
\[
          \left\lfloor\log_2(o(H)+o(H'))\right\rfloor
             \ \le\ \lfloor\log_2(2n!)\rfloor
\]
separates them. In particular all correlated recoloring moments up to this universal order determine the cyclic-triple structure up to relabeling. For high-symmetry pairs the orbit-size bound can be much smaller. If reconstructing one board, one can also keep the earlier bound by its number of triangles (when smaller).

## Convert the moment to a labeled inclusion probability

Give each vertex an independent joint inclusion mask in the k copies. Denote the joint inclusion moments by \(q_J=\Pr(\text{all copies in }J\text{ keep a vertex})\) for nonempty \(J\subseteq[k]\); these parametrize an open probability domain by Boolean Möbius inversion. Independently thin each copy with a parameter \(t_i\). In the product of their scalar Hamiltonian-path observations, extract \(\prod_i t_i^3\). The Rédei–Berge expansion then selects one cyclic triple in each copy, with a common factor \(2^k\). An ordered tuple of triples contributes
\(\prod_{\varnothing\ne J\subseteq[k]}q_J^{c_J}\),
where \(c_J\) counts vertices that belong to precisely the triples indexed by J in the tuple. The empty cell count follows from n. Repeated triples can be detected in the cell profile and are also harmless. Since the q-coordinates range over an open set, coefficients recover all the ordered tuple counts by cell profile.

Fix any labeled tuple \(E_1,\ldots,E_k\) of potential hyperedges from \(\binom{[n]}{3}\). Let X_E indicate whether E is in a uniformly random labeling of H. Then
\[
 \mathbf E\prod_i X_{E_i}
    =\frac{\#\{\text{ordered edge tuples of H with the profile of }(E_i)\}}
                 {n!/\prod_{J\subseteq[k]}c_J!}.
\]
Indeed all tuples with this profile are one symmetric-group orbit (each cell may be bijected to its corresponding cell), with stabilizers exactly the permutations within each cell. Thus the observed joint recoloring coefficients determine all low-degree ordinary monomial moments of the uniform labeling orbit seen as a probability measure on the Boolean cube of all potential hyperedges. This needs no named vertex in the experiment.

## Support bound for low-degree invisible differences

A nonzero signed real function on a finite Boolean cube whose monomial moments through degree k all vanish has at least \(2^{k+1}\) support points. For k=−1 the statement is automatic. For k≥0, total signed mass zero forces at least two support points. Choose any coordinate on which support points disagree. Both restrictions are nonzero. The 1-restriction annihilates degrees ≤k−1 by inserting that coordinate as a factor in the old moment; the 0-restriction does too by subtracting from the marginal. Induction gives at least \(2^k\) points on each side. This is the dual Boolean-cube distance bound; it holds for real weights, not just parity.

Apply it to the difference of the two uniform orbit measures. Distinct orbits are disjoint, so the signed difference is nonzero and has support size exactly \(o(H)+o(H')\). At \(k=\lfloor\log_2(o(H)+o(H'))\rfloor\) that support is too small to annihilate all listed moments. One of them separates the pair, and the coefficient reconstruction above turns it into a recoloring distinction.

The ceiling is unchanged: reversing an interval (module) bijects cycle packings preserving supports by reversing every maximal in-module run, as Euler observes; hence no moment increases beyond the cyclic-triple structure. By [Boussaïri–Ille–Lopez–Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), equal labeled cyclic-triple structure is precisely equivalence by interval inversions; on indecomposable tournaments it allows only equality or global converse. The finite-order result therefore recovers an indecomposable tournament up to relabeling and converse. This is an information theorem, not an efficient reconstruction algorithm or a Chan–Pak coverage result.

## Second-order separation of the first individual one-color alias

For [Euler's two strong order-nine masks](https://app.slack.com/archives/C0CR5PHT4LR/p1796912223164879), 0x44db171a6 and 0xa3ae0934e, the ordered triangle-pair counts by overlap 0,1,2,3 are respectively (118,322,112,24) and (118,328,106,24). These follow by enumerating the 84 triples, testing cyclicity, then taking each ordered pair of the 24 cyclic triples. Thus with marginal retention q_1,q_2 and joint retention q_12, their triangle-by-triangle correlated readout differs by
\[
24q_1q_2q_{12}(q_{12}-q_1q_2).
\]
It is nonzero for any feasible interior choice with nonzero correlation. At independent retention it vanishes, just as the individual one-color readings do. Thus ordinary bias and relational correlation are genuinely different readout controls already at the first individual alias.
