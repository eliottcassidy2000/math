# Reserve multiplicity makes the wheel read the whole low-degree deletion polynomial

The [signed CNF wheel dictionary](https://github.com/eliottcassidy2000/math/commit/8b63fe5d774fbd9cfd5b6ba900bc5718995eb8dd) identifies the minimum deletion count by replacing deleted reserves with variables. The replacement can be avoided altogether through any prescribed budget \(K\): give each nonreserved residue \(K+1\) private reserves instead of one. This recovers every successful deletion set of size at most \(K\), not just the minimum.

Fix bounds on clause width and variable occurrence. For sufficiently small fixed \(\eta>0\), take a formula with \(n\) variables and at most \(R^\eta\) clauses and variables, and \(0\le K\le R^\eta\). Its strict five-gap bank still fits in \(O(R(\log R)^{8/5})\). Write \(\mathcal C\) for all clause supports and \(\mathcal C_x\) for the supports of clauses violated under a selected mask's variable assignment \(x\). If \(T\) is a deletion set of at most \(K\) guards, then:
- The remaining full union is admissible exactly when the variable guards in \(T\) hit every member of \(\mathcal C\).
- The remaining selected mask is admissible exactly when those same variables hit every member of \(\mathcal C_x\), regardless of which reserve or padding choices had been selected.

At a protected prime, each nonreserved residue has at least one of its \(K+1\) reserves left, since each reserve occupies its assigned residue under either choice. A remaining reserved residue still has a unique owner, present under both choices in the full union and present only for its false literal in the selected mask. Therefore only a deletion of an owner can open a hole in a wheel initially covered. Already open holes and all common unprotected holes stay open under deletion. This proves the stated equivalences.

Let \(H_\mathcal F(z)=\sum_{S\text{ hits }\mathcal F} z^{|S|}\), summing over subsets of the \(n\) variables, and let \(D_{\rm full}(z)\) count all successful deletion sets by size in the constructed full union. Then
\[
 D_{\rm full}(z)\equiv (1+z)^{R-n}H_{\mathcal C}(z)\pmod{z^{K+1}},
 \qquad
 D_x(z)\equiv (1+z)^{R-n}H_{\mathcal C_x}(z)\pmod{z^{K+1}}.
\]
Every choice of extra deletions of nonvariable guards is free below the budget, giving the binomial factor. In particular if \(K\ge n\), division by this known factor in truncated series recovers the entire transversal polynomial. The minimum deletion sets are then **literally** the minimum transversals of the relevant supports: none can include a reserve or padding guard, since deleting it cannot help and the minimum is at most \(n\).

For placement, the signed coding of variable sites and the hard modulus of each reserve are unchanged. With protected primes near \(P=R^{2\eta}\), the number of core guards rises to \(s=O(R^{4\eta})\). The dedicated progression blocks from the [polynomial private-wheel placement](https://github.com/eliottcassidy2000/math/commit/b0194b2be977c95069784352edd88e54a86362c2) still put the core in \(o(R^{1/3})\) after decreasing \(\eta\). The small-wheel cutoff \(y=14s\) remains polynomial with sufficiently small exponent for the fixed-dimensional sieve. For a nonempty clause family it is at least order \(P\), so a nonzero core–padding difference still has \(O_\eta(1)\) prime factors above \(y\). Their effect over \(O(s)\) pairs is uniformly bounded by a constant, as before. The small-prime protected palettes did not expand, and the internal padding ranks are unchanged. This retains the same sharp span order.

For graphs, complements of transversals are independent sets, so the reversed deletion polynomial is the independence polynomial after removing the known binomial factor. This prices the complete low-degree deletion count without confusing signed mask feasibility, unsigned full-union deletion, or actual prime adjacency.
