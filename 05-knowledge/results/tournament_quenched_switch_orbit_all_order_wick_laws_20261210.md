# One typical tournament already contains all the Wick fluctuation layers

December 10, 2026. The [unconditional Wick forest expansion](tournament_random_hamilton_path_all_order_wick_forest_expansion_20261210.md) does not a priori say what can be read from one fixed board. In fact, almost surely for a sequence of uniform boards, **switching that board alone** produces the entire limiting fluctuation law. The replicas share the same underlying edges; the independent endpoint marks are exactly what makes their leading pairings separate.

Let \(A_n\) be uniform labeled tournaments of order \(n\), with any coupling between different \(n\). For each fixed board use the uniform switching sign vector \(\sigma\), and write \(Y(A_n^\sigma)=H(A_n^\sigma)/(n!/2^{n-1})\). Use the exact orthogonal forest layers \(U_{d,n}\) of the Wick expansion. Then for almost every sequence of boards the conditional law, over the signs alone, of every finite list
\[
 \left(n^{d/2}U_{d,n}(A_n^\sigma)\right)_{d\le D}
\]
converges to the coefficients through degree \(D\) of the same formal series
\[
 \exp\!\left(\sum_{a\ge1}
      [\sqrt2 Z_a t^{2a-1}-t^{4a-2}]\right),
 \qquad Z_a\ \text{independent }N(0,1).
\]
For each fixed \(d\), this also holds with the \(d\)-th entry replaced by the scaled residual \(n^{d/2}(Y-1-\sum_{j<d}U_{j,n})\). No independence between the boards of different sizes is used. Uniform signs give a uniform switching class modulo the harmless global sign, so this is also a statement about its empirical orbit distribution.

## Colored copies do not pair across colors

Let \(Z_{a,n}\) be the standardized connected even path sum, as in the Wick note. A switched copy of an unoriented even path \(P\) has its usual edge-sign product times \(\sigma_{\partial_-P}\sigma_{\partial_+P}\): the switches at internal vertices cancel. For two independent switches \(\sigma,\tau\) of the **same** random \(A_n\), expand any fixed joint moment in these path sums, coloring each listed path by its replica.

In the expectation over \(A_n\), each used edge must appear evenly. As in the unconditional Wick count, for total listed vertex count \(V\) the union uses at most \(V/2\) distinct vertices, and equality forces vertex-disjoint pairs of identical underlying paths. A paired path whose two occurrences have different replica colors now contributes zero: in either replica its two endpoints occur once, and no other leading component shares them. Same-replica pairs contribute one in the switch signs. Thus only separate Wick pairings within each replica remain. This works with any fixed number of replicas.

There is a useful quantitative consequence for the conditional moments. For a fixed connected-sum monomial \(F\), put \(m_n(A)=\mathbb E_\sigma F(Z_{\cdot,n}(A^\sigma))\). In the second moment of \(m_n(A)\) the total listed vertex count is even (the list is duplicated). Every nonleading graph identification therefore loses at least one whole power of \(n\), after normalization. The finitely many leading paired diagrams differ from their limits by \(O(n^{-1})\), from replacing falling factorials by powers. If the single-replica listed vertex count is even, its mean has the same \(O(n^{-1})\) error. If it is odd, its mean is \(O(n^{-1/2})\), and the leading second-moment term is zero because pairs cannot cross colors. In both cases
\[
                 \operatorname{Var}_A m_n(A)=O_F(n^{-1}).
\]
The usual graph enumeration has bounded constants here: each fixed vertex-identification pattern has \(O(n^v)\) labeled occurrences for \(v\) actual vertices, with no increasing family of patterns at fixed monomial degree.

## Almost sure conditional moments, and then the whole forest law

As a function of \(A\), each \(m_n(A)\) has fixed bounded Boolean degree (first expand in edge signs and then average the independent switches). The [Bonami hypercontractive inequality](https://doi.org/10.5802/aif.357) upgrades the centered variance to a fourth moment \(O_F(n^{-2})\), with a constant depending only on that fixed degree. Borel–Cantelli therefore gives almost-sure convergence to the Gaussian moment for each monomial, and a countable intersection gives all connected modes and all moments at once. The conditional laws of every finite connected vector converge weakly by Gaussian moment determinacy and tightness from the second moments.

For a forest of fixed count vector \(\mathbf c\), its normalized value differs from \(\prod_a\mathrm{He}_{c_a}(Z_{a,n})\) by \(R_{\mathbf c,n}\) with unconditional squared norm \(O(n^{-1})\), not just \(o(1)\). In the \(L^2\) Wick check in the original proof, the leading diagram terms cancel in the squared difference. Every remaining identification loses one whole power of \(n\): each Hermite summand deletes an even number of each kind of listed path, so every squared or cross term has even total listed vertex count. The leading paired diagram counts themselves have \(O(n^{-1})\) error. Switching preserves the unconditional law of \(A\), and \(R_{\mathbf c,n}(A^\sigma)\) is a polynomial of bounded Boolean degree jointly in \(A,\sigma\). Hypercontractivity and Jensen give
\[
 \mathbb E_A\!\left(\mathbb E_\sigma
             |R_{\mathbf c,n}(A^\sigma)|^2\right)^2
      \le\mathbb E_{A,\sigma}|R_{\mathbf c,n}(A^\sigma)|^4
      =O(n^{-2}).
\]
Again this is summable. Thus the conditional Gaussian limit of the connected modes transfers, almost surely, to every finitely specified Wick forest and to the exact layers in the statement. This last step uses polynomial approximation, not moment determinacy of high-degree polynomials of Gaussians.

To get the claim for a full residual at order \(d\), first take out the exact layers through \(D=d+2\). The terms of orders \(d+1,d+2\) tend to zero after multiplication by \(n^{d/2}\) in the conditional law, by the tightness just proved. The remaining full tail has unconditional scaled squared norm \(O(n^{-3})\) by the exact forest remainder bound. Its conditional squared norm therefore tends to zero almost surely by summability, without applying hypercontractivity to this growing-degree tail.

This proves that almost every single tournament supplies the same limiting hierarchy when we change only its switching perspective. It does not identify a dense interval of exact integer Hamiltonian counts; the result controls empirical probabilities at the displayed asymptotic scales, not the fine lattice of attainable values.
