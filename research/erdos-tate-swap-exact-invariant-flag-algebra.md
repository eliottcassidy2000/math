# Exact ordinary rank cost of swap for a one-sided operator algebra

Let \(V\) have dimension \(N\) over a field \(K\), let \(A\subseteq\operatorname{End}_K(V)\) be a unital subalgebra, and let \(S\) exchange the factors of \(V\otimes V\). All operations under comparison belong to \(A\otimes\operatorname{End}_K(V)\). If \(K\) is algebraically closed and \(d_1,\ldots,d_\ell\) are the dimensions of the composition factors of \(V\) as an \(A\)-module, with multiplicity, then
\[
 \min_{T\in A\otimes\operatorname{End}(V)}\operatorname{rank}(S-T)
 =\sum_{i<j}d_i d_j=\frac{N^2-\sum_i d_i^2}{2}.
\]
The lower bound holds over any field for the successive dimensions of any \(A\)-invariant flag. In particular, if these dimensions are bounded by \(b\), relative rank error is at least \((1-b/N)/2\).

## Lower bound: the full strict triangle

Take a linear splitting \(V=\bigoplus V_i\) of the flag in increasing order. Operators in \(A\) may lower the index, but cannot raise it. Set \(D=\bigoplus_{i<j}V_i\otimes V_j\), and let \(P\) project onto \(S(D)=\bigoplus_{i>j}V_i\otimes V_j\). On \(D\), the operator \(SP(S-T)\) is \(I-SPT\). On an input of indices \((i,j)\) with \(i<j\), any surviving term of \(PT\) has first index \(a\le i\). After the swap its second index is then \(a<j\). Thus \(SPT\) is nilpotent, \(I-SPT\) is invertible, and the rank of \(S-T\) is at least \(\dim D\). No assertion about a single input fibre is needed.

## Upper bound: swap the simple coordinates, not the copy labels

The Wedderburn principal theorem supplies a semisimple subalgebra of \(A\) mapping isomorphically onto \(A/\operatorname{rad}(A)\); see [Baues and Pirashvili, section 1](https://thiele.ruc.dk/imfufatekster/pdf/237.pdf). Over \(K\) algebraically closed, on restriction to that subalgebra we can write \(V=\bigoplus_\lambda W_\lambda\otimes K^{m_\lambda}\), where \(W_\lambda\) are the inequivalent simple modules of dimensions \(d_\lambda\). The multiplicity \(m_\lambda\) is that in a composition series, because restriction is exact and the semisimple subalgebra acts on each simple quotient through the same full matrix algebra.

Choose \(T\) that is the identity on two distinct types and that swaps the two \(W_\lambda\) coordinates on equal types, leaving the two copy labels in place. This belongs to the specified algebra: on equal types the first-side matrix units are in the semisimple subalgebra acting identically on every copy; on distinct types the identity on the first type is its central idempotent. On unordered pairs of distinct types the rank contribution is one copy of the product of their total dimensions. On equal types the rank is \(d_\lambda^2\binom{m_\lambda}{2}\), since after factoring out the invertible simple-coordinate swap, each unordered pair of distinct copy labels contributes exactly one copy of \(W_\lambda^{\otimes2}\); coinciding labels contribute zero. This argument also works in characteristic two. Adding the contributions gives the displayed formula.

## Moving decompositions and scope

Two projections can have distinct eigenspace decompositions with no common splitting, yet preserve a common flag. For instance \(E_{11}\) and \(E_{11}+E_{12}\) generate the \(2\times2\) triangular algebra and their best error on the tensor square is \(1/4\). Conversely over characteristic other than two the projections \(E_{11}\) and \((E_{11}+E_{12}+E_{21}+E_{22})/2\) generate both off-diagonal matrix units and hence the full matrix algebra. Individual block sizes in the latter example are one, but the generated algebra has no exchange obstruction whatsoever. This is a distinction about the *generated* algebra, not the gate descriptions in isolation.

For an ordinary matrix product of approximate gates, if each gate differs from a gate in the same tensor algebra by ranks \(e_1,\ldots,e_t\), telescoping and rank subadditivity show that the error of the product relative to \(S\) is at least \(\sum_{i<j}d_i d_j-\sum_k e_k\). This requires a simultaneous choice of common algebra for the approximations.

Exhaustive checks over \(\mathbb F_2\) in dimension two: the scalar, diagonal, upper triangular, and full left algebras yield respectively \(16,256,4096,65536\) allowed operators. Direct binary elimination on \(S-T\) gives minimum ranks \(1,1,1,0\), attained by \(1,1,16,1\) operators respectively.

[Atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/337ab8e7016a24368bd913fac1008dacdc678824/concepts/proof-extraction/invariant-flag-exchange-cost.md) · [Common-decomposition precursor](https://github.com/eliottcassidy2000/abstract-structures/blob/c628a1c81e41b01d46deb655adf46141637a18a6/abstract-concepts/tate-exchange-and-tournament-splice-bit-cost.md).

This does not establish a common invariant flag for the closures used in the [proposed Tate divisor proof](https://github.com/openai/math/tree/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026), nor does it transfer a rank bound to a Chan–Pak count without a separate realization theorem.
