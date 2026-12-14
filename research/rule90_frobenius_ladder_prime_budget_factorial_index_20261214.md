# Prime-budget Frobenius gluing has an exact factorial bill

The [dependent ladder](https://github.com/eliottcassidy2000/math/blob/98641ecef14de141f1115f33cd6c03ab1b9e29b9/research/rule90_dependent_frobenius_ladder_finite_difference_obstruction_20261214.md) separates full simultaneous gluing from every pairwise test. Here is a second independent price: for a prescribed set of divided primes \(S\), the degree-\(d\) index of the resulting closure inside the full closure on \(r\) chambers is
\[
   \prod_{k=1}^{\min(d,r-1)} (k!)_{S^c}.
\]
The subscript removes the prime factors belonging to \(S\). Only primes at most \(\min(d,r-1)\) can help at that degree, and **each** is necessary to get the full integer lattice. This is a finite-index defect *within* the simultaneous closure, separate from the free-rank gap between simultaneous and pairwise orders.

Use the same notation: \(g(i)=ix\), all charts \(0\le i<r\), diagonal \(\mathbf Z[x]\). Write \(B_S\) for the closure generated using only \(\delta_p\), \(p\in S\), and \(B\) for the full closure. All are graded: equivalently, generate by divided reads on homogeneous generators and products and use the universal sum and product rules to handle nonhomogeneous reads.

Fix a prime \(\ell\). If \(\ell\notin S\), then \(\mathbf Z_{(\ell)}[x,g]\) is stable under every allowed \(\delta_q\): \(q\) is invertible, \(\psi_q(g)=x^{q-1}g\), and \(\psi_q\) preserves the diagonal. It follows that \((B_S)_{(\ell)}=\mathbf Z_{(\ell)}[x,g]\). Dividing degree-\(d\) tuples by \(x^d\) leaves the evaluations of \(1,i,\ldots,i^L\), \(L=\min(d,r-1)\); the monic polynomial with roots \(0,\ldots,r-1\) reduces all higher powers. In the full Newton lattice with basis \(\binom i k\), the conversion is triangular with diagonal \(k!\), giving exactly the \(\ell\)-adic part of the claimed index.

If \(\ell\in S\), construct
\[
 h_0(X)=X,\qquad h_{j+1}(X)=(h_j(X)-h_j(X)^\ell)/\ell .
\]
Then \(x^{\ell^j}h_j(i)\) is the \(j\)-fold divided read at \(\ell\) of \(g\): coordinate Frobenius fixes the integral values \(h_j(i)\) and raises the \(x\)-power. The leading coefficient has valuation \(-(\ell^j-1)/(\ell-1)\), by the recursion. For \(k=\sum k_j\ell^j\), take \(H_k=\prod h_j^{k_j}\). The tuple \(x^kH_k(i)\) belongs to \(B_S\), and the leading coefficient of \(H_k\) has valuation \(-v_\ell(k!)\) by Legendre’s floor sum. Its Newton basis coefficient at \(\binom Xk\) is therefore an \(\ell\)-unit. All lower coefficients are integers, since \(H_k\) is integer-valued and the Newton coefficients are finite differences. Multiplying by \(x^{d-k}\) gives local basis vectors by triangular inversion, proving equality with the full lattice at \(\ell\). Combining the prime parts gives the index. For example, on at least five charts, in degree four, the full relative index for \(S=\{2\}\) is \(9\); for \(S=\{3\}\) it is \(64\); for \(S=\{2,3\}\) it is \(1\).

A different tower contrast: at every finite height \(r\) the ladder has these sharp local prices, but even passing the pair congruences for all \(i,j\ge0\) does not force a common source. For fixed degree \(d\ge1\), \(x^d i^{d+1}\) passes because \(j-i\mid j^{d+1}-i^{d+1}\), and fails the next Newton coefficient. Thus this ambiguity persists under truncation, unlike finite-only symmetries of the labeled signed Collatz model.

Mechanisms from the atlas: a relative clock can survive two projected reads; a binary face test can miss a comparison charge; and pairwise lifts can lack a shared witness. The prime-by-prime basis proof uses only polynomial arithmetic, not a claim about the integer prime tape, Hamilton counts, or global shtukas.
