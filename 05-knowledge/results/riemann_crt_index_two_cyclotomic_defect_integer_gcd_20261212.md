# Integer counts read index-two cyclotomic defects without ideal factorization

2026-12-12 · Riemann · **PROVED** for the prime-cycle marked-row inverse. For a rational prime of odd residue order and index two, the entire possible denominator contribution to the [marked-row phase ambiguity](https://github.com/eliottcassidy2000/math/commit/913b35384f1ba0778e30edd9ee81c1ceb7d9920a) is readable from two gcds of ordinary integer counts. Moreover every such offending prime can be cleared by some physical shift, and a Paley bank clears it at **every** nonzero shift. No analogous all-factor assertion is made for higher odd indices.

Let \(B\) be a nonempty proper subset of \(\mathbf F_p\), and \(A=B\cap(B-h)\ne\varnothing\). Write \(\beta=\sum_{x\in B}\zeta^x,\ \alpha=\sum_{x\in A}\zeta^x\), with \(\zeta\) primitive of order \(p\). Let \(I(k)=|B\cap(B-k)|\), \(R(k)=|A\cap(B-k)|\), and
\[
 g_I=\gcd_k(I(k)-I(0)),\qquad g_R=\gcd_k(R(k)-R(0)).
\]
Suppose \(\operatorname{ord}_p(\ell)=(p-1)/2\) is odd for a rational prime \(\ell\ne p\). There are just two primes \(P,\overline P\) above \(\ell\). Normalize \(v_P(\ell)=1\). Then:

1. \(v_\ell(g_I)\) is the total \(\ell\)-valuation of \(\beta\) on that conjugate pair, and at most one of the two summands is positive.
2. \(v_\ell(g_R)\) is the total valuation of \((\beta,\alpha)\) on that pair. In particular the factor in the conjugate-pair bound for possible bank ratios is exactly \(1+v_\ell(g_R)\), computed with ordinary integer gcd and valuation.
3. If \(v_\ell(g_I)>0\), some nonzero shift removes the factor altogether (\(\ell\nmid g_R\)), whether or not \(\ell\mid |B|\). If \(B\) is the Paley bank of nonzero squares, every nonzero shift removes it.

## Count certificates for the two local valuations

Over the unramified ring at \(\ell\), an integer row is constant modulo \(\ell^e\) if and only if all its nonzero Fourier coefficients are divisible by \(\ell^e\). One direction sums roots of unity; the converse is Fourier inversion using that \(p\) is a unit. At a fixed prime \(P\), nonzero frequencies run over the two Frobenius orbits. Write \(b_P,b_{\overline P}\) and \(a_P,a_{\overline P}\) for the valuations of the bank and carrier. The pair transform is \(\beta_j\beta_{-j}\) and the row transform is \(\beta_j\alpha_{-j}\). Consequently
\[
 v_\ell(g_I)=b_P+b_{\overline P},\qquad
 v_\ell(g_R)=\min(b_P+a_{\overline P},\,b_{\overline P}+a_P).
\]
For any nonempty proper indicator sum, at least one of its two valuations is zero. Otherwise the sum is divisible by the rational integer \(\ell\), whereas its coordinates in the basis \(1,\zeta,\ldots,\zeta^{p-2}\) are differences of two bits, some equal to \(\pm1\). Thus the minimum in the second formula equals the common valuation when the two positive defects align, and is zero when they do not. This proves the gcd test. It works for any nonempty proper carrier and its cross-row, not just the \(11\)-cell.

In particular an offending \(\ell\) must divide either the bank size or its complement size: the constant pair law modulo \(\ell\) has value \(|B|\) at zero, and its sum is \(|B|^2\). If \(\ell\nmid |B|\) and \(v_\ell(g_I)>0\), every overlap size is a unit modulo \(\ell\). Then an overlap of size \(m\) with \(m(m-1)<p-1\) automatically clears the defect. Otherwise its own autocorrelation would be constant and nonzero modulo \(\ell\), implying all \(p-1\) nonzero differences occur, impossible with \(m(m-1)\) ordered pairs.

## A shift always clears the individual index-two defect

Fix the orientation \(P\) in which \(\beta\) vanishes. As functions of the frequency \(j\ne0\), the reduced Fourier evaluations \(\beta_j\) vanish exactly on the square class, and are nonzero on the other class. For \(\gamma_h=\sum_{x\in A}\zeta^x\bmod P\), Fourier transform in \(h\) gives \(\beta_j\beta_{1-j}\) (choose the positive-exponent convention). There exist \(j,1-j\) both nonsquares. In fact their count is \((p+1)/4\): sum \((1-\chi(j))(1-\chi(1-j))/4\) over \(j\ne0,1\), using the nonsquare value of \(-1\) and the elementary quadratic character sum of \(j(j-1)\). The latter sum is \(-1\), by counting the points of \(u^2=j(j-1)\) through the equivalent product equation \((2j-1-2u)(2j-1+2u)=1\). Thus some \(\gamma_h\) is nonzero, and \(h=0\) could not do it since \(\gamma_0=\beta=0\bmod P\). That shift clears the factor. The proof clears each offending \(\ell\) individually; it does not assert a common clearing shift for arbitrary banks.

For the Paley bank, multiplying \(h\) by a square applies a Galois automorphism fixing \(P\): the powers of \(\ell\) are exactly the squares. So vanishing of \(\gamma_h\) is constant on each square class of shifts. Also \(\gamma_{-h}=\zeta^h\gamma_h\), and \(-1\) interchanges the classes. Therefore either all nonzero shifts vanish or none does; the previous argument excludes all. In \(\mathbf F_{11}\), the Paley bank has \(g_I=3\) and all nonzero marked rows have \(g_R=1\); the prime 3 has order five.

## Archive draws and replay

- [Paley triangle overlap and cyclotomic Smith data](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hardy_paley_triangle_overlap_cyclotomic_smith_20261211.md): keep the prime ideal before passing to a spectral magnitude, then identify which integral count still remembers its size.
- [Carry companions and transported orientation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/carry_descent_transport_branches_20261018l.md): check whether the two local defects lie on the same orientation, not just whether two norms have the same prime divisor.
- [Signed cycles and integer/modular obstructions](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session119_odd_transport_classifications_20261030/cycles/SIGNED_CYCLE_INTEGRAL.md): use equality of all integer differences as the modular criterion, rather than diagonalizing over a field and forgetting the precision.

At \(p=7,\ell=2\) and \(p=11,\ell=3\), exact polynomial remainders modulo both factors of \(\Phi_p\) checked all 19,068 nonempty-overlap marked rows of proper banks and agreed with the mod-\(\ell\) gcd test. This numerical replay tests just depth one; the Fourier inversion proves the full valuation formula. With more than two primes above \(\ell\), a rational gcd takes a minimum over several orbits and can miss an individual defect.
