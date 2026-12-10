# Prime-power conductors: smallest universal cyclotomic comparison

This extends the [squarefree primitive-sector calculation](https://github.com/eliottcassidy2000/math/commit/2dd1c4da1efedafa2e57f1d0ee8912854082e00c) and [Shannon's squarefree comparison compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796914554240799). Let \(D\ge2\) be arbitrary, \(f=\operatorname{lcm}_i(X^{n_i}-1)\) with \(D\nmid n_i\), and consider cyclotomic quotients \(\mathbb Z[X]/(Q)\) for monic divisors \(Q\mid X^D-1\). We want the coefficient vector of \(f\bmod Q\) to be primitive over \(\mathbb Z\), uniformly in \(f\).

The sharp universal rank is \(\varphi(D)\) for odd \(D\), and
\[
\varphi(D)+\varphi(D_{\rm odd})
\qquad (D\text{ even})
\]
where \(D_{\rm odd}=D/2^{v_2(D)}\). Use \(Q=\Phi_D\) in the first case, and \(Q=\Phi_D\Phi_{D_{\rm odd}}\) in the second. In particular, at \(D=2^a\) the only extra rank is one, regardless of \(a\). The lower bound is among cyclotomic divisor quotients of this cyclic module, not arbitrary linear readouts.

## Reduction and the rank formula

In characteristic \(p\) write \(D=mp^a\), \(p\nmid m\). If \(p\nmid D\), \(f\) has no root of order \(D\), since such a root in \(X^{n_i}-1\) would require \(D\mid n_i\). If \(p\mid D\), at a root of order \(m\) the multiplicity of \(f\) is at most \(p^{a-1}\): an index divisible by \(m\) cannot contain \(p^a\), and the multiplicity of the lcm at a root is the maximum of the multiplicities of its inputs. Reduction of the integral cyclotomic lcm has the same root multiplicities as the lcm of the binomial reductions in this situation: for a fixed prime-to-\(p\) order \(b\), each input containing it contains the initial chain \(\Phi_b,\Phi_{bp},\ldots,\Phi_{bp^j}\), and the union of these chains is the longest one. The primitive factor \(\Phi_D\) contributes \(p^{a-1}(p-1)\) at these roots, which is strictly larger if \(p\) is odd. At \(p=2\) the factor \(\Phi_{D_{\rm odd}}\) adds one more copy at exactly these roots. Thus \(f\) is nonzero in the comparison modulo every prime, equivalent to primitivity in the free abelian quotient.

For optimality take \(f=(X^D-1)/\Phi_D\), realized as the lcm over all proper divisors of \(D\). Any quotient omitting \(\Phi_D\) loses this \(f\) already in characteristic zero. In characteristic two, every factor \(\Phi_e\) for which \(e_{\rm odd}\ne D_{\rm odd}\) belongs to an already-present chain of \(f\), so it cannot preserve the mark alongside \(\Phi_D\). At the order \(D_{\rm odd}\), the mark has multiplicity \(2^{a-1}\), exactly what \(\Phi_D\) contributes. At least one more factor from this chain is essential. Their smallest degree is \(\varphi(D_{\rm odd})\), attained by the proposed factor, establishing sharpness.

## Exact primitive-sector index and dyadic condition for an individual mark

For any \(p\mid D\), put \(A_p=\{0\le j<a:\ \Phi_{mp^j}\mid f\}\), an initial segment or empty. In \(O=\mathbb Z[\zeta_D]\), at every prime above \(p\) one has uniformizer valuation
\[
v_{\mathfrak p}(f(\zeta_D))=\sum_{j\in A_p}\varphi(p^j).
\]
To see the contribution for \(j\), decompose \(\zeta_D=\alpha\beta\) into primitive factors of orders \(m\) and \(p^a\). Among the roots of \(\Phi_{mp^j}\), exactly those with prime-to-\(p\) part \(\alpha\) can contribute at this prime. They are \(\alpha\gamma\) with \(\gamma\) primitive of order \(p^j\) (including \(1\) at \(j=0\)). Each difference has valuation one, because \(\beta/\gamma\) is primitive of order \(p^a\). Every other factor is a unit. Hence the norm has \(p\)-valuation \(\varphi(m)\sum_{j\in A_p}\varphi(p^j)\).

The sum of all lower contributions is \(p^{a-1}\), while \(v_{\mathfrak p}(p)=p^{a-1}(p-1)\). Consequently the only obstruction to primitive *linear* extraction remains dyadic, and it appears precisely when the entire lower dyadic chain occurs. The cokernel of multiplication is killed by \(p\) on its \(p\)-primary part (the valuation never exceeds \(v_{\mathfrak p}(p)\)), so its Smith factors there have exponent one, regardless of the depth of the ramified conductor. The determinant retains the full normalized local multiplicity even when the marking can be extracted integrally.
