# The balanced Pollock Jacobian has exactly four rational torsion points

December 10, 2026. The balanced tetrahedral–octahedral [local trace](https://github.com/eliottcassidy2000/math/commit/d17c9e4284d35b7e9bdb6b42cc43ade2982827e0) comes from \(Y^2=x(x-1)(x^3+2)\). The seminar's two-prime endomorphism certificate suggested reading the same primes for a different invariant.

Let \(J_\lambda\) be the Jacobian of \(Y^2=x(x-1)(x^3-\lambda)\). Then:
* If \(\lambda\equiv-2\bmod133\), the untwisted rational torsion is exactly \(C_2^2\).
* If \(\lambda\equiv-2\bmod1463\), the same holds for **every quadratic twist** of \(J_\lambda\), in particular every quadratic twist of the balanced Pollock Jacobian. The bank here is \(7,19,11\).

The branch points \(0,1,\infty\) supply two independent rational classes of order two, so it suffices to exclude anything further.

## Reduction counts and twists

For the congruences above, at the applicable primes the untwisted characteristic polynomials are
\[
 T^4+aT^3+bT^2+apT+p^2.
\]
The finite curve counts and the resulting group orders are:
| \(p\) | \(\#C(\mathbf F_p)\) | \(\#C(\mathbf F_{p^2})\) | \((a,b)\) | untwisted order | nonsquare-twist order |
|---:|---:|---:|:---:|---:|---:|
| 7 | 7 | 69 | \((-1,10)\) | 52 | 68 |
| 11 | 10 | 114 | \((-2,-2)\) | 96 | 144 |
| 19 | 13 | 397 | \((-7,42)\) | 264 | 544 |

For replay, \(\#C(\mathbf F_q)=q+1+\sum_{x\in\mathbf F_q}\chi_q(x(x-1)(x^3+2))\); at \(q=p^2\) use the basis \(1,r\), \(r^2=d\) with \(d=3,2,2\) at \(7,11,19\), and evaluate \(\chi_q(a+br)=\chi_p(a^2-db^2)\). If \(s_i=p^i+1-\#C(\mathbf F_{p^i})\), then \(a=-s_1\) and \(b=(s_1^2-s_2)/2\). A good quadratic twist changes \(a\) to \(-a\) and leaves \(b\) unchanged, and evaluating the polynomial at one gives the group order.

For the untwisted family, the orders at \(7,19\) have gcd four, and neither prime divides the other's order. Prime-to-residue-characteristic torsion injects at good reduction, hence no odd torsion survives and the two rational classes already fill the budget.

For a twist unramified at all three primes, take the appropriate column independently at each prime. The two-prime gcd from \(7,19\) divides \(68=4\cdot17\), and neither characteristic survives the other order. Neither possible order at \(11\) is divisible by \(17\). Thus all three readings again leave only order four.

If a twist is ramified at a bank prime \(p\), on every prime-to-\(p\) torsion subgroup the original good Jacobian has trivial inertia, while the twist makes some inertia element act by \(-1\). A rational prime-to-\(p\) torsion point must therefore have order at most two. If another bank prime is ramified, it also kills any \(p\)-primary torsion by the same argument. Otherwise use good reduction at \(19\) for \(p=7\), or at \(7\) for \(p=11,19\); neither possible order there is divisible by \(p\). This exhausts the twist cases. The marked branch classes still exist on all twists because the hyperelliptic involution acts trivially on \(2\)-torsion.

Thus the genus-two trace has full residual geometry beyond the visible branch marks, but the rational torsion bank is exactly those four points. No claim about the rank of \(J_\lambda(\mathbf Q)\) follows.
