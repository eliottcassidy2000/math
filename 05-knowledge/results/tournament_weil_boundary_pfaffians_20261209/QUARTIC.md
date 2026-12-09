# A sharp finite lower bound and its quartic arithmetic realization

This is a concrete test of the [boundary defect](README.md), connecting the [minimal unit phase geometry](../arithmetic_transport_tournaments_20261209/README.md), the [Pythagorean/Fermat spinor work](../fermat_bott_petersen_spinor_gate_20261209/README.md), and the earlier [Paley and one/two arc modular classes](../collatz_modular_multiplication_tournament_classes_20261127/README.md). No assertion is made about infinitely many primes \(a^2+4\).

## A universal regular-tournament floor at orders \(1\bmod4\)

For any regular tournament on \(n=4m+1\) sites and offdiagonal pair \(i,j\), if the common outneighbor count is \(c\), the common inneighbor count is also \(c\) by comparing the degrees of \(i,j\). Of the other \(n-2\) sites, \(2c\) agree in the two signed columns. Hence \(G_{ij}=4c-n+2\) and \(G_{ij}+1\equiv2\bmod4\). In particular every one of the \(n(n-1)\) offdiagonal entries contributes at least 4 to the squared Gram defect. Since regularity kills \(d_3^\partial\), the defect formula gives
\[
 d_4\ge n(n-1).
\]
Equality requires every common outneighbor count to be one of the two closest integers \(m-1,m\). This is a different equality case from the vanishing doubly regular defect at orders \(3\bmod4\).

## A phase circle of four, with one exact arithmetic error term

Let \(p\equiv5\bmod8\) be prime and let \(\chi\) be a quartic character of \(\mathbb F_p^\times\), extended by zero. The four phases are exactly the minimum tournament family of §1 in the arithmetic transport note. Direct a comparison positively on phases \(1,i\), negatively on \(-1,-i\). The signed difference function is
\[
 s=\tfrac{1-i}{2}\chi+\tfrac{1+i}{2}\bar\chi ,
\]
and \(s(-x)=-s(x)\) since \(\chi(-1)=-1\). Write \(\eta=\chi^2\) and \(J_\chi=\sum_u\chi(u)\chi(1-u)=a+ib\). Then the exact gram defect as an **integer matrix** is
\[
 \boxed{(S^{\mathsf T}S-(pI-J))_{xy}=-b\,\eta(y-x).}
\]
To prove this, write \(\tau(\psi)=\sum_u\psi(u)e^{2\pi i u/p}\). Orthogonality gives \(|\tau(\chi)|=|\tau(\eta)|=\sqrt p\); the elementary change of variables \(x+y=v,\ x=vu\) gives \(\tau(\chi)^2=\tau(\eta)J_\chi\) (the terms \(x+y=0\) cancel by \(\chi^2\) nontrivial). Also \(\tau(\bar\chi)=-\overline{\tau(\chi)}\), and \(\tau(\eta)\) is real because \(\eta(-1)=1\). At additive frequency \(t\ne0\), put \(z=(1-i)\chi(t)^{-1}\tau(\chi)/2\). The eigenvalue of \(S\) is \(z-\bar z\). Its square modulus is \(p-\eta(t)\Im(\tau(\chi)^2)=p-b\,\eta(t)\tau(\eta)\). The signed quadratic-residue kernel on the right has exactly the latter Fourier multiplier \(\eta(t)\tau(\eta)\), with both row sums zero. This proves the matrix equality without needing the sign of the quadratic Gauss sum.

Thus \(a^2+b^2=p\) follows from the Gauss norms. The involution \(u\mapsto1-u\) in \(J_\chi\) has one fixed term \(\chi(1/4)\in\{\pm1\}\), so \(a\) is odd and \(b\) is even. For prime \(p\), neither coordinate can be zero. In particular
\[
 d_4=\frac{p(p-1)b^2}{4}.
\]
The universal floor is attained in this family **iff \(p=a^2+4\)**. Necessity is immediate. For sufficiency, uniqueness of a representation of a prime as a sum of two squares up to units and conjugation follows from unique factorization in \(\mathbb Z[i]\); the parity of \(a,b\) fixes which side is even. The character choice may flip the sign of \(b\) but not its magnitude. Examples \(5,13,29,53\) attain the floor; \(37\) and \(101\) have \(|b|=6,10\) and strictly exceed it.

This is an exact two-copy “comparison with rigidity” benchmark: at these orders even the best possible regular norm error cannot be zero; its arithmetic part is a named Gaussian coordinate. It is also a constructive positive witness: use any primitive root to sort the four phases and orient two neighboring phases, rather than searching all tournaments. At orders \(3\bmod4\) the quadratic Paley construction instead has zero defect. For a prospective absolute construction, a genuine arithmetic calibration would have to distinguish these kinds of local phases rather than make every positive product surface pure by definition.
