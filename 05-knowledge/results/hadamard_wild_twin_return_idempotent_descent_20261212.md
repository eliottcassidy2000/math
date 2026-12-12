# Wild twin return: an exact projector test and an obstruction hidden arbitrarily deep

This extends the [eight-vertex scalar cone](hardy_zero_matching_wild_return_four_pair_cone_20261212.md). With six or more missing pairs, requiring the simultaneous twin swap can obstruct a marked lift even when its first **nonzero** Schur digit looks compatible. The exact test is whether a specified binary projector lifts to a projector commuting with the *whole* return. This is a finite model over \(\mathbb Z_2\), not an absolute shtuka.

## From the Schur chart to one integral equation

Use an even number \(m\) of missing pairs, with the invariant odd-weight palette and balance. In the representative/pair-sum chart let \(A\) be the fixed odd skew representative block, \(Q\mathbf1=0\) the balanced skew half-sum block, and \(R=S/4\) the normalized Schur block. By the existing formula \(R=Q-QA^{-1}Q\). Since \(A\bmod2=I+J\), \(A\) is unimodular. Put
\[
X=A^{-1}Q,\qquad Y=A^{-1}R,\qquad X-X^2=Y.
\]
The conditions on \(Q,R\) are exactly that \(X,Y\) are self-adjoint for the alternating form with matrix \(A\), and each kills \(\mathbf1\). (Over \(\mathbb Z_2\), the resulting skew matrices have zero diagonal because there is no 2-torsion.) The seed fixes \(\bar X\). Consider the branch \(Y\equiv0\bmod2\), where \(\bar X\) must be an idempotent.

## Exact projector criterion

A lift with that seed exists if and only if there is a self-adjoint idempotent \(E\) over \(\mathbb Z_2\) with
\[
\bar E=\bar X,\qquad E\mathbf1=0,\qquad [E,Y]=0.
\]
In fact solutions and these projectors are in explicit bijection. Let \(g(Y)\) be the small root: the convergent Catalan series \(Y+Y^2+2Y^3+5Y^4+\cdots\), which satisfies \(g(1-g)=Y\), takes values in \(2\operatorname{End}\), and kills \(\mathbf1\). Then
\[
X=g(Y)+(1-2g(Y))E,\qquad
E=(X-g(Y))(1-2g(Y))^{-1}.
\]
In the forward direction \(E\) commutes with \(g(Y)\), and \(X\) uses the two roots on its two summands. In the reverse direction \(X\) commutes with \(Y=X-X^2\) and therefore with \(g(Y)\). Subtracting the two root equations factors as \((X-g)(X-(1-g))=0\), giving \(E^2=E\). The inverse factor is a unit; self-adjointness, the balance vector, and the binary seed are preserved in both directions.

A positive criterion follows. Write \(Z=2^{-k}Y\) if \(Y\ne0\). Suppose \(\bar Z\) preserves the two seed subspaces and its two restricted characteristic polynomials are coprime in \(\mathbb F_2[t]\). Hensel factorization and the polynomial CRT give the spectral projector \(E\) onto the second, idempotent-one, block. It commutes with \(Z\) and is self-adjoint because it is a polynomial in \(Z\). It kills \(\mathbf1\): this vector is killed by \(Z\), and the block of seed one has no zero eigenvalue modulo 2, since the other block contains the nonzero reduction of \(\mathbf1\). Thus the entire tower lifts on the coprime branch.

## Failure arbitrarily late despite compatibility of the first nonzero digit

Take \(m=6\) (twelve original vertices). Partition the alternating lattice into an orthogonal sum of three unimodular symplectic planes \(C,B,D\), with \(\mathbf1\in C\). This is possible since \(\mathbf1\) is primitive in a unimodular alternating lattice: pair it with a vector of pairing 1 and split off that plane, then split its complement. Let \(E_0\) project onto \(D\), and let \(Z_0\) project onto \(B\oplus D\). Let \(V\) interchange \(B,D\) by mutually inverse symplectic identifications and be zero on \(C\). It is self-adjoint and kills \(\mathbf1\).

For any \(N\ge1\), take
\[
Y_{\rm good}=2Z_0,\qquad Y_{\rm bad}=2(Z_0+2^N V),\qquad \bar X=\bar E_0.
\]
These are self-adjoint, satisfy balance, and agree modulo \(2^{N+1}\); their first nonzero digit is the same, and commutes with the seed. The good chart lifts with \(E_0\). The bad chart cannot lift. If \(E\) commutes with \(Z_0+2^N V\), compress the commutator to \(W=B\oplus D\). The \(Z_0\) part is exactly zero on this compression (it is the identity on \(W\)). The remaining part is \(2^N[E_{WW},V_{WW}]\). After dividing, reduce modulo 2: \(\bar E_{WW}\) is the projector onto \(D\), which does not commute with the interchange of \(B,D\). Contradiction.

The obstruction can therefore sit at any prescribed depth, not only in the first vanishing Schur digit. The first-digit test is sufficient when the two spectral branches are coprime, but resonant blocks need the actual invariant decomposition of the integral object. This makes precise what the binary return forgot: not a collection of unrelated missing bits, but one projector satisfying a single identity across scales.
