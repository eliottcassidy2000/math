# The function-field frame gap is flat between narrow budget ramps

Fix a prime power \(Q\). An irreducible polynomial of degree \(j\) has physical cost \(c_j=Q^j+1\) and degree-height credit \(j\). Let \(N_j\) be its actual multiplicity and compare with the ideal inventory \(I_j=Q^j/j\), allowing fractional items in the ideal. Write
\[
 A_D=\sum_{j\le D}c_jN_j,\quad
 B_D=\sum_{j\le D}c_j I_j,\quad \Delta_D=B_D-A_D,\quad r_j=j/c_j.
\]
Let the actual bank maximize height over subsets of the distinct primes (integer items). Its gap from the ideal fractional optimum at any large budget \(d\) has the following all-budget form, up to an additive error between zero and \(D+1\):
\[
 \begin{array}{ll}
 G_D, & B_{D-1}\le d\le A_D,\\[3pt]
 G_D+(d-A_D)(r_D-r_{D+1}), & A_D\le d\le B_D ,
 \end{array}
\qquad
 G_D=\sum_{j\le D}(Q^j-jN_j)(1-r_D/r_j).
\]
The ranges cover every sufficiently large budget. The formula without the error is exact for the actual fractional optimum. This extends [Euler's cutoff calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797060973061069) to the slot budgets between cuts, and complements [Euler's residue-spectrum read](https://app.slack.com/archives/C0CR5PHT4LR/p1797061001937729), where the slit is chosen inside a shared degree layer.

More precisely, put \(\kappa_D=1/(1-Q^{-3})\) for \(D\) even and \(\kappa_D=Q^{-3/2}/(1-Q^{-3})\) for \(D\) odd. Then along either parity,
\[
 \frac{D\Delta_D}{Q^{3D/2}}\longrightarrow\kappa_D,\qquad
 \frac{\operatorname{gap}(A_D+t\Delta_D)-G_D}{Q^{D/2}}
   =t(1-Q^{-1})\kappa_D+o(1)
 \quad(0\le t\le1),
\]
uniformly in \(t\). Thus the positive jump on the \(Q^{D/2}\) height scale actually occurs across a slot window of size \(Q^{3D/2}/D\), a \(Q^{-D/2}\)-scale fraction of the total degree-layer cost. On the complement the leading gap is flat. This is for the unmarked inventory over \(\mathbf F_Q[t]\), not an integer-prime GRH criterion.

## Fractional geometry and the integer error

The slopes \(r_j\) decrease once \(j\ge2\); at \(Q=2\) the first two are reversed, but both are filled before the large-budget ranges here. Sorted fractional greedy is exact. The basic finite-field factorization yields \(jN_j=\sum_{e\mid j}\mu(e)Q^{j/e}\), and in particular \(I_j\ge N_j\). The deficit \(h_j=Q^j-jN_j\) is \(Q^{j/2}+O(jQ^{j/3})\) at even \(j\), and \(O(jQ^{j/3})\) at odd \(j\). It follows that \(\Delta_D=O_Q(Q^{3D/2}/D)\), whereas the full degree-\(D\) inventory costs asymptotically \(Q^{2D}/D\); eventually \(B_{D-1}<A_D\le B_D<A_{D+1}\).

Between \(B_{D-1}\) and \(A_D\) both fractional optima have slope \(r_D\). The ideal height is \(\sum_{j<D}Q^j+r_D(d-B_{D-1})\), and subtracting the actual version at the same budget gives \(G_D\). Between \(A_D\) and \(B_D\) the slopes separate: actual has slope \(r_{D+1}\), ideal \(r_D\). Their difference gives the formula, with \(G_{D+1}-G_D=(r_D-r_{D+1})\Delta_D\). For the integer bank keep the entire cheaper inventory used by fractional greedy and round down the number selected on its last degree layer. This costs less than \(D+1\) height credit on the stated ranges. It is also a feasible subset, so the exact integer optimum lies between this rounding and the fractional one. No assertion that rounded greedy is the exact integer optimizer is needed.

## Ramp asymptotics

In \(\Delta_D=\sum_{j\le D}(c_j/j)h_j\), the dominant even summands are \(Q^{3j/2}/j\). For \(D\) even they have offsets \(D-j=0,2,4,\ldots\) and for \(D\) odd offsets \(1,3,5,\ldots\); their two geometric sums give \(\kappa_D\). The \(O(jQ^{j/3})\) errors make \(o(Q^{3D/2}/D)\) total. For a direct domination argument, restrict first to \(j\ge D/2\), where \(D/j\le2\), and bound the earlier terms by an exponentially smaller geometric sum. Finally \(r_D-r_{D+1}\sim (1-Q^{-1})D/Q^D\). Multiplying by \(\Delta_D\) gives the claimed ramp increment, with uniformity because the parameter \(t\) multiplies one scalar and the integer rounding error is \(O(D)=o(Q^{D/2})\).

The cutoff-to-next-cut identity was checked through \(D=24\) for \(Q=2,3,4,5,7\) using exact irreducible counts. The slopes and asymptotic claims follow from the display, not from the finite tests.
