# Three equal tame Frobenius clocks cost exactly three rows per orbit

Take three distinct prime missing axes \(q_1,q_2,q_3\), all different from the characteristic \(p\), and an observed ghost power \(r\) coprime to their product, in the [rational special-fiber model](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74). Suppose their three orders \(\operatorname{ord}_{q_i}(Q)\) over \(\mathbf F_Q\) are the same **order \(g>1\) prime to \(p\)**. The exact minimum size of an unordered rational multiset with a nonzero observed ghost is
\[
3gp.
\]
This includes conjugate cosets. It differs from the \(2gp\) cost of two synchronized axes with one split axis and complements the [equal power-of-two clock regime](https://github.com/eliottcassidy2000/math/commit/102d789934f32b8e52ec9db5fa2876557bd40817). For example over \(\mathbf F_{107}\), the missing indices 7, 13 and 127 have order three and require exactly 963 roots for the first ghost (versus 428 roots geometrically).

## Conjugate cosets do not lower this bound

As in the [two-axis synchronization calculation](riemann_ghost_exact_two_synchronized_frobenius_axes_20261210.md), drop zero roots and reduce multiplicities to least nonnegative residues modulo \(p\). On a coset of \(\mu_{q_1q_2q_3}\) they form a three-dimensional array with zero line sums over \(\mathbf F_p\). A nonzero plane slice has mass at least \(2p\): along rows each occupied row has mass at least \(p\), and column constraints require at least two occupied rows. A nonzero coset then has mass at least \(4p\) since two or more plane slices are necessary.

Choose any nonzero coset array with Frobenius orbit length \(e\). If \(g\mid e\), its entire coset orbit contributes at least \(4gp\). Otherwise the return multipliers \(Q^e\) all have order \(g'=g/\gcd(e,g)>1\). Each affine return has a unique fixed level and is conjugate by a translation to multiplication by \(Q^e\). Thus the stable-coset bound below applies to the return array with order \(g'\). It costs at least \(3g'p\) in each coset, hence \(3eg'p\ge3gp\) overall. We only lower-bound nonzero line-balanced arrays; no trace assumption is used in this descent.

## Stable coset lower bound

Slice along the first axis. At least one nonfixed orbit is occupied (there is only one fixed level and at least two nonzero slices). Its \(g\) slices have equal mass. If that mass exceeds \(2p\), it is at least \(3p\), because each row mass in a slice is a multiple of \(p\); the result follows. Two occupied nonfixed orbits would likewise already cost at least \(4gp\). So below \(3gp\) there is exactly one such orbit, with slices of mass \(2p\).

Each of those slices uses exactly two rows and two columns, and it is an alternating rectangle: each used row and column must have at least two nonzero entries. If there is also a nonzero slice at the fixed first level, that slice is invariant on the remaining two axes. It has a nonfixed row orbit of size \(g\) and mass at least \(p\) per row, so its cost is at least \(gp\), again bringing the total to \(3gp\).

It remains to exclude a single orbit of rectangles, with no fixed slice. Let \(T\) be the simultaneous \(Q\)-action on the trailing axes. A difference \(e_x-e_y\) of two distinct levels in one axis has nonzero projection to **every** primitive \(g\)-th character of \(T\). If its levels are in the same nonfixed orbit, the projection has factor \(1-\omega^{aj}\) with \(a\) a unit and \(j\ne0\bmod g\), hence nonzero. If they are in different orbits the projections cannot cancel, and at least one is nonfixed. These projections are defined after extending the coefficient field by a \(g\)-th root of unity, which is separable since \(p\ne g\). In the tensor product rectangle, the tensor of the \(\omega^a\) and \(\omega^{-a}\) components is nonzero and invariant. Hence the sum of all \(g\) transported rectangles is nonzero (on that component it is multiplication by \(g\)). This violates the first-axis line equations.

## Six-cell orbit slices attain the budget

For \(g\ge3\), on each trailing nonsplit orbit use consecutive levels \(0,1,2\). In their product put 
\[
R=(e_0-e_1)\otimes(e_0-e_1),\qquad C=R-TR .
\]
The two rectangles share just the equal-signed corner \((1,1)\), which cancels, so \(C\) has three \(+1\)'s and three \(-1\)'s on distinct cells. Its own line sums vanish. Place the translates \(T^i C\) on a full \(g\)-orbit of the first axis. The first-axis sum telescopes, and Frobenius preserves the array. Taking least positive residues of the signs gives exactly \(3p\) roots per slice, including when \(p=2\).

To ensure nonzero observed ghost, vary the three starting phases over their prime root-of-unity groups. The signed support gives distinct characters on the product of the phase groups, since there is at least one different level in every pair of distinct support addresses and \(r\) is coprime to every \(q_i\). Therefore its polynomial is not identically zero. It vanishes when any starting phase is 1 by that direction's line sums, so a nonzero evaluation uses genuine length-\(g\) nonsplit orbits on all three axes. This attains the bound.

For \(g=2\), put \(R\) on both nonfixed leading levels and put \(-2R\) on the fixed leading level. This has zero line sums, is invariant under Frobenius, and has no coincident support across its three slices. Here \(p\ne2\), so each signed scalar rectangle has mass \(2p\), yielding \(6p\). The same distinct-character argument detects the ghost. The broader equal-order range was also reached by a concurrent seminar argument using a fixed leading level instead of the six-cell slice.
