# An exact conductor-site budget from two simultaneous rank constraints

Let \(E=\mathbf F_p^r\) with \(p\) odd, and let \(L\subset\Lambda^2(E\oplus\mathbf F_p e_0)\) be a realizable \(d\)-dimensional row space in the [tame central-lifting test](fermat_actual_habiro_plucker_conductor_row_spaces_20261210.md). For a projective decomposable row \(z\), let \(P_z\) be its underlying two-plane. The legal inertia lines for \(z\) are exactly the lines in \(P_z\cap E\). In particular, a row with nonzero power readout has just one choice, while a pure commutator row has an entire projective line of choices. The assertion follows by choosing the designated inertia vector \(v\) first and writing a nonzero representative as \((w-ce_0)\wedge v\).

For each linear subspace \(U\le E\), define
\[
 B_L(U)=\left\langle z\in L:\ z\ne 0\text{ decomposable and }P_z\cap E\not\subset U\right\rangle .
\]
Then the minimum number of tame sites realizing \(L\) **and** a surjective marked quotient onto \(E\) is
\[
 \boxed{\quad d + \max_{U\le E}\bigl(\operatorname{codim}_E U-\dim B_L(U)\bigr).\quad}
\]
This formula has both a construction and a short certificate of necessity. If \(d\ge r\), exactly \(d\) sites suffice iff \(\dim B_L(U)\ge\operatorname{codim} U\) for every \(U\). Testing only \(U=0\) and \(U=E\), even together with full total inertia support, is not enough.

## Proof

Let \(s\) be the largest number of simultaneously independent rows and independent legal inertia lines. On the finite ground set of pairs \((z,\ell)\) with \(z\) a projective decomposable row in \(L\) and \(\ell\le P_z\cap E\) a line, take the two represented matroids choosing column representatives of \(z\) and \(\ell\) respectively. [Edmonds's intersection theorem](https://www.sciencedirect.com/science/article/pii/S0167506008708173) gives \(s=\min_X(r_{\rm row}(X)+r_{\rm in}(S\setminus X))\). For a subspace \(U\), take \(X\) to be the pairs whose inertia line is not in \(U\); its row rank is \(\dim B_L(U)\) and the complementary inertia rank is at most \(\dim U\). Conversely, for any \(X\), take \(U\) to be the span of inertia lines in the complement. Then every pair with inertia outside \(U\) belongs to \(X\), so \(r_{\rm row}(X)\ge\dim B_L(U)\). Therefore
\[
 s=\min_{U\le E}\bigl(\dim U+\dim B_L(U)\bigr).
\]

Extend an optimal independent row set to a decomposable basis of \(L\), assigning arbitrary legal inertia to each added basis row. Its total inertia rank is exactly \(s\): otherwise the assigned pairs would contain more than \(s\) independent inertia lines and their rows are already independent. Add \(r-s\) sites with zero row to supply the missing inertia directions. Zero rows are possible with \(w=c=0\). The [simultaneous tame realization](fermat_actual_habiro_plucker_conductor_row_spaces_20261210.md) assigns the prescribed tame data to distinct primes, and the total inertia spanning \(E\) ensures surjectivity. Conversely, from any board with \(n\) sites retain \(d\) whose rows form a basis. Those \(d\) inertia lines have rank at most \(s\), and the remaining \(n-d\) contribute at most \(n-d\) ranks. Thus \(r\le s+n-d\), giving equality in the claimed minimum.

## Why full inertia support can still cost extra primes

Write \(E=A\oplus W_1\oplus\cdots\oplus W_b\) with \(\dim A=a\) and all \(W_i\) two-dimensional. Take
\[
 L=\Lambda^2(A\oplus k e_0)\ \oplus\ \bigoplus_i\Lambda^2 W_i,\quad k=\mathbf F_p .
\]
A decomposable row lies in just one summand. Indeed the rank of a block-diagonal alternating bivector is the sum of the block ranks, whereas a nonzero decomposable bivector has rank two. All inertia directions together span \(E\). Yet every \(W_i\) has only one projective row, so it can contribute only one inertia direction to a row basis. Taking \(U=A\) gives \(\dim B_L(A)=b\) and certifies a deficit \(b\). The upper bound matches: use the \(a\) power rows \(e_0\wedge a_j\) and one row per \(W_i\) with a chosen inertia line, then extend to a basis. Thus the exact budget is \(d+b\). For \(a=2,b=1\) this gives \(r=d=4\) and five sites, not four. Taking \(b={a\choose2}\) gives unbounded deficit even with \(d=r=a^2\).

There is a coarse converse when total inertia support is all of \(E\). For any \(U\), choose a basis of \(B_L(U)\) from the defining rows. The plane of every row of \(B_L(U)\) that is decomposable is contained in the sum of these basis planes: recover the plane by contractions against linear functionals. The inertia outside \(U\) comes from these planes, so \(r-\dim U\le2\dim B_L(U)\) after reduction modulo \(U\). The deficit is thus at most \(\lfloor r/2\rfloor\). The block examples with \(d=r=a^2\) attain \((r-\sqrt r)/2\), asymptotically sharp even when the number of independent tests equals the generator rank.

The algorithm is polynomial in the explicitly listed legal pairs by ordinary linear matroid intersection. This is not a complexity claim in the compact input \((p,L)\), since enumerating decomposable rows may be expensive. The distinction is between one-site-per-direction rank and one-site-per-independent-inertia rank, not a claim about scalar ring identification or least prime size.
