# Exact full-depth adaptive budget for all hidden-relation output ranks

Work in the fixed coordinate chart of [Hadamard's full-depth theorem](https://github.com/eliottcassidy2000/math/commit/3f8463f7fc4b3a93c2b43a832852b5aa2a8031e9): \(R=\mathbb Z/p^E\), unknown \(s\times r\) matrix M, and a query asks the common p-adic depth of \(Mx-b\), capped at E, with x primitive. Put \(q=p^s\). Then the exact deterministic worst-case adaptive budget is
\[
\boxed{Er(q-1)}
\]
for all primes p and all \(E,r,s\ge1\). The fixed budget remains \(r(q-1)q^{E-1}\). In particular the binary two-relation, three-output, depth-five example has adaptive budget 70 exactly, versus 57,344 fixed. This settles the open multi-output case in the fixed chart, not the separate cost of locating an unknown chart.

## Stronger covering formulation

A punctured matrix module can be covered by translated evaluation cylinders
\[
Mx\equiv b\pmod{p^t},\qquad 1\le t\le E,
\]
none containing the zero matrix, if and only if there are at least \(Er(q-1)\) cylinders in the smallest such cover. Here no restriction in the lower bound requires \(b\) to have valuation exactly \(t-1\); it need only be nonzero modulo \(p^t\). For the matching cover, use coordinate evaluation in each column at each depth and all nonzero first differing digits of that column. The lower bound allows arbitrary mixtures of input columns and arbitrary overlapping cylinders.

For every projective output line \(\ell\subset \mathbb F_p^s\), choose a primitive lift \(v_\ell\in R^s\) and test the rank-one slice
\[
C_\ell=\{v_\ell w^\top:w\in R^r\}.
\]
It is a copy of \(R^r\) since some coordinate of \(v_\ell\) is a unit. Each cylinder excluding zero can meet **at most one** of these projective slices: the first nonzero p-adic digit of b must lie in the residue output line of the slice, since \(Mx=v_\ell(w^\top x)\) there. On that slice the restriction is either empty or exactly a scalar cylinder \(w^\top x\equiv c\bmod p^t\) excluding zero. Use the unit coordinate to solve the scalar congruence; verify the other coordinates are consistent before retaining it.

A scalar punctured slice requires \(Er(p-1)\) such cylinders. For completeness, take a primitive \(p^E\)-th root \(\zeta\), and for each scalar cylinder form
\[
1-\zeta^{p^{E-t}(w^\top x-c)}.
\]
The product vanishes everywhere other than \(w=0\), and is nonzero there. Its character expansion shows that its sum over \(R^r\) is in \(p^{Er}\mathbb Z[\zeta]\). At zero each factor has \(p\)-adic valuation at most \(1/(p-1)\), since \(c\) is nonzero modulo \(p^t\). Thus at least \(Er(p-1)\) factors occur. This is Hadamard's scalar cyclotomic argument, applied separately and disjointly, rather than one factor per arbitrary output coordinate.

Now multiply the scalar budget by the number \((p^s-1)/(p-1)\) of projective output lines. In an optimal cover each cylinder is charged to exactly one chosen rank-one slice, and every slice must pay its full scalar budget.

## From covers to interactive queries

On the worst-case branch let the adversary always answer the least depth attained by any matrix still feasible. A depth-d answer, if d<E, then removes precisely the intersection of the current feasible set with the cylinder of depth \(d+1\); no feasible matrix had depth smaller than d. A full-depth answer removes none. If the algorithm identifies a unique matrix \(M_*\), these deleted cylinders cover every other matrix. Translate by \(M_*\) so the survivor is zero, and apply the covering bound. An algorithm that guesses each coordinate column from low to high needs at most \(q-1\) probes per digit: guess all but one of the possible output digits, conditioned on the prefix already recovered. It attains the lower bound.

A separate exact set-cover replay in the smallest mixed-output multi-relation case \(p=2,E=2,r=s=2\) found 27 distinct zero-excluding cylinders, no cover of size 11, and a cover of size 12. This is a finite comparison/chart measurement statement; it does not provide across-prime descent.
