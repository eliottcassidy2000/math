# Every exact Pollock gap admits every modular address

November 29, 2026. This extends the [two-guard 49 construction](../pollock_49_square_phase_two_guard_20261129/README.md) and the [Gauss circle family](../pollock_gauss_circle_gap_spectrum_20261129/README.md). It does not prove absolute Pollock coverage.

**Theorem.** For each positive gap \(h\), modulus \(m\ge1\), and target residue \(r\), there are infinitely many lower heights \(H\equiv r\bmod m\) for which \(H,H+h\) are sums of five positive tetrahedral numbers and the two five-index lists have equal first and second moments. One can prescribe any positive factorization \(h=uvw\). Thus the theorem includes even gaps. For the prescribed factorization, a witness can be found at height \(O((u+v+w+m)^3)\).

## The independent fifth index

Write \(F(x)=(x^3-x)/6\), \(s=u^2+v^2+w^2\), and \(D=3s-4\). Choose \(A\equiv u+v+w\bmod2\), \(A\ge u+v+w+4\), and \(y\ge2\). Take the four indices
\[
(A+\varepsilon_1u+\varepsilon_2v+\varepsilon_3w)/2
\]
for the four sign rows of product \(-1\) (lower) or \(+1\) (upper), and append the same **independent** fifth index \(y\). The moments are \(2A+y,\ A^2+s+y^2\), and the change in cubic moment is \(6uvw\). The lower height satisfies
\[
12H=A^3+DA-6h+2(y^3-y).
\]
These identities follow by summing the sign monomials; only the constant and the full product survive in degrees at most three. For \(w=1\) the Gauss circle slice is the earlier subfamily \(A=2t-g,\ y=t+2g\). Freeing \(y\) preserves equal moments **within** each pair, though the common moments vary across pairs.

## Local solvability at every prime

For \(p\ge5\), it suffices to find a regular affine point on
\[
A^3+DA+2y^3-2y=C,\qquad C=12r+6h ,
\]
meaning at least one of \(3A^2+D,6y^2-2\) is nonzero modulo \(p\). Holding the other variable fixed then lifts one digit at a time. At 5 and 7 the minima of the number of regular pairs over all \((D,C)\) are 1 and 3; the accompanying replay checks all these cells.

For \(p\ge11\), homogenize. There are at most three points at infinity and they are smooth because the top form is \(A^3+2y^3\). If the cubic is geometrically reducible it has a line component over the algebraic closure. It cannot be vertical or the line at infinity; substituting \(y=\lambda A+\beta\) forces \(1+2\lambda^3=0,\ \beta=0,\ D=2\lambda,\ C=0\). Thus the line is rational over \(\mathbb F_p\), and \(6\lambda^2A^2-2\) vanishes at at most two affine points of it, so it supplies a regular point.

If absolutely irreducible and smooth, the [Hasse–Weil bound](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec_full.pdf) gives at least \(p+1-2\sqrt p>3\) projective points. If absolutely irreducible and singular, its smooth normalization has genus zero by the plane cubic genus formula; the same bound there gives \(p+1\) points. At most two points over the unique geometric singularity are discarded (its total delta invariant is 1), and at most three at infinity. A smooth affine point remains. The regularity needed for lifting is therefore available in every case.

At 2 and 3, fix any admissible \(A\). The independent \(F(y)\) is onto each prime power. For even \(y\) at 2, or arbitrary \(y\) at 3, shifting \(y\) by \(p^{j+1}\) changes \(F(y)\) by \(p^j\) times a unit modulo \(p^{j+1}\), for \(j\ge0\). Expand the difference: the extra factor \(3y^2-1+3y p^{j+1}+p^{2j+2}\) is a unit and the denominator 6 removes exactly one factor of \(p\). The same holds with an arbitrary digit multiplying the shift, giving the induction.

To assemble, use periods \(p^{k+1}\) for both variables at \(2^k,3^k\), and \(p^k\) elsewhere. For the \(A\)-part at 2, the expanded numerator difference has an extra factor of 2 since \(3A^2+D\) is even at the required parity. Thus this period accounts for both factors of 2 in the denominator 12. If 2 is absent from \(m\), impose the required parity of \(A\) separately. Combine by CRT in each variable, then choose positive representatives with \(A=O(u+v+w+m)\), \(y=O(m)\). Adding arbitrary multiples of the combined period to \(y\) proves infinitude.

Example: for gap 49, \(53514\to53563\) has lower residue 32 modulo \(11^2\cdot13\), outside the previously controlled prime bank. Its lists are \((49,43,43,35,12)\) and \((50,42,42,36,12)\).

## Exact cheapest cube gaps

With no congruence imposed, the minimum for a given factorization takes \(A=u+v+w+4,\ y=2\), by termwise monotonicity. The lower height is
\[
F(u+v+2)+F(v+w+2)+F(w+u+2)+2.
\]
Convexity of \(F\) and AM–GM give a lower bound \(3F(2h^{1/3}+2)+2\). For a cube \(h=k^3\) it is attained at \(u=v=w=k\), so the minimum in this family is exactly \(3F(2k+2)+2=4h+O(h^{2/3})\). In particular the first pair is **32 to 33**, from \((4,4,4,2,2)\) and \((5,3,3,3,2)\); the gap 27 gives 254 to 281. A prime gap instead has only the factorization \(1,1,h\) up to permutation, leaving cubic cost. Thus the third coordinate improves the earlier square-root factorization bottleneck at cubes, without removing the prime bottleneck.

The congruence theorem cannot be read as an all-heights theorem. At fixed \(h\) there are finitely many factorizations, and both \(A,y=O_h(X^{1/3})\) for heights at most \(X\), so only \(O_h(X^{2/3})\) heights occur in this family. The next missing ingredient is exact descent or a new family, not further modular tests.

**Replay:** node replay.js checks the exact moment and height identities on 2,916 pairs, the examples, finite-field regularity through 97 with one extra lift per cell, and small-prime filler lifting through exponent six.
