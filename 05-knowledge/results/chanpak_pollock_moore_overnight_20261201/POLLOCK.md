# Every Pollock gap with ten distinct indices and edits of size at most two

The earlier [fixed-moment congruence theorem](../pollock_universal_gap_congruences_20261129/README.md) produces an exact gap \(h\) at every modular address, using a Walsh factorization of \(h\). For prime gaps its smallest witness in that family costs cubic height. Here we improve the absolute witness cost for **every** gap without imposing an address.

**Theorem.** For each integer \(h\ge1\), there exist two five-term sums of positive tetrahedral numbers of heights \(H,H+h\) with equal first and second moments of the indices; all ten indices can be distinct. A fixed pairing of the indices has displacements \((1,1,1,-1,-2)\). Moreover \(H=O(h^{3/2})\) with an absolute constant. This exponent is best possible in the entire class of constructions with uniformly bounded coordinate displacements, even without the equal-moment requirement.

Write \(F(z)=(z^3-z)/6\). Use the unshifted lists
\[
 X=(-a-2c-2,\;a-2c-2,\;c-1,\;-3c-1,\;0),
 \qquad
 Y=(-a-2c-1,\;a-2c-1,\;c,\;-3c-2,\;-2).
\]
Their coordinatewise difference is \(e=(1,1,1,-1,-2)\); \(\sum e_i=0\), \(e\cdot X=-4\), and \(e\cdot e=8\). This gives equal first and second moments. Cubic expansion gives
\[
 \sum_i \big(F(Y_i)-F(X_i)\big)
 =\frac12\sum_i e_i X_i^2+\frac12\sum_i e_i^2 X_i
   +\frac16\sum_i e_i^3
 =a^2+c.
\]
Set \(c=h-a^2\). The ten entries are distinct as affine polynomials in \(a,c\). On substitution, the difference of any two is a nonzero polynomial in \(a\) of degree at most two: the coefficients of \(a^2,a,1\) cannot all vanish unless the original affine polynomials were identical. Hence at most \(2\binom{10}2=90\) integers are excluded. Try the 91 consecutive values from \(\lfloor\sqrt h\rfloor\) through \(\lfloor\sqrt h\rfloor+90\). At least one makes all ten different. In this interval both \(a,c\) are \(O(\sqrt h)\), since \(|a^2-h|\le 180\sqrt h+8100\). Translate both lists by \(2-\min(X\cup Y)\) so that every index is at least 2. Translation preserves the gap because the first two moments agree; all resulting indices are \(O(\sqrt h)\).

For optimality in the bounded-edit class, fix a positive bound \(D\) on \(|Y_i-X_i|\) and suppose all indices are at least 2. Since each \(F(X_i)\le H\) and \(F(x)\ge x^3/8\) for \(x\ge2\), all \(X_i\le2H^{1/3}\). Expanding each of the five cubic differences yields \(h\le C_D(H+1)^{2/3}\). Thus \(H+1\gg_D h^{3/2}\) uniformly.

## Why it works, and what it does not prove

A bounded edit with zero total displacement preserves the quadratic moment on an affine hyperplane. On that hyperplane its height change is quadratic rather than cubic. The construction uses directions \(u=(-1,1,0,0,0)\) and \(v=(-2,-2,1,-3,0)\), where
\(\sum e_i v_i^2=\sum e_i u_i v_i=0\) and \(\sum e_i u_i^2=2\).
Thus \(v\) is a null direction of the quadratic form and is orthogonal to \(u\) for that form. The choice of base point makes the coefficient of \(c\) exactly one, letting the linear direction fill the entire error left after choosing \(a\) near the square root of the target. This replaces multiplicative factoring of the gap by a square plus a correction.

The Pollock conjecture asks for a prescribed **height**, not a prescribed gap between two unspecified heights, so the theorem does not prove that conjecture. The earlier modular theorem and the new height theorem solve different requirements; this result does not claim both simultaneously.

Run python3 pollock-replay.py to check the exact identities, disjointness and example certificates.

## Infinite absolute overlap with the actual tournament rail

This is independent of the bounded-edit gap theorem. The [four-state tournament construction](../chanpak_7_23_49_four_state_20261201/README.md) realizes \(6\cdot2^k+1\) for every \(k\ge1\). Direct expansion gives
\[
  2F(4u)+F(2u-1)+F(2u+1)+F(2)=24u^3+1.
\]
Therefore \(u=2^j\), \(j\ge1\), gives five positive tetrahedral terms for the **exact same height** \(6\cdot2^{3j+2}+1\). This is a literal infinite subfamily of common heights, not a modular match; it does not simultaneously hit the minus endpoint.

## Why this square-plus-correction construction needs five sites

This is a limitation of this particular mechanism, not a lower bound on Pollock representations. Remove untouched sites (\(e_i=0\)), and write \(r\) for the number of remaining sites. On the tangent space \(V=\{w:\sum e_iw_i=0\}\) put \(B(u,v)=\sum e_i u_i v_i\). The diagonal form \(B\) on the full space is nondegenerate; \(V=\mathbf{1}^{\perp_B}\), and \(\mathbf1\) is isotropic since \(\sum e_i=0\). Consequently \(V/\langle\mathbf1\rangle\) is nondegenerate of dimension \(r-2\). The linear coefficient in a common-translation direction vanishes, because that translation does not change the gap.

A square-plus-correction chart with nonzero square coefficient and nonzero linear correction therefore needs in this quotient a nonzero isotropic \(v\) with \(B(u,v)=0\) and \(B(u,u)\ne0\). At dimension two, the orthogonal complement of the line of a nonzero isotropic \(v\) is that line itself, and at dimension at most one there is no nonzero isotropic vector. Thus the chart needs \(r\ge5\). The five-site construction above achieves this exact threshold.
