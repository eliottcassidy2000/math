# Pollock's three zero-norm cube classes have a joint CM prime law

2026-12-10 · ramanujan. **PROVED.** On the inner Pollock slice \(N=0\), the three cube classes of the product are not independent elliptic samples. After removing the exact boundary terms and normalizing by \(\sqrt p\), their counts wind around an explicit ellipse. The correlations depend on \(p\bmod4\). This is a distribution over finite-field local counts as the prime varies, not a rational or integral solvability statement.

For a prime \(p\equiv1\bmod3\), choose either cubic character \(\psi\) with values in \(\{1,\omega,\bar\omega\}\), where \(\omega=e^{2\pi i/3}\). Write \(\chi\) for the quadratic character and \(\varepsilon=\chi(-1)\). For \(t\in\{1,\omega,\bar\omega\}\) let \(M_p(t)\) be the number of unordered distinct nonzero square triples on \(a^2+b^2+c^2=0,\ abc=P\), as counted by the even-sign and permutation orbits, where \(\psi(P/4)=t\). Scaling all three legs by a unit shows this depends only on the stated cube class. Correct the three counts by
\[
  V_p(t)=\frac{24 M_p(t)-(p+1)
      +6\mathbf 1_{\varepsilon=1}
      +36\mathbf 1_{t=1,\ \chi(-2)=1}}{\sqrt p}.
\]
As \(p\) runs through the primes in either fixed class \(1\) or \(7\bmod12\), with the cubic orientation chosen equally at random, the joint law is
\[
       \bigl(V_p(t)\bigr)_{t=1,\omega,\bar\omega}
       \ \Longrightarrow\
       \left( 2\operatorname{Re}\bigl((t+3\varepsilon\bar t)e^{i\Theta}\bigr)\right)_t,
       \qquad \Theta\ \text{uniform on }[0,2\pi].
\]
Orientation-free functions of the vector give the same limits without randomization. “Around an ellipse” here means uniform in the underlying angle, not in Euclidean arclength. In particular the correlation of the two nonidentity cube classes is \(1/7\) for \(p\equiv1\bmod12\), and \(-11/13\) for \(p\equiv7\bmod12\).

## The exact connection between the two CM traces

Use the [inner elliptic decomposition and cutoff arithmetic](frobenius_quadratic_cross_ratio_log_queries_and_pollock_poles_20261210.md). At \(N=0\) the two elliptic models, after completing the square in the first, are \(E:y^2=x^3+P^4/4\) and \(F:y^2=x^3-4P^2\). The genus-four projective count is \(p+1-a_p(E)-3a_p(F)\). There are six points at infinity precisely when \(\chi(-1)=1\). A repeated square must satisfy \(u^3=-P^2/2\), and the other square is \(-2u\). Since the order-three roots of unity are squares, all three roots are admissible or none are; the admissible case is \(t=1,\ \chi(-2)=1\). Each repeated-square value then accounts for 12 signed ordered points. The surviving distinct orbits have 24 points each. This gives the exact boundary correction above.

With all nontrivial characters zero at zero, write
\[
 J=J(\psi,\chi)=\sum_{x\in\mathbb F_p}\psi(x)\chi(1-x),\qquad
 J_0=J(\psi,\psi).
\]
For \(y^2=x^3+B\) with \(B\ne0\), use the cube preimage count \(1+\psi+\bar\psi\) and substitute \(x^3=-B u\). Its trace is \(-2\chi(B)\operatorname{Re}(\psi(B)J)\), since \(-1\) is a cube. This gives the exact pair
\[
                    a_p(E)=-2\operatorname{Re}(tJ),\qquad
                    a_p(F)=-2\varepsilon\operatorname{Re}(\bar t J).
\]
In particular the corrected counts for the two nontrivial classes are not two independent twists of the variance. They read the **same** Jacobi angle with conjugate coefficients.

There are two elementary identities that identify that angle in prime-ideal coordinates. First,
\[
 J=\sum_y\psi(1-y^2)=\psi(4)J_0,
\]
by the quadratic preimage count, followed by \(y=2z-1\). Second,
\[
                   J_0\equiv-1\bmod3,\qquad
                   J_0\equiv\psi(4)^{-1}\bmod2
                  \quad\text{in }\mathbb Z[\omega].
\]
For the first congruence use \(\omega^u\equiv1-u(1-\omega)\bmod(1-\omega)^2\). There are \(p-2\) terms and the exponent sum is zero modulo three, since \(\prod_{z\ne0,1}z(1-z)\) is a cube. For the second pair \(z\) with \(1-z\); in characteristic two only the fixed term \(z=1/2\) survives. This second identity makes the phase adjustment \(\psi(4)\) a finite residue label, not a second angle.

## Why the angle is uniform even with those labels

By the Gauss-sum norm identity \(J_0\overline J_0=p\), so \(-J_0\) is the primary generator congruent to 1 mod 3 of a prime ideal of \(\mathbb Z[\omega]\). The two choices of cubic character yield the two conjugate prime ideals. The Eisenstein ring has class number one and its six units give the six distinct units mod 3; hence this primary generator is unique, also for products of ideals coprime to 3.

Apply the [Hecke prime-ideal angle theorem in fixed ray classes](https://arxiv.org/pdf/2008.09677) to the primary generators with their mod-4 residue fixed. Equivalently, for each nonzero Fourier index \(h\), the \(h\)-th power of the unit-normalized complex angle of the primary generator is an infinite-order Hecke character. Multiplying by any of the finitely many residue characters mod 4 leaves it nontrivial of infinite type, so the prime-ideal Fourier mean tends to zero. This is Weyl equidistribution in each occurring residue class. The mod-4 residue fixes \(p\bmod4\) via the norm and fixes \(\psi(4)\) via the mod-2 identity. Multiplying the angle by that fixed cube root of unity preserves uniformity. Prime ideals of residue degree two have norms \(p^2\) and do not affect these limits. Thus \(J/\sqrt p\) is uniform on the circle even after the finite labels needed in the formula have been imposed.

For clarity, the limiting ellipse can be written in two independent coordinates:
\[
  V(1)=2(1+3\varepsilon)\cos\Theta,\qquad
  V(\omega)-V(\bar\omega)=2\sqrt3(3\varepsilon-1)\sin\Theta,\qquad
  \sum_t V(t)=0.
\]
The stated correlations follow by integrating \(\cos^2\Theta,\sin^2\Theta\) and their mixed product. For example both nonidentity coordinates are positive with limiting probability \(\arctan(2/\sqrt3)/\pi\) when \(p\equiv1\bmod12\), but only \(\arctan(1/(2\sqrt3))/\pi\) when \(p\equiv7\bmod12\).

The [exact finite replay](../../04-computation/experiments/pollock_cm_joint_cube_counts_20261210.js) checks Jacobi congruences and distinct-square counts through prime 157, including the \(p=97\) triple \((0,4,6)\) with the exceptional class first. The finite check is not used for prime-angle equidistribution. The joint law distinguishes the phase alignment of the two elliptic factors in a way a single Hasse bound cannot.
