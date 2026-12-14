# The exact information in unlabeled symplectic tame Tate rails

The [low-ramification obstruction](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f) gives an invisible change \(m\mapsto p^2m\) of Tate thickness. The [pointwise-labeled repair](https://github.com/eliottcassidy2000/abstract-structures/commit/a695b0e858daf100575491720d6e748fe29eb587) recovers the full integer from one coefficient prime. Here is an exact classification between those cases: when the Weil pairing is preserved as a map to the fixed root-of-unity target but the **embedded** root-of-unity subgroup is not labeled pointwise, the tame rails lose precisely a power of \(p^2\), and still read the residue unit.

Write a split Tate parameter over \(\mathbb Q_p\) as \(q=p^m u\), \(m>0\), \(u\in\mathbb Z_p^\times\). For each \(\ell\ne p\), keep the full integral \(\ell\)-adic representation with its \(\mathbb Z_\ell(1)\)-valued Weil pairing; isomorphisms must induce the identity on the pairing target. The Tate uniformization and Kummer description used here are in [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf). Choose coherent roots of \(p\), coherent roots of unity, a tame element \(\gamma\) of normalized \(\ell\)-coordinate one, and a lift of arithmetic Frobenius fixing the roots of \(p\). Such a lift exists in the tame semidirect product. A symplectic Tate basis gives
\[
   \rho(\gamma)=\begin{pmatrix}1&m\\0&1\end{pmatrix},\qquad
   \rho(F)=\begin{pmatrix}p&a\\0&1\end{pmatrix}.
\]
Here \(a\bmod (p-1)\mathbb Z_\ell\) is the unramified Kummer class of \(u\). Indeed principal units are uniquely \(\ell\)-divisible, and modulo \(\ell^j\) Kummer sends the quotient \(\mathbb F_p^\times/(\mathbb F_p^\times)^{\ell^j}\) injectively to the unramified cohomology; the two groups have the same order \(\gcd(\ell^j,p-1)\). The inverse system reads exactly the \(\ell\)-part of the residue unit. The choice of a tame inertia lift and Frobenius is made jointly for the curves compared, from the base, not read from either curve.

## Single coefficient prime

Any pairing-preserving intertwiner is upper triangular: over \(\mathbb Q_\ell\) it must carry the common unique inertia-fixed line to itself, and its determinant is one. Write it as \(C=\begin{pmatrix}s&b\\0&s^{-1}\end{pmatrix}\), with \(s\in\mathbb Z_\ell^\times\). Direct multiplication gives
\[
   C\rho_m(\gamma)=\rho_{m'}(\gamma)C\ \iff\ m'=s^2m,\qquad
   C\rho_a(F)=\rho_{a'}(F)C\ \iff\ a'=s^2a+s(1-p)b.
\]
Thus the rail isomorphism criterion is exactly
\[
 m'/m=s^2\text{ for a unit }s,\qquad a'\equiv s^2a\pmod {p-1}.
\]
This also intertwines the rest of tame inertia (through the \(\ell\)-coordinate by continuity) and the entire Galois action (wild inertia is trivial here). Inertia alone therefore reads \(v_\ell(m)\) and the unit square class, not the full unit. The residue-unit condition can be expressed without choosing a logarithm: the \(\ell\)-part of the residue unit on the target must be the \(s^2\)-th power of the source.

**Finite inertia-only level.** At \(\ell^j\), first read \(v=\min(j,v_\ell(m))\) from the ideal of entries of \(\rho(\gamma)-I\). If \(v=j\), the matrix is the identity. Otherwise divide the conjugacy equation by \(\ell^v\) and reduce modulo \(\ell^{j-v}\). The same triangular calculation there shows two units must differ by a square modulo \(\ell^{j-v}\); a diagonal lift proves sufficiency. Thus a calibrated single-level inertia test reads the truncated valuation and precisely the unit square class at its residual precision. No Frobenius claim at finite truncated levels is needed.

## All tame coefficient primes

If all symplectic rails agree, their valuations imply \(m'/m=p^e\) with \(e\in\mathbb Z\). If \(e\) were odd, some \(\ell\ne p\) would see \(p\) as a nonsquare unit. For odd \(p\), choose an odd positive integer \(A\equiv1\bmod4\) that is a nonresidue modulo \(p\); quadratic reciprocity gives Jacobi symbol \((p/A)=-1\), so one prime divisor of \(A\) works. For \(p=2\), take \(\ell=3\). Hence \(e=2k\). For every \(\ell\ne p\) the required square acts as \(1\) modulo \(p-1\), since \(p^{2k}\equiv1\) there (also for negative \(k\)). The Frobenius congruences are therefore exactly equality of the residue units in \(\mathbb F_p^\times\). Conversely, if the residue units coincide and \(m'/m=p^{2k}\), taking \(s=p^k\) and solving for \(b\) works on each rail.

**Conclusion.** Two split Tate parameters have the same full prime-to-\(p\) symplectic rails if and only if their residue units agree and their thicknesses differ by a power of \(p^2\). This proves the upper side of the earlier invisible-\(p^2\) example: it is exactly the remaining ambiguity, not merely one family of counterexamples. The classification concerns split Tate torsion over a fixed base field, not global height, nor inertia with uncalibrated domain automorphisms. If one also discards the fixed pairing target and allows similitudes, the diagonal determinant restriction disappears, and likewise the square restriction need not hold.
