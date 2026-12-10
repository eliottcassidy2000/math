# First-dyadic Artin rank for every nonabelian cyclic-index-two 2-group

December 10, 2026. Extends the [cyclic and abelian ranks](absolute_artin_cyclic_first_dyadic_frattini_rank_20261210.md) and the [extraspecial glue calculation](https://github.com/eliottcassidy2000/math/commit/531133aecb7e573ba60da0af415ced393c6be8aa). This is finite integral Artin descent, not an analytic absolute shtuka.

Let \(G\) be a nonabelian finite 2-group with a cyclic subgroup \(\langle a\rangle\) of index two and order \(2^m\), \(m\ge2\). Set \(n=2^{m-1}\). Among integral extensions of \(\mathbb Z_2\) split on every proper subgroup, nonsplit modulo 2, and faithful modulo 2 on \(\Phi(G)\), the minimum **total** rank is
\[
 n+5\text{ unless }G=Q_8;\qquad 9\text{ for }Q_8 .
\]
This includes the dihedral, generalized quaternion, semidihedral and modular presentations.

## Rational cost and a stable integral realization

Choose \(b\notin\langle a\rangle\), with \(bab^{-1}=a^k,\ b^2=a^t\). Here \(t\) is even, since otherwise \(b^2\) would generate \(\langle a\rangle\) and \(G\) would be cyclic. We have \(k^2=1\) and \(kt=t\) modulo \(2^m\). The subgroup of squares and commutators is exactly \(\Phi=\langle a^2\rangle\), with quotient \(\mathbf F_2^2\) on axes \(a,b\). Detecting its involution \(z=a^n\) requires a primitive rational cyclotomic sector of dimension at least \(n\), besides the saturated fixed-lattice rank five from the elementary quotient. For \(Q_8\) the minimal negative rational sector has dimension four instead of two, and [the extraspecial calculation](https://github.com/eliottcassidy2000/math/commit/531133aecb7e573ba60da0af415ced393c6be8aa) attains total rank nine.

For every other case take \(L=\mathbb Z_2[\zeta_{2^m}]\), with \(a\) multiplication by \(\zeta\). Let \(\sigma(\zeta)=\zeta^k\) and let \(b\) act by \(f\mapsto c\sigma(f)\), where the unit \(c\) satisfies \(c\sigma(c)=\zeta^t\). The nonidentity square roots of one modulo \(2^m\) give the following choices:
- \(k=1+n\) for \(m\ge3\): \(1+k=2+n\) has valuation one, so use \(c=\zeta^j\) with \((1+k)j\equiv t\).
- \(k=n-1\) for \(m\ge3\): \(kt=t\) forces \(t=0\) or \(n\); use \(c=1\) or \(\zeta\).
- \(k=-1\): \(t=0\) or \(n\), using \(c=1\) for zero. For \(t=n\), \(m\ge3\), put \(h=\sqrt{-3/5}\in\mathbb Z_2\) (the unit is \(1\bmod8\)). Then the explicit unit
\[
 c=(1+2h\sqrt2)+i(2-h\sqrt2)
\]
has conjugate norm \(5+10h^2=-1=\zeta^n\). Both \(i,\sqrt2\) are in \(L\) through \(\zeta_8\). This is the generalized quaternion case beyond \(Q_8\). For \(m=2\) only inversion remains, yielding \(D_8,Q_8\).

Modulo 2, \(a\) is a single Jordan block of length \(n\). Its fixed line has generator \(v=(\zeta-1)^{n-1}\bmod2\), and \(b\) fixes this line: both \(c\) and \(\sigma(\zeta-1)/(\zeta-1)\) have residue one at the cyclotomic uniformizer.

## One half-vector preserves both tests

Use the sharp [elementary first-layer extension](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md) \(E_0\) of rank five with generator \(a\) first and \(b\) second. In its two-row discrepancy subspace \(2B/2E_0\) the coboundary under \(a\) has zero second row. Choose \(w\) in the augmentation kernel whose invariant residue is the second-row unit, e.g. twice the sign coordinate for the character supported on \(b\). Adjoin \((w,v)/2\) to \(E_0\oplus L\) using the indicated integral lift of \(v\), and give \(L\) augmentation zero. Both residues are invariant, so the extension is stable, and every proper subgroup retains its frame inside \(E_0\).

The central involution acts by \(+1\) on \(E_0\) and \(-1\) on \(L\), so its difference on the half-vector is \((0,-v)\), nonzero mod 2 in the glued lattice because the only added binary relation is \((w,v)\), with \(w\ne0\bmod2\). This detects the cyclic Frattini group. Any fixed frame mod 2 must then lie in the unglued coset. For a representative \((e,l)\) in that coset, invariance under \(a\) means
\[
 (D_a e,(a-1)l)=\lambda_a(w,v)\bmod2 .
\]
The second row forces \(\lambda_a=0\); hence \(l\bmod2\) is on the \(a\)-fixed line. Since \(b\) fixes it, the \(b\)-equation forces \(\lambda_b=0\) as well. The \(E_0\) coordinate would be an impossible global frame mod 2. This attains \(n+5\) with just one glue bit.

The operative property is not that the second generator acts trivially on all the detector modulo 2; it suffices that it preserve the first generator's fixed line. That weaker condition is what allows the same construction across the nonabelian families above.
