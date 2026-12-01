# Level 11: square lattices, a common mod-five transfer, and the sign at 33

**December 1, 2026.** This extends the [one-sign transfer from the rational 3-cycle](../rational_three_cycle_one_sign_sqrt33_20261201/README.md), the [Gaussian tournament lattice](../chanpak_moonshine_prime_blocks_20261118/LATTICE.md), the [square-sum absorber work](../square_sum_prescribed_edge_absorbers_20261019.md), and the [Fibonacci–triangular branch schedules](../moore57_fibonacci_triangular_branch_cycles_20261128/README.md). The [indexed Palomar abstract](https://open-research-index.vercel.app/r/palomar/PALOMAR-2026-11-21-000011) identifies the level-11 congruence and its norm-form approach; the original Delphi page did not load. The arguments below give independently replayable computations and distinguish dynamical return, local Frobenius, and global functional equations.

## 1. The Palomar lattice and the old four heights

Let \(f=\eta(z)^2\eta(11z)^2=\sum a_nq^n\), the unique normalized [level-11 weight-two newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/), and \(S(q)=\sum_{n\ge1}\sum_{d\mid n,\ 11\nmid d}d\,q^n\). For the binary norm \(Q(x,y)=x^2+xy+3y^2\), let \(\Theta_Q=\sum_{(x,y)\in\mathbb Z^2}q^{Q(x,y)}\). Its weight-one character is the quadratic character of discriminant \(-11\), so \(\Theta_Q^2\) is weight two of level 11 with trivial character. The weight-two Eisenstein series of constant term one is \((11E_2(11z)-E_2(z))/10=1+\tfrac{12}{5}S(q)\). Since the cusp space is spanned by \(f\), constant and first coefficients give
\[
 5\Theta_Q^2=5+12S+8f.
\]
Indeed \(Q=1\) has two representations, giving coefficient four in \(\Theta_Q^2\). Reducing this exact identity recovers \(f\equiv S\bmod5\). The doubled norm-form shells at the old Fibonacci–triangular indices are therefore **4, 8, 80, 16** at \(1,3,21,55\), respectively. The replay independently counts the four-variable shells, rather than treating those numbers as a packing density.

There is a separate literal **square-lattice** model at the prime 2. The elementary equation \(E:y^2+y=x^3-x^2\) belongs to [the same level-11 isogeny class](https://www.lmfdb.org/EllipticCurve/Q/11/a/3) as \(J_0(11)\). It has a point of order five: for \(P=(0,0)\), tangent intersection gives \(2P=(1,-1)\), and doubling that point gives \(-P\). Counting over \(\mathbb F_2\) gives five points and \(a_2=-2\), so its Frobenius \(\pi\) satisfies \(\pi^2+2\pi+2=0\). The endomorphism \(i=\pi+1\) satisfies \(i^2=-1\), hence is an automorphism. In this Gaussian action,
\[
 E(\mathbb F_2)=\ker(1-\pi)=\ker(2-i)
   \cong \mathbb Z[i]/(2-i)
\]
as a module. On the fixed points \(i\) acts as 2, and any nonzero fixed point generates. The same ideal gives an index-five rotated square sublattice of \(\mathbb Z[i]\). Squaring \(2+i\) gives \(3+4i\), the 3–4–5 triangle. This is an exact periodic square tiling and five-element quotient, not a solution of the repo's finite-container packing problems. The discriminant-\(-11\) lattice of the Palomar proof is not the Gaussian lattice.

## 2. Fibonacci, triangular accumulation, and one Hecke recurrence

For good primes \(p\equiv1\bmod5\), for example 31, the congruence gives \(a_{p^r}\equiv r+1\bmod5\): the prime-power characteristic polynomial is \((T-1)^2\) modulo 5. The Fibonacci companion matrix has polynomial \(T^2-T-1=(T-3)^2\bmod5\), so scaling by \(3^{-1}\) makes it a nonidentity unipotent matrix as well. These are the same two-dimensional Jordan type, with two readings:
\[
 F_n\equiv 3^{n-1}a_{p^{n-1}}\pmod5,\qquad
 \frac{k(k+1)}2\equiv\sum_{r=0}^{k-1}a_{p^r}\pmod5 .
\]
The four indices are \((k,n)=(1,1),(2,4),(6,8),(10,10)\), with \(F_1=1\). Thus one can read the Fibonacci–triangular sequence by either a scaled term or an accumulated term of the **same** modular transfer. This does not classify integer coincidences; for the distinct exact tournament realization see [the earlier marked board](https://github.com/eliottcassidy2000/math/commit/6a9ac1532d92e8bac55c055e47687a6c11804639).

## 3. Which sign actually forces a zero?

The consecutive pair sums \((-2,-1/2,1)\) have product \(+1\), giving periodic difference transport; changing the last sign makes it \(-1\), forcing conjugate exchange and the field \(\mathbb Q(\sqrt{33})\) in the preceding construction. This is not the differential of the rational three-cycle: the ordinary scalar Jacobian of its return has multiplier \(35/8\). There is another exact role for \(-2\), namely the Frobenius trace \(a_2\) above. The two local eigenvalues are \(-1\pm i\); the reciprocal roots of the local zeta numerator have absolute value \(2^{-1/2}\). Neither statement turns a dynamical difference or local Euler factor into a zero of the Riemann zeta function.

But the **same quadratic character** that governs the six-cycle's Galois exchange also twists the level-11 modular Jacobian factor. At a good prime away from 33 the twisted Frobenius trace is \(\chi_{33}(p)a_p\); for example \(a_{53}=-6\) becomes \(6\), at the same prime where the dynamical Frobenius exchanges the two halves. At 2 it is unchanged. The twist is [the newform 1089.2.a.b](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/1089/2/a/b/); a model for the twist of the elementary equation above is \(y^2+y=x^3-363x+6322\) ([Cremona 1089j1](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allcurves/allcurves.00000-09999)). Its conductor is \(33^2\) and its root number is **−1**, so its elliptic \(L\)-function vanishes at \(s=1\) in the usual weight-two normalization. At 3 a ramified quadratic twist of good reduction has conductor exponent two and root number \(({-1}/3)=-1\); at 11 the ramified twist of the split-multiplicative representation likewise has exponent two and local sign \(({-1}/11)=-1\). The real sign is \(-1\), giving the product. See [the local twist rules](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1112.pdf).

The four other numbers can themselves be read as the magnitudes of fundamental twist discriminants. For the [same level-11 newform and its twists](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) the exact table is:

| Magnitude | Discriminant | Conductor | Root number |
|---:|---:|---:|---:|
| 1 | 1 | 11 | \(+1\) |
| 3 | \(-3\) | 99 | \(+1\) |
| 21 | 21 | 4851 | \(-1\) |
| 55 | \(-55\) | 3025 | \(+1\) |
| 33 (cycle field) | 33 | 1089 | \(-1\) |

For discriminants prime to 11 use \(W(E_D)=W(E)\chi_D(-11)\); at \(-55\) use the ramified sign at 11 and the good-prime twist at 5, of sign \(+1\). Signs \(+1\) say only that a central zero is not forced by antisymmetry. The signs at **21 and 33** force actual central zeros for their twisted \(L\)-functions, not zeros of \(\zeta(s)\). The Riemann hypothesis remains [open in the Clay listing](https://www.claymath.org/millennium/riemann-hypothesis/). The two return signs are linked here through the character of the explicit quadratic field, not through a general equivalence of dynamics and analytic zero locations.

Run `node replay.js` for norm shells, eta coefficients, Fibonacci–Hecke transfers, point counts on the two integral curves, and local sign arithmetic.
