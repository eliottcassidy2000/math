# Reading the discriminant with four Neményi amplitudes

The local isothermal-net model gives four coefficients of a normalized signed stress amplitude and one hydrostatic constant. Start with a fixed net in its valid coordinate chart, body-force-free plane elasticity and no imposed boundary tractions. Write the amplitude as
\[
       \lambda(x,y)=c+bx+dy+e(x^2+y^2).
\]
One additional pressure observation recovers the hydrostatic constant once these four coefficients are known. The earlier split-branch probe sampled four points and found an oriented determinant proportional to the difference of the branch points. Here the two branch values may be conjugate and are unordered. [Five-stress derivation](../five_stress_connection_atlas_20261112/STRESS.md) · [Prior mod-48 and split-branch probe](../collatz48_branch_nemenyi_probe_20261130/README.md) · [Sáenz's five-constant theorem](https://doi.org/10.1007/s00707-008-0118-3)

Let \(q(t)=t^2-St+P\), and write \(K=\mathbb Q[t]/(q)\). Set \(f(t)=\lambda(t,0)\). The four observations are
\[
  \mathrm{Tr}_{K/\mathbb Q}f,\quad \mathrm{Tr}_{K/\mathbb Q}(tf),\quad
  [\lambda(0,1)-\lambda(0,-1)]/2,\quad
  [\lambda(0,1)+\lambda(0,-1)-2\lambda(0,0)]/2.
\]
The last two are \(d,e\). After removing the known contributions of \(e\), the first two observations have coefficient matrix in \(c,b\)
\[
   \begin{pmatrix}2&S\\S&S^2-2P\end{pmatrix}.
\]
Its determinant is \(S^2-4P\), exactly the discriminant of the two branches. These trace observations remain rational when the branch labels are conjugate. For two real roots they are weighted sums of ordinary real directional-amplitude readings. For nonreal roots they evaluate the algebraic extension of the polynomial, and are formal probes.

At any odd prime dividing the discriminant, the residue algebra is the dual-number algebra \(k[\epsilon]/(\epsilon^2)\). The trace of multiplication by \(a+b\epsilon\) is \(2a\). The four observations have rank exactly three: they lose the first derivative at the double root. Replacing the second trace by the coefficient of \(t\) in \(f\bmod q\), namely \(b+Se\), restores determinant 2 at every odd prime. For distinct roots it is their divided difference, and at a double root it is the derivative. For a primitive binary form, work at each prime in a projective chart with unit leading coefficient; a change of integral projective coordinates scales the discriminant by a unit square. Thus the eight-prime elliptic obstruction forces a rank drop in all eight arithmetic measurement matrices in their integral charts. The rank condition characterizes the local probe defect. Existence of a fourth elliptic quotient still requires a global map. Compare the more restrictive real stress-period conditions on the explicit punctured double cover in [LEVEL.md](LEVEL.md).

## Two comparisons with fixed-center recursion

For the accelerated odd Collatz step let its two halving counts be \(k,l\). On primitive coordinates the branches act by \([u:v]\mapsto[3u+v:2^k v]\). At each prime dividing the eleven-prime modulus \(M\), these matrices are invertible. If the two input points already collide and the common reduction is neither infinity nor \(-1/3\) at any of these primes, their images still collide at all eleven exactly when
\[
 k\equiv l\pmod {122{,}927{,}755{,}860}.
\]
Indeed equality at each prime requires \(2^{k-l}=1\). The orders of 2, in increasing prime order, are \(4,10,28,14,52,106,36,130,148,172,178\); their least common multiple is the stated period. At infinity and \(-1/3\) the two images agree for every clock at that prime. Equal short parity itineraries preserve all eleven collision depths because the common affine slope is a product of powers of 2 and 3. Modulo 48 provides four such shortcut decisions. This tests transport of necessary arithmetic data, including the exceptional residue cases. [Earlier determinant identity](../collatz48_branch_nemenyi_probe_20261130/README.md) · [Hostile examples for every mod-48 label](DYNAMICS.md)

The earlier fixed-center construction uses two contractions to split each flank of a marked interval. It extends to all eleven primes by taking \(\ell_\pm(t)=M(t\pm2)/(4M+1)\). Both images of \([-1,1]\) are disjoint and avoid zero; a common prefix of length \(j\) adds \(j\) to the collision valuation at every prime dividing \(M\). This creates arbitrarily deep eligible pairs, even though the elliptic question asks for a map on the complementary Jacobian. The incoming Chebyshev control exhibits the distinction in characteristic zero: its first complement contributes an actual \(E_6\), then its next two complements contribute none. [Fixed-center construction and exact elliptic control](../fixed_center_fractal_hyperelliptic_20261130/README.md)
