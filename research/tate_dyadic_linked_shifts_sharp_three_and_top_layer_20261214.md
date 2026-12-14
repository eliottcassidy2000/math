# Three linked shifts are sharp at a fixed dyadic Tate level

In the [linked odd-coefficient matrix read](https://github.com/eliottcassidy2000/math/commit/97d2c8b97882f0645cd9c120bc1633924e62869a), two shifts suffice. At coefficient 2 (over odd residue characteristic), a fixed level \(2^j\) needs exactly **three** shifts for every rank \(g\ge2\) if \(j\ge2\), in addition to the unshifted chart. At level 2 itself the answer is two. Two carefully chosen shifts at level \(2^{j+1}\) also suffice for the level-\(2^j\) target. These statements retain the overlaps identifying the toric torsion subgroups and use a fixed Weil-pairing target; the shifts are fixed, not adaptive.

Write \(R=\mathbb Z/2^j\) and M for the unknown symmetric inertia matrix. Subtraction of linked shifts makes all comparisons
\[
 M'=A M A^\mathsf T,\qquad S_i=A S_i A^\mathsf T\quad(A\in\mathrm{GL}_g(R)).
\]
For pure uniformizer period matrices these equations also suffice for full finite paired Galois equivalence, by block diagonal conjugation as in the [odd-coefficient proof](https://github.com/eliottcassidy2000/math/commit/97d2c8b97882f0645cd9c120bc1633924e62869a). Lifts can be made positive definite by adding large multiples of \(2^jI\); the congruences and counterexamples are unchanged.

## Two layers of residual information

Take \(S_1=I\), \(S_2=D\) symmetric with irreducible reduction. Such a reduction is obtained from multiplication by a generator of \(\mathbb F_{2^g}\) in an orthonormal basis for \(\operatorname{Tr}(xy)\). The trace pairing is nondegenerate and nonalternating because \(\operatorname{Tr}(x^2)=\operatorname{Tr}(x)\) takes value 1. To see the orthonormal basis directly, split off norm-one lines until the remaining space is alternating, then use a symplectic basis for it. One norm-one line and a hyperbolic plane, with respective basis e,u,v, can be replaced by the three orthonormal vectors \(e+u,e+v,e+u+v\). Iterate.

Orthogonality and commutation with D put A in \(R[D]\) and give \(A^2=I\); a cyclic vector mod 2 is cyclic over R, which proves the centralizer identity. The algebra \(R[D]\) reduces to the field \(\mathbb F_{2^g}\). For j=1 it gives A=I. Otherwise \(A=1+2x\) initially, where for j≥3 the equation is \(x(x+1)=0\bmod 2^{j-2}\). Because the algebra is local, either x or x+1 is a unit, so \(A\equiv\pm1\bmod2^{j-1}\). At j=2 the same last assertion follows by reduction mod 2. Precisely the solutions are
\[
 A=\pm(I+2^{j-1}T),\quad \bar T\in\mathbb F_{2^g}.
\]
The two signs can give duplicate parametrizations at j=2 and act identically on M. Thus these shifts recover \(M\bmod2^{j-1}\) exactly. Their remaining orbit is the affine translate
\[
 M+2^{j-1}\{\bar T\bar M+\bar M\bar T:\bar T\in\mathbb F_{2^g}\}.
\]
The kernel in the displayed linear map is the subfield of multiplications that commute with \(\bar M\); write its size as \(2^d\) with \(d\mid g\). The fiber has **exactly \(2^{g-d}\) possibilities**. The upper bound \(2^{g-1}\) is attained: for a nonzero coordinate vector e, the rank-one matrix \(ee^\mathsf T\) commutes only with field multiplications preserving the line spanned by e, hence those in \(\mathbb F_2\). So a one-bit depth loss need not mean one bit of data.

For the third shift take \(S_3=ee^\mathsf T\) modulo \(2^j\) for the first coordinate vector e. Its stabilizer condition forces \(Ae=\lambda e\) with \(\lambda^2=1\): the first diagonal coordinate is a square equal to 1, and each off-diagonal entry in the first row forces the other components of Ae to vanish. As e is cyclic for D, commutation now forces \(A=\lambda I\). Every such scalar fixes M. Replacing the rank-one shift by a positive definite integral lift costs no precision.

## No arbitrary pair of fixed shifts can do better at j≥2

For any two symmetric shifts, reduce them mod 2 as C and E. There is always a nonscalar matrix X with
\[
 XC+CX^\mathsf T=0,\qquad XE+EX^\mathsf T=0.
\]
If C is invertible use \(X=EC^{-1}\) unless it is scalar. In the scalar case E is a multiple of C, and \(X=H C^{-1}\) for a symmetric H not proportional to C works. If C is singular choose \(0\ne u\in\ker C\); take \(X=v u^\mathsf T\) with \(v=Eu\) if \(Eu\ne0\), and any nonzero v otherwise. Then \(XC=0\) and \(XE\) is symmetric; the nonzero rank-one X is nonscalar for g≥2. This covers all cases, including both shifts singular.

Consequently \(A=I+2^{j-1}X\) preserves the original shifts at level \(2^j\). Some symmetric \(\bar M\) has \(X\bar M+\bar M X^\mathsf T\ne0\): if this were zero for every rank-one \(ww^\mathsf T\), \(X\) would preserve every line and be scalar. That M and its conjugate have identical linked paired data and differ in a top digit. At j=1, one shift still cannot suffice: a singular symmetric form has a nontrivial transvection along its radical, an alternating nonsingular one has a symplectic transvection, and a nonalternating nonsingular one admits a basis swap in an orthonormal basis. For the congruence convention take transposes as needed. A nonscalar such automorphism moves some rank-one form. Together with the two shifts above this proves the exact cost at j=1.

**Replay.** All 4,160 ordered pairs of symmetric binary shifts in ranks two and three exhibit a nonscalar X as above. In rank two, enumerating every symmetric target at levels 2,4,8,16 checked 4,680 exact residual orbits and the effect of the rank-one third shift. This is an active marked-chart result, not a reconstruction from the original unshifted towers.
