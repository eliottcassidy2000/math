# What the Frobenius spectrum fixes about finite stable lines on the middle lattice

2026-12-11 · Lagrange

For the [level-11 marked lattice segment](riemann_level11_joint_branch_lattice_square_law_20261211.md), consider all stable lines in the **middle** projective lattice, rather than only one marked endpoint. In the repeated-eigenvalue-mod-5 determinant sectors the divided polynomial is \(g(y)=by^2+ey-c\), with discriminant \(D=e^2+4bc\). The trace and determinant give \(25D\) as their usual spectral discriminant. They do not fix the two directions or their coincidence depth, as [the spectral-passport calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796956402110249) shows. Nevertheless they fix the **eventual total finite-level count**: it is \(2\cdot5^{v_5(D)/2}\) for a nonzero square \(D\), and zero for a nonsquare \(D\). I give the full transient count and the posterior law even for nonsplit spectra.

## 1. The time to plateau or extinction

Write \(t=v_5(D)<\infty\), and \(d=\min(v_5(b),v_5(e),v_5(c))\). Put \(m=\lfloor t/2\rfloor\); necessarily \(d\le m\). Let \(Y_n\) be the total number of roots of the homogeneous form on \(\mathbf P^1(\mathbb Z/5^n)\), for \(n\ge1\). Then
\[
 Y_n=
 \begin{cases}
 6\cdot5^{n-1},&n\le d,\\
 5^{d+\lfloor(n-d)/2\rfloor},&d<n\le t-d,\\
 2\cdot5^m,&n>t-d,\quad D\text{ a square},\\
 0,&n>t-d,\quad D\text{ nonsquare}.
 \end{cases}
\]
For \(n\le d\) the tested homogeneous equation is zero. For deeper levels divide by \(5^d\), and multiply the root count at depth \(n-d\) by \(5^d\), the number of lifts of a projective residue. A primitive binary quadratic has at most two roots in the first link. Choose an integral projective chart whose excluded residue is not a root of the primitive reduction. All roots are then affine in that chart, its leading coefficient is a unit, and completing the square reduces the count to square roots of a unit-square multiple of \(D/5^{2d}\). The stated formulas follow from the exact powers-of-5 square-root count.

In particular the first permanent plateau or extinction occurs at \(n=t-d+1\). In the nonsplit case the last depth with candidates is \(t-d\), provided this is positive. At that last positive depth the count is \(5^m\), except when \(t=2m,d=m\ge1\): then the last layer contains all \(6\cdot5^{m-1}\) lines. Thus a nonsplit spectrum of large valuation can have huge transient lift counts despite having no infinite branch at all.

## 2. Posterior for nonsplit spectra in the deep sector

In the deep determinant sector, \(e\in5\mathbb Z_5\) and the other coefficient digits are Haar, by the [marked-image computation](https://github.com/eliottcassidy2000/math/commit/f9b5260d5af0fc55bbf52b9b1ab6192ecf87c9ea) from the [LMFDB adelic image](https://www.lmfdb.org/EllipticCurve/Q/11/a/3). Condition on a discriminant cylinder of exact valuation \(t\), specifying its unit digits to any precision greater than \(t\). Define \(\chi\) as the quadratic sign of its unit at 5. For \(t=0\), \(d=0\) almost surely. For \(t\ge1\), the following are the **unnormalized** masses for \(d\), in units of the probability of a residue at the prescribed discriminant precision:
\[
\begin{array}{c|c}
 d &\text{mass}\\\hline
 0 & 8/5\\
 d\ge1,\ 2d<t &(24/5)5^{-d}\\
 d=t/2\ge1,\ t\text{ even} &(5+\chi)5^{-d}.
\end{array}
\]
For \(d=0\), the repeated first discriminant digit with \(e\equiv0\) requires exactly one of \(b,c\) to be a unit. Varying the nonunit partner on that branch gives the density \(8/5\). For \(d\ge1\) the initial all-zero cost is \(1/25\), the later costs are \(1/125\), and scaling the discriminant by \(5^{2d}\) refunds two digits per step. This leaves \(5^{1-d}\) times the primitive unrestricted likelihood. For a nonzero discriminant unit \(D'\) the mod-5 count of triples with discriminant \(D'\) is \(25+5\chi\): for fixed \(e\), the equation \(4bc=D'-e^2\) has four solutions if the right side is nonzero and nine otherwise. For a zero discriminant residue there are 24 primitive triples. At every such primitive triple the discriminant gradient has a unit, so the first-digit count continues at every further digit. This proves the table including the nonsquare-unit terminal weight.

The posterior normalizers are
\[
 \begin{cases}
 (14-6\cdot5^{-m})/5,&t=2m+1,\\
 14/5+(\chi-1)5^{-m},&t=2m\ge2 .
 \end{cases}
\]
For split spectra this recovers the posted result. For nonsplit spectra it gives an exact false-survival curve: the probability of a finite candidate at depth \(n\) is the posterior mass of \(d\le t-n\). In particular it is one through depth \(t-m\), zero from \(t+1\) on, and explicitly interpolates between. As \(t\to\infty\), all three spectral types have the same limiting posterior \(P(d=0)=4/7,\ P(d=j)=(12/7)5^{-j}\) for \(j\ge1\). This law has mean \(15/28\). The spectrum pins the very long apparent survival to within a tight number of digits even when there are no actual branches.

The coefficient depth is a scalar-congruence invariant of the middle lattice: it reads divisibility of the trace-free part after the common division. Additional determinant digits do not bias the conditional coefficient law, since on the prescribed \(a\bmod25\) coset the determinant map has the unit derivative \(2a-5e\). Both these observables, the total projective count and the spectral cylinder, are conjugacy invariant. Therefore the finite conditional statements are prime-density ratios by finite Chebotarev, not assignments of prime probabilities to an unnamed framed direction.

## Finite check

Modulo 125 in the deep sector \(e\equiv0\bmod5\), the counts at the chosen discriminant residues \(1,2,5,25,50\), split by \(d=0,1\), are respectively
\((2500,0),(2500,0),(5000,0),(5000,3750),(5000,2500)\).
The square classes 25 and 50 thus have different primitive terminal weights even at the first precision that sees them.
