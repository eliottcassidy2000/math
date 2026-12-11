# The optimal signed GRH window is unique and has only simple real zeros

Continue [Hadamard's signed first variation](https://github.com/eliottcassidy2000/math/commit/e8bcb03fa4646e358527d24272265e9b12ea922b). Work in that same continuum problem: real-even signed physical densities of mass one supported on \([-1/2,1/2]\), angular Fourier transform \(F\), and
\[
 J(F)=\int_0^\infty y|F(y)|\,dy .
\]
Existence is as in the signed-window notes. The following concerns the **window transform**, not any Dirichlet \(L\)-function or its zeros.

## A positive variation removes every forbidden zero

Let \(F_*\) be an optimizer, hence \(\int_0^\infty y\,\operatorname{sgn}(F_*)\,G\,dy=0\) for every admissible even variation of mass zero. Suppose \(F_*\) has any nonreal zero or any multiple real zero. By evenness and reality it then has a factor of one of the following types:
\[
 P(y)=y^2+\beta^2,\qquad
 (y^2-\zeta^2)(y^2-\overline{\zeta}^{\,2}),\qquad
 (y^2-a^2)^2 .
\]
Here the first handles a purely imaginary zero, the second a nonreal zero off the axes, and the third a multiple real zero \(a\ne0\). Each \(P\) is even and nonnegative on the real line, positive almost everywhere. Set \(G(y)=y^2 F_*(y)/P(y)\) with the removable values filled in. It is entire of exponential type at most \(1/2\), real-even and square integrable on the real line; at infinity its rational factor is bounded. The \(L^2\) Paley–Wiener theorem therefore gives a signed inverse density on the required support, also in \(L^1\) by compactness of that support. It has zero mass because \(G(0)=0\). Its weighted cost is finite by the same rational bound and continuity on compact intervals. Thus \(G\) is an admissible variation. But
\[
 \int_0^\infty y\,\operatorname{sgn}(F_*(y))\,G(y)\,dy
 =\int_0^\infty\frac{y^3|F_*(y)|}{P(y)}\,dy>0,
\]
contradiction. This uses variation through signed densities; adding positivity constraints on the physical density would require another argument.

## Uniqueness and critical zero density

Two optimizers have the same sign almost everywhere by the exact wrong-sign mass formula. All of their real zeros are simple and hence sign-changing, so their complete zero sets coincide. By Hadamard factorization of entire functions of exponential type, their quotient is \(\exp(Ay+B)\); evenness and mass one force it to be identically one. In particular the normalized product is \(F_*(y)=\prod_{a>0:F_*(a)=0}(1-y^2/a^2)\).

The type is exactly \(1/2\). If it were smaller, \(F_*(cy)\) for a fixed \(c>1\) sufficiently close to one would still have type at most \(1/2\), would belong to the same real-even Paley–Wiener class with mass one, and would lower the objective by \(c^{-2}\). Because \(F_*\) is bounded on the real axis it is in the Cartwright class. The [Cartwright zero-distribution theorem](https://doi.org/10.1093/qmath/os-7.1.46) together with evenness gives
\[
 \#\{a\in(0,R): F_*(a)=0\}\ \sim\ R/(2\pi).
\]
Equivalently the two vertical types sum to one. All counted zeros now belong to the signed sequence without loss of density or multiplicity.

## The first and second variations of individual zero locations

For each positive zero \(a\), the entire function \(G_a(y)=y^2F_*(y)/(y^2-a^2)\) is again admissible as a zero-mass variation. Therefore its defining zero obeys the exact balance equation
\[
 \int_0^\infty \frac{y^3|F_*(y)|}{y^2-a^2}\,dy=0.
\]
This is an ordinary convergent integral: the simple zero of \(F_*\) cancels the real pole in absolute value. It is a signed balance of the two sides of a specified zero on the same spectral frame.

There is also an exact local stiffness for a finite set of distinct specified positive zeros \(a_i\). Set \(F_\epsilon=F_*+\sum_i\epsilon_i G_{a_i}\). All other zeros retain their signs and locations for sufficiently small \(\epsilon\), since outside disjoint neighborhoods of the selected zeros the real ratio \(F_\epsilon/F_*\) is uniformly close to one. The unique local zero at \(a_i\) moves by
\[
 -a_i\epsilon_i/2+O(\|\epsilon\|^2),
\]
because \(G_{a_i}(a_i)=(a_i/2)F_*'(a_i)\) and the other variations vanish there. The exact wrong-sign mass identity, integrating a linear profile over the interval between old and new zeros, now gives
\[
 J(F_\epsilon)-J(F_*)=
 \sum_i\frac{a_i^3|F_*'(a_i)|}{4}\epsilon_i^2+O(\|\epsilon\|^3).
\]
In these coordinates the quadratic cost is diagonal. This controls finite zero shifts of the optimizing window, not cancellation among arithmetic zeros.
