# The 9/4 fold: sparse moment matrices, quartic defects, and prime knots

**Status.** Exact matrix and sparsification criteria equivalent to RH, a uniform sign margin for the proposed dilations under RH, and an obstruction to a parity-only proof. No independent proof of RH is claimed. The [verified Dirichlet result](https://math.mit.edu/~drew/shortgrh/) gives both conclusions for the actual zeta function.

This connects the earlier [prime-area and quartic note](rh_prime_area_mobius_quartic_20261208.md) and [folded Euler jets](signed_transports_and_arithmetic_readouts_20261208.md#4-dirichlet-grh-as-one-euler-jet-row-energy) to [marked word matrices](collatz_operator_tensor_bridges_20261007.md), [odd-square Pythagorean addresses](../../07-reflections/odd-square-ordinals-and-operation-compatible-natural-addresses-opus-20260823.md), [stitched even/odd sheets](collatz_spectrum_equality_and_stitched_sheets_20261005.md), the [9/4 versus 4/3 matrix-multiplication lemma](../../01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md), and the [factorization Gram matrix](factorization_9_4_hexagon_19_20261208/README.md). Each retains a particular coordinate; none transfers the matrix-multiplication exponent to zeta.

## 1. A Pythagorean wedge and its trace-square test

Put \(D=9/4\), \(z=\rho-1/2=a+i b\), and \(t=D/(D-z^2)\), with \(\rho\) a nontrivial zeta zero. In the critical strip \(|a|<1/2\), \(\Re t>0\), \(|1-t|<1\), and \(\sum_\rho |t_\rho|<\infty\). The right-triangle legs of the denominator are \(D-a^2+b^2\) and \(2|ab|\). The tangent ratio is maximized over \(b\) at \(|b|=\sqrt{D-a^2}\). At that point the hypotenuse is \(2\sqrt{D(D-a^2)}\), giving
\[
|\arg t|\le\arcsin(|a|/\sqrt D)<\alpha,\qquad \alpha=\arcsin(1/3).
\]
This is the exact geometric role of \(3/2=\sqrt{9/4}\), not a quarter-turn symmetry of the zeros.

In the earlier Möbius chart \(w=(\rho-1)/\rho\), write \(v=w+w^{-1}\). The two folds differ by the real fractional-linear map
\[
v=2-\frac{t}{D-2t},\qquad \Im v=-\frac{D\Im t}{|D-2t|^2}.
\]
The reciprocal-quartic discriminant is \(\Delta=(v-\bar v)^2=-4(\Im v)^2\). For a nonreal conjugate folded pair \(t,\bar t\) of common multiplicity \(m\), take the two consecutive moment coordinates \(1,u\). Its local Hankel matrix and determinant are
\[
H^{(t)}_{ij}=m(t^{i+j+1}+\bar t^{\,i+j+1}),\quad i,j\in\{0,1\},\qquad
\det H^{(t)}=-4m^2|t|^2(\Im t)^2.
\]
This is the Vandermonde determinant times the product of the two weights. Hence the nonnegative squared-imaginary-part defect of the quartic is an exact weighted negative Gram determinant:
\[
-\Delta=\frac{D^2[-\det H^{(t)}]}{m^2 |t|^2 |D-2t|^4}.
\]
Sum this over nonreal pairs (with zero on the real blocks), or square each term if taking the literal sum of squared discriminants. Both sums converge, since \(\Im t=O(|\Im\rho|^{-3})\) and the zero count per unit height grows logarithmically. Either vanishes exactly under RH. The determinant of the summed \(2\times2\) matrix is **not** the sum of these local determinants. Positive blocks can mask an indefinite pair.

## 2. Detect the local defects with matrices made only from Euler jets

Define \(m_u=\sum_\rho t_\rho^{u+1}\) for real \(u\ge0\), using the principal power on the right half-plane. Integer \(m_k\) are the Taylor coefficients at zero of \(-2\,d\log(\xi(1/2+(3/2)\sqrt{1-v}))/dv\), whose Euler jets are taken at \(s=2\). The factor two counts both functional-equation mates in the all-zero sum; it may instead be absorbed by squaring the folded \(\xi\). Half-indices require no new zero data:
\[
m_{k+1/2}=\sum_{j\ge0}(-1)^j\binom{1/2}{j}
                   \sum_{\ell=0}^j(-1)^\ell\binom j\ell\,m_{k+\ell}.
\]
Indeed \(|1-t|<1\), and the outer series after forming each finite inner sum converges absolutely by \(\sum_j|\binom{1/2}{j}|<\infty\) and \(\sum_\rho|t_\rho|<\infty\). Taking even, odd, or half-integer matrix coordinates means sampling a bilinear form, not discarding one of the complex signs.

For any \(h\ge0\) and stride \(r=1,\ldots,9\), **RH holds iff all finite matrices**
\[
\big[m_{2h+r(i+j)}\big]_{0\le i,j\le N}
\]
**are positive semidefinite**. In particular each of the grids of naturals, strictly half-integers, evens, or odds suffices on its own. To see this, the real polynomial \(p\) in the sparse coordinate has quadratic form \(\sum_\rho t_\rho^{2h+1}p(t_\rho^r)^2\), with the square inside before taking conjugate pairs. Under RH \(0<t\le1\), so this is nonnegative. For the converse, \(r\alpha<\pi\) makes \(u=t^r\) injective in the folded wedge and nonreal whenever \(t\) is nonreal.

Here is a finite negative certificate, also proving that cancellation of two different pairs cannot evade every matrix. Pick a nonreal coordinate \(u_0\) and a radius \(0<R<|u_0|\) with only finitely many nodes outside it. Prescribe \(p_L(u)=u^L q_L(u)\). Use real Lagrange interpolation to make \(p_L\) zero at all other outside nodes, and give it conjugate values at the two target nodes chosen to make their weighted squares add to \(-2\). The coefficient norm of \(q_L\) is \(O(|u_0|^{-L})\): the interpolation set is fixed and the two nonzero prescribed values for \(q_L\) scale by \(|u_0|^{-L}\). The inside tail is \(O((R/|u_0|)^{2L})\) by summability of the weights. Thus the quadratic form is negative for all large \(L\). This proves the criterion without solving for zeros from finitely many moments or assuming Hankel determinants split into blocks. It gives an independent-proof target on arithmetic moments, not a proof of their positivity.

These stride bounds have a sharp **synthetic** test, using arbitrary conjugate strip orbits instead of zeta zeros. For unshifted \(h=0\), the largest guaranteed stride for just the Hankel family is 9. For \(r\ge10\) a strip node can have argument \(\pi/r\), so it and its conjugate land at the same negative real node. The combined positive mass \(2m\Re t\) makes every ordinary Hankel matrix positive although the orbit is off-line. The argument range is attained continuously along the right triangles above as \(a\) varies toward \(1/2\).

If both unshifted matrices \([m_{r(i+j)}]\) and \([m_{r(i+j+1)}]\) are tested, all strides \(1\le r\le18\) suffice. Gather coincident \(u=t^r\) nodes before interpolation; the grouped weights have positive real part, since each summand \(t\) does. Nonreal \(u\) gives an indefinite pair by the same certificate, and negative real \(u\) gives a negative form in the shifted family by isolating that real node. Since \(r\alpha<2\pi\), a positive real \(u\) cannot arise from a nonreal \(t\). For every \(r\ge19\) the angle \(2\pi/r\) is available and gives a positive-node alias, invisible even to both matrices. This is a geometric sparsity threshold, not a statement that actual zeta zeros occupy the hostile angles. It is analogous to the lost signed modes in the old factorization Gram matrix: matrix multiplication can preserve full marked blocks, while a power or projection can merge distinguishable labels.

## 3. The 4/3 threshold works uniformly, with exact rational knots

Let \(F_1(x)=A(x)/x^2\), \(C=2+\gamma-\log(4\pi)\). The preceding [area proof](rh_prime_area_mobius_quartic_20261208.md#1-doubling-really-is-equivalent-to-rh) gives under RH
\[
\tfrac23-C+o(1)\le \sqrt x(1/2-F_1(x))\le\tfrac23+C+o(1).
\]
For all \(\lambda\ge4/3\) the errors at \(x\) and \(\lambda x\) are uniformly small as \(x\to\infty\), hence
\[
\inf_{\lambda\ge4/3} \sqrt x\,[F_1(\lambda x)-F_1(x)]
\ \ge\ \tfrac23(1-\sqrt3/2)-C(1+\sqrt3/2)+o(1)
=0.0031220\ldots+o(1).
\]
Here \(\sqrt3/2\) comes from the \(1,\sqrt3,2\) triangle. The shared 4/3 and 9/4 from the old matrix-multiplication work do not supply this constant: it comes from the prime-square term and the absolute zero sum.

For any fixed dilation \(\lambda>1\), \(A(\lambda x)-\lambda^2 A(x)\) is concave between successive knots \(x=q/\lambda\) with \(q\) prime. In such an interval its first term is affine and its second is negative convex. Thus checking only those knots is exact. For \(\lambda=a/b>1\) with positive integers \(a,b\), at a prime \(q\) the integer-coefficient functional is
\[
b^2 A(q)-a^2 A(bq/a)
=\sum_{p\le bq/a} [(a^2-b^2)p-b(a-b)q]\log p+
 \sum_{bq/a<p\le q}b^2(q-p)\log p.
\]
The first coefficient factors as \((a-b)((a+b)p-bq)\). It marks a single negative packet below \(bq/(a+b)\). Doubling recovers the half-prime test, with the transition at \(q/3\); at \(4/3\) use the quarter-grid knots \(3q/4\), with the inner coefficient \(7p-3q\). This is a literal arithmetic effect of the half/quarter addresses, separate from the half-index matrices.

Positive weights, odd support, density one, and the exact knot geometry do not suffice. For a countermodel take weights 0 on the evens and \(2(1+\epsilon n^{\beta-1}\cos(\tau\log n))\) on the odds, with \(1/2<\beta<1,\ \tau>0,\ 0<\epsilon<1\). These weights are positive on the odds and their summatory function is \(x+O(x^\beta)\). The corresponding area is
\[
A_{\rm model}(x)=x^2/2+\epsilon\Re\!\left[
\frac{x^{1+\beta+i\tau}}{(\beta+i\tau)(1+\beta+i\tau)}\right]+O(x).
\]
For the formula, approximate the odd-lattice perturbation by its integral; the derivative of \(t^{\beta-1+i\tau}\) is integrable from 1 to infinity, giving \(O(1)\) error in the cumulative sum and \(O(x)\) after integrating once. Every fixed dilation leaves an oscillation of order \(x^{1+\beta}\) in its signed area: the multiplier \(\lambda^{1+\beta+i\tau}-\lambda^2\) cannot vanish. The negative values occur even along the half-odd knots for doubling, since their logarithmic gaps tend to zero. This is not a prime counterexample; it shows exactly why parity plus convexity cannot replace a genuine prime cancellation estimate.
