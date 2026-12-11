# Both signs of the one-sided arithmetic phase know the rightmost zero

Let P(t)=zeta(1-it)/zeta(1+it) be the phase from the crossed cusp read and let
\[
K(x)=\frac1{2\pi}\int_{\mathbb R}e^{-t^2}P(t)e^{itx}\,dt .
\]
Write B=1-sup Re(rho), where rho ranges over nontrivial zeta zeros. Then 0<=B<=1/2. Besides Euler's weighted-L2 RH criterion, there is an exact two-sign result:
\[
K(x)=O_b(e^{-b x})\quad (0\le b<B,\ x\to+\infty);
\qquad
\limsup_{x\to\infty}e^{cx}K(x)=+\infty,\quad
\liminf_{x\to\infty}e^{cx}K(x)=-\infty
\quad(c>B).
\]
In particular, a one-sided upper bound **or** a one-sided lower bound at every rate 1/2-epsilon is already equivalent to RH. The function changes sign arbitrarily far to the right unconditionally. The argument requires no isolated rightmost zero and no unproved estimates for prime sums.

## 1. The abscissa

Use the Laplace sign convention
\[
\mathcal L(z)=\int_{\mathbb R}e^{zx}K(x)\,dx
             =e^{z^2}\frac{\zeta(1+z)}{\zeta(1-z)}
\]
initially in its region of absolute convergence adjoining the imaginary axis (for Im z=t, this is the Fourier transform at -t). The quotient has a removable value at z=0. Its poles in 0<Re z<1 come from denominator zeros, with exactly their multiplicities, because at such a pole the numerator has real part >1. No pole lies on the real segment 0<=z<=1/2: for real 0<s<1, eta(s)>0 by the alternating-series test and zeta(s)=eta(s)/(1-2^(1-s))<0.

The left tail of K decays faster than all fixed exponentials, by shifting the t contour down, where the denominator zeta(1+it) has real part >1. For 0<b<B, shift up to Im t=b to get the stated upper bound (b=0 follows directly). On each closed piece of this zero-free strip, the reciprocal zeta is polynomially bounded in vertical height: on disks centered at Re s=2 at large fixed imaginary ordinate, use the analytic logarithm normalized by the absolutely convergent series there, the polynomial bound for zeta on a slightly wider zero-free strip, and Borel–Carathéodory on a smaller disk. The Gaussian absorbs those polynomial bounds. Therefore the Laplace transform agrees with the displayed meromorphic function on Re z<B, including a nonempty strip to its left even when B=0. Any better open half-plane of absolute convergence would cross a pole (by the definition of the supremum), which proves the exact abscissa B of the positive-tail integral.

## 2. Turn a would-be one-sided estimate into a forbidden real singularity

Suppose K(x)<=C e^{-cx} eventually for some c>B. Then f(x)=C e^{-cx}-K(x) is nonnegative on a positive half-line. Its positive-tail transform has the same abscissa B: it converges absolutely below B, and any better open region would carry the same poles as K because the added exponential is analytic on Re z<c. Yet its transform continues holomorphically across the real point B, since the original transform does and the other contributions (negative tail, bounded intervals, added exponential) are holomorphic there.

This contradicts the real-axis singularity principle for nonnegative tails. Here is a direct proof. Expand the transform at a real center just left of B, in a disk that extends a little to the right of B and remains in its region of holomorphy there. Its derivatives are the integrals of x^n e^{zx} f(x), all nonnegative; the tail starts at nonnegative x. At a real argument larger than B within that disk, monotone convergence of the Taylor terms gives absolute convergence of the integral there. This contradicts the definition of the abscissa. The same argument for -K proves the lower-sign assertion.

## 3. If a pole lies exactly on the barrier

If z0=B+i tau is a pole of order m with leading Laurent coefficient A, then
\[
\limsup_{x\to\infty}\frac{e^{Bx}K(x)}{x^{m-1}}\ge |A|/(m-1)!,
\qquad
\liminf_{x\to\infty}\frac{e^{Bx}K(x)}{x^{m-1}}\le-|A|/(m-1)! .
\]
Indeed if K is eventually bounded above by c x^(m-1)e^(-Bx), the nonnegative difference has transform whose modulus at B-delta+i tau is at most its real value at B-delta. After multiplying by delta^m the complex value tends in modulus to |A|, while the real value tends to c (m-1)! (the original real transform is regular at B). The argument for -K is identical. This remains valid in the presence of other poles at the same real part and does not require a residue expansion.

This is distinct from proving the decay. It identifies what an eventual one-directional estimate would settle, and why averaging the ordinary, phase-blind covariance cannot supply that estimate.
