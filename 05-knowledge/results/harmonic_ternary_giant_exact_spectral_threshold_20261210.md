# Exact spectral threshold of the ternary giant, including finite band caps

[Euler's cubic-seam reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796874006690789) gives the branching kernel \(c/(L\omega(3))\,(L/(st)-1)_+\) on \(1\le s,t\le B\). The [clustered graph phase theorem](https://arxiv.org/abs/0807.2040) turns the giant threshold into \(c_*=L\omega(3)/\Lambda(L,B)\), where \(\Lambda\) is the top eigenvalue of the kernel without the prefactor. This note explicitly computes it by a scalar equation when \(B\ge L\), a rank-two matrix when \(B\le\sqrt L\), and a four-variable determinant in between. These statements concern the branching operator of the arithmetic model; they do not presume independent edges in its triangle projection.

## Logarithmic coordinates

Put \(S=\log L\), \(b=\min(\log B,S)\). Vertices above \(L\) are isolated. With unitary change \(f(x)=e^{x/2}g(e^x)\), the transformed operator on \([0,b]\) is
\[
 A f(x)=2\sqrt L\int_0^{\min(b,S-x)}
   \sinh((S-x-v)/2)\,f(v)\,dv.
\]
This is a reflected Green kernel. If \(\lambda>0\) is an eigenvalue and \(z=\sqrt L/\lambda\), differentiation on the part where the integral limit moves gives
\[
 f''(x)-f(x)/4=z f(S-x).
\]
On the part with constant upper limit it gives \(f''-f/4=0\). The operator is compact and self-adjoint with a nonnegative kernel. Its top positive eigenvalue equals its operator norm, since taking the absolute value of a test function bounds the absolute quadratic form by the corresponding nonnegative quadratic form.

## Uncapped active band, \(B\ge L\)

Here \(b=S\), the reflected equation holds throughout, and \(f(S)=f'(S)=0\). These two boundary conditions and the reflected equation are also sufficient: \(f-zAf/\sqrt L\) solves the homogeneous equation and has zero terminal data. Equivalently use \(f-(z/\sqrt L)Af\).

With \(T=S/2\), decompose about the midpoint. The even part satisfies \(f_e''=(1/4+z)f_e\), and the odd part \(f_o''=(1/4-z)f_o\). The two terminal conditions give
\[
 \sqrt{1/4+z}\ \tanh\!\bigl(T\sqrt{1/4+z}\bigr)
 =
 \begin{cases}
 \sqrt{1/4-z}\ \coth\!\bigl(T\sqrt{1/4-z}\bigr),& z<1/4,\\
 1/T,&z=1/4,\\
 \sqrt{z-1/4}\ \cot\!\bigl(T\sqrt{z-1/4}\bigr),&z>1/4.
 \end{cases}
\]
The unique root \(z_*\) in \(0<z<1/4+(\pi/(2T))^2\) determines \(\Lambda(L,B)=\sqrt L/z_*\). Indeed the left side is increasing, the right side decreasing on this branch (differentiate \(x\coth x\) and \(x\cot x\)), and the difference goes from negative to positive. As this is the smallest positive root, it gives the largest positive eigenvalue. In particular \(c_*=\sqrt L\,\omega(3)z_*\). This is an exact classical-function formula for the entirely ternary regime.

As \(L\downarrow1\), \(z_*T^2\to \tau^2\), where \(\tan\tau\,\tanh\tau=1\), \(0<\tau<\pi/2\). Thus \(c_*\sim4\omega(3)\tau^2/(\log L)^2\). The identity \(\cos(2\tau)\cosh(2\tau)=-1\) agrees with [Euler's double-Volterra limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796874016287579). Numerically \(2\tau\approx1.8751040687\). For \(L=2\) the exact norm is about \(0.19486644\); elementary midpoint quadrature gives \(0.19486595\) with 700 cells.

## Small cap, \(1<B\le\sqrt L\)

The sign cutoff is inactive, so in the original \(s\) coordinates the operator is \(L u\otimes u-1\otimes1\), with \(u(s)=1/s\). If \(D=L(1-1/B)-(B-1)\) and \(E=(1-1/B)(B-1)-(\log B)^2\), the norm is
\[
 \Lambda(L,B)=\frac{D+\sqrt{D^2+4LE}}2.
\]
The trace is \(D\) and the determinant on the two-dimensional span is \(-LE\), by the \(2\times2\) Gram determinant.

## Intermediate cap, \(\sqrt L<B<L\)

Set \(a=S-b\) and \(T=S/2\). On \([0,a]\) use
\[
 f_l(x)=U\cosh(x/2)+V\sinh(x/2).
\]
On the reflection-invariant core \([a,b]\) use
\[
 f_c(x)=C\cosh(\sqrt{1/4+z}(x-T))
        +D\,\mathsf S(1/4-z,x-T),
 \qquad
 \mathsf S(w,t)=\sum_{j\ge0}\frac{w^j t^{2j+1}}{(2j+1)!}.
\]
This entire convention covers the real, zero and oscillatory odd solutions. The smallest positive zero of the following \(4\times4\) determinant gives \(\Lambda=\sqrt L/z\): take the coefficient matrix in \(U,V,C,D\) of
\[
\begin{split}
 f_c(a)-f_l(a)&=0,\qquad f_c'(a)-f_l'(a)=0,\\
 f_c(b)-2z\int_0^a\sinh((a-v)/2)\,f_l(v)\,dv&=0,\\
 f_c'(b)+z\int_0^a\cosh((a-v)/2)\,f_l(v)\,dv&=0.
\end{split}
\]
The two integrals are elementary. To see sufficiency, the continuous, continuously differentiable matched function has residual \(r=f-(z/\sqrt L)Af\) satisfying \(r''-r/4=0\) on each segment, because the differentiated kernel uses exactly the central reflected value for \(x\in[a,b]\). The last two equations impose \(r(b)=r'(b)=0\), so the residual vanishes on the core and then on the left segment. Necessity follows by the same differentiation and endpoint evaluation. Thus there are no extra determinant roots from having differentiated the Fredholm equation.
