# The diamond’s macroscopic weight first falls, then grows

[Euler’s two horizon limits](https://github.com/eliottcassidy2000/math/commit/d0149bf93cf6a0d639b159fea4039a3a15236dca) price the macroscopic component of the [supercritical diamond mixture](https://github.com/eliottcassidy2000/math/commit/41f17f3e67a792864a9c6831597238b39044b87a). Both can be sharpened. In particular this coefficient is **not monotone** in the available surplus:

\[
 C_Z=\frac{\log2}{25920}
 \left[1+\left(\frac9{\log2}-\frac{207}{14}\right)Z+O(Z^2)\right],
 \qquad Z\downarrow0 .
\]
The linear term is negative. At the other end
\[
 C_Z=\frac{Z^2}{1049760}
      +\frac{2I}{46080}Z+C_\infty^{(0)}+O(Z^2e^{-Z/2}),\qquad
 I=-\frac{50}{729}+\frac{208\log2-191\log3}{11664}<0 .
\]
The constant \(C_\infty^{(0)}\) has the convergent integral below. Since the function is continuous and eventually diverges, it takes a global minimum at a strictly positive finite surplus. This is a statement about the macroscopic mixture coefficient after the activation limit, not about a simultaneous limit in deficit and horizon.

## Small surplus: the radial and split terms are different

Use the original surplus pair \((u,v)\) in the triangle \(u+v\le Z\). Set \(t=(u+v)/Z\), \(a=u/(u+v)\), \(q=a(1-a)\), \(R=2(1-e^{-Z/2})\), and
\[
 F(x,y)=\frac{(x+y)^6}{(1+2x)(2+x)(1+2y)(2+y)(x+2y)(2x+y)} .
\]
Then \(C_Z=(720R^6)^{-1}\int_{u+v\le Z}F(1-e^{-u},1-e^{-v})\,du\,dv\).
Euler's leading density in \(t,a\) is proportional to \(t^5/(2+q)\). To first order \(R^{-6}=Z^{-6}(1+\tfrac32 Z+O(Z^2))\). Expanding \(F\) relative to its leading homogeneous part gives \(1+Zt\,\ell(a)+O(Z^2)\), with
\[
 \ell(a)=-\frac{11}{2}+6q+\frac{4-7q}{2(2+q)} .
\]
Indeed the numerator's sixth power contributes \(-3[a^2+(1-a)^2]\), the four boundary factors contribute \(-5/2\), and the two center factors contribute \((4-7q)/(2(2+q))\). All divide their homogeneous factors uniformly on the closed ratio interval because the two center denominators are at least the endpoint total; thus the error is integrable.

Now \(E[t]=6/7\). Direct integration gives \(A_0=\int_0^1(2+q)^{-1}da=2\log 2/3\) and \(A_2=\int_0^1(2+q)^{-2}da=1/9+4\log2/27\). Hence
\[
 E[\ell]=\frac{6-21A_0+9A_2}{A_0}
         =\frac{21}{2\log2}-19 .
\]
The sum of the radial correction and the prefactor correction is the displayed \(9/\log2-207/14<0\).

## Large surplus: keep the boundary layer rather than replacing it by the bulk

Write \(f(u,v)=F(1-e^{-u},1-e^{-v})\), \(f_\infty=64/729\), \(g(u)=f(u,\infty)-f_\infty\), and \(K(u,v)=f(u,v)-f_\infty-g(u)-g(v)\). Then \(g=O(e^{-u})\), \(K=O(e^{-u-v})\): the mixed derivative of \(F\) in its two arguments is bounded on the unit square, since near the origin \(F\) is degree four times a smooth bounded angular and radial factor. The cut integrals give
\[
 \int_{u+v\le Z} f(u,v)\,du\,dv=
 \tfrac12 f_\infty Z^2+2IZ+
 \int_0^\infty\!\!\int_0^\infty K(u,v)\,du\,dv
 -2\int_0^\infty u g(u)\,du+O((Z+1)e^{-Z}),
\]
where \(I=\int_0^\infty g(u)\,du\). Divide the bracket by \(720\cdot64\), since \(R^6=64[1+O(e^{-Z/2})]\); in particular \(C_\infty^{(0)}\) is the two convergent integrals above divided by 46080. For the linear coefficient, write
\[
 I=\int_0^1\frac{(x+1)^6/[9(2x+1)^2(x+2)^2]-64/729}{1-x}\,dx .
\]
The integrand decomposes as
\[
 -x/36-1/18+\frac{1/1944}{(2x+1)^2}+\frac{17/5832}{2x+1}
 +\frac{1/243}{(x+2)^2}-\frac{13/729}{x+2},
\]
giving the claimed log expression.

## First correction to the normalized radial and split law

For a continuous test \(\phi(t,a)\) on the closed unit square, let \(E_0\phi\) be expectation under independent Beta(2,1) radius and uniform split. Then the actual large-\(Z\) macroscopic expectation satisfies
\[
 E_Z\phi=E_0\phi+
 \frac{2I}{f_\infty Z}
 \left[\int_0^1\bigl(\phi(t,0)+\phi(t,1)\bigr)\,dt -2E_0\phi\right]
 +o(Z^{-1}).
\]
To see this, integrate with the preceding decomposition: each one-variable edge strip contributes \(IZ\) times its edge test integral by dominated convergence; the residual is \(O(1)\); and the bulk is exactly a uniform triangle before normalization. This signed boundary correction is not a nonnegative mixing component: \(I<0\) means the outer strips are depleted. For example \(E_Z t=2/3-2I/(3f_\infty Z)+o(1/Z)\), so the radius approaches its limit from above.

The correction separates the two boundary strips, their interaction, and the bulk, as in the [wired tensor overlap audit](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73); its two physical ends use the [Collatz named-endpoint register](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42), and the toral versus boundary scales can be compared to the [Paley Smith carry census](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034). These are results for the fully spaced limiting pulse model.
