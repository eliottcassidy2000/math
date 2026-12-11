# Erdős #44: cubic two-rail Bose charts give the exact prefix 0, d, 3p^a d

December 11, 2026. Extend [Euler's two-rail family of ratio \(2p^a\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796949129533589) from a rational parameter to a geometrically integral quadratic curve. For every prime \(p\ge5\), \(P=p^a\) with \(a\ge1\), and \(d\ge1\), there are near-optimal Bose–Chowla sets \(B_q\subset[0,q^2-2]\), with \(q=p^k\to\infty\), whose ordinary prefix through \(q^\rho\), for any fixed \(0<\rho<1/2\), is exactly \(\{0,d,3Pd\}\). In particular \(\{0,1,15\}\) has arbitrarily large near-optimal Sidon extensions. This does not assert unrestricted Erdős #44.

## The two rails and their quadratic curve

Over \(\mathbb F_p\) put \(y=1+t^P(x-1)\) and impose
\[
 y^3-1=t(x^3-1).
\]
Remove the apparent solution \(x=y=1\) and the open-set denominator \(t\). In \(v=x-1\), the remaining equation is
\[
 (t^{3P-1}-1)v^2+3(t^{2P-1}-1)v+3(t^{P-1}-1)=0.
\]
The two rails imply \(y^{3P}-1=t^P(x^{3P}-1)\) automatically, and the curve has the involution \((t,x,y)\mapsto(t^{-1},y,x)\).

The discriminant, after multiplying by \(t^2\) and dividing by \(-3\), is
\[
 D=u^4-4tu^3+6tu^2-4tu+t^2,\qquad u=t^P.
\]
If \(D=D'=0\), with derivative in \(t\), then \(t=2u^3-3u^2+2u\). Substituting leaves \(u^4-(2u^3-3u^2+2u)^2=-4u^2(u-1)^2(u^2-u+1)\). Thus at most four roots are repeated, since each \(u\) gives at most one \(t\) over the algebraic closure, and \(D''=2\) makes them all exactly double. Its degree is \(4P>8\), so there is a simple root. The quadratic is geometrically irreducible.

It also has a place where \(x\) has a simple zero and \(y\) is a unit. At \(x=0\), choose \(w=1-t\) a nontrivial \((3P-1)\)-st root of unity, \(t\ne0,1\). Then \(y=w^P\) is a unit, and the partial derivative in \(t\) of \(y^3-1-t(x^3-1)\) is \(1-x^3=1\). As both removed factors are units here, \(x\) is a uniformizer. The involution supplies the opposite place for \(y\).

## The primitive sieve on the twisted curve

Twist the smooth projective normalization by the involution for \(q\)-Frobenius, so that on its \(\mathbb F_q\)-points the original coordinates satisfy
\(t^q=t^{-1}\), \(x^q=y\). Over the algebraic closure this is the same curve. Remove the finitely many poles and exceptional points; the count remains \(q+O_{p,P}(\sqrt q)\). The map to \(\operatorname{Res}_{\mathbb F_{q^2}/\mathbb F_q}\mathbb G_m\) has split coordinates \(x,y\). In these coordinates the Lang covering is \((U,V)\mapsto(V^q/U,U^q/V)\), hence its character sheaves on the curve are Kummer for \(xy^q\), up to inversion of the character. At the simple \(x\)-zero with \(y\) a unit this function has valuation one, so every nontrivial character is geometrically nontrivial. It is tame and its ramification support has bounded size, independent of \(q\). The [Weil bound for curve character sums](https://www.numdam.org/item/PMIHES_1980__52__137_0/) thus gives \(O_{p,P}(\sqrt q)\) uniformly for nontrivial characters (trace formula and the bounded tame Euler characteristic).

For \(N=q^2-1\) and \(M=N/\gcd(N,d)\), order inclusion–exclusion now gives
\[
 q\,\varphi(M)/N+O_{p,P}(2^{\omega(M)}\sqrt q)=q^{1-o(1)}
\]
points where \(x\) has exact order \(M\); choose \(h\) primitive with \(h^d=x\). The line \(\bar X-1=t^P(X-1)\) is affine over \(\mathbb F_q\) and not through zero on the chosen open set. It contains \(1,x,x^{3P}\). The [Bose–Chowla argument](https://arxiv.org/abs/2104.12711) gives \(q\) ordinary Sidon marks.

## There are no other identically legal powers, including off-grid

In the function field of the original curve suppose
\[
 (y^n-1)/(x^n-1)=t^{p^A}
\]
for \(n=p^v h\ge1\) with \(p\nmid h\) and \(A\ge a\). The \(t=0\) branches are unramified in \(t\): the limiting residual polynomial is \(-(x^2+x+1)\), with two simple roots. Thus \(v\le A\), since a \(p^v\)-th power cannot have \(t\)-valuation \(p^A\) otherwise. If \(v<A\), take the \(p^v\)-th root and differentiate. As \(dy=t^P\,dx\), and \(dx\ne0\) by the simple zero, one gets
\[
 (y/x)^{h-1}=t^{p^{A-v}-P}.
\]
The simple \(x\)-zero away from \(t=0,\infty\) forces \(h=1\), hence \(v=A-a\).

If \(v=A\), the relation is \(y^h-1=t(x^h-1)\). At a \(t=0\) branch, \(x(0)\) is a nontrivial cube root of unity, and \(y-1=t^P(x-1)\) has order \(P\). Thus \(x^h-1\) has order \(P-1>0\), forcing \(3\mid h\). Write \(h=3j\), \(X=x^3\), \(Y=y^3\). As \(Y-1=t(X-1)\) and \(X-1\) has order \(P-1\), the first nonzero binomial term with exponent \(i\ge2\) in
\[
 Y^j-1-t(X^j-1)=\sum_{i\ge2}\binom ji(t^i-t)(X-1)^i
\]
has strictly smallest \(t\)-valuation whenever \(j>1\). This is impossible, so \(h=3\). Therefore the only positive identities are \(n=p^{A-a}\) and \(n=3p^A\).

For an arbitrary scale \(d=p^u d_0\) with \(p\nmid d_0\), take the \(p^u\)-th root of the parameter and the two rational-function coordinates on finite-field points; the equations have coefficients in \(\mathbb F_p\). Rename them \(t,x,y\); now \(h^{d_0}=x\), \((h^q)^{d_0}=y\), and the direction is \(t^{p^{a+u}}\). On the fixed cover \(U^{d_0}=x,\ V^{d_0}=y\), the radicals are independent: the separate simple-zero places make their classes independent modulo \(d_0\)-th powers (and give full inertia separately). Thus the geometric cover is connected and has the independent automorphisms \(U\mapsto\zeta U,\ V\mapsto\eta V\). The identity \(V^e-1=t^{p^{a+u}}(U^e-1)\) forces \(d_0\mid e\) by those automorphisms. For \(e=d_0n\) the preceding classification with \(A=a+u\) gives exactly \(e=d,3Pd\). For every other \(e\le q^\rho\), the test has a nonzero divisor of zeros of degree \(O_{p,P,d}(e+1)\) on the fixed geometric cover. Therefore it spoils at most \(O_{p,P,d}(q^{2\rho})\) curve points in total, smaller than the primitive pool. This establishes the claimed ordinary prefix without a coprimality restriction on the dilation.
