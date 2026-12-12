# A factorial formula for the positive odd-order twin determinant coefficients

2026-12-12. [Parmenides's midpoint-grid calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797054024455129) gives positivity of the odd inverse-size coefficients of the carousel twin interpolation's spectral log loss. The Laurent read can be evaluated in closed form. For odd \(k\ge1\) and \(1\le j\le k\), the coefficient of \(t^{2k}p^j/n^{2k-1}\) in endpoint-minus-interpolation log loss is
\[
\boxed{\frac{2^{2(k-j)}(2k-j-1)!\,(2k)!\,(k-j)!}
 {((2k-2j)!)^2\,k!\,(j!)^2}} .
\]
Here \(p=s(1-s)\), \(n=2m\) with odd \(m>k\), and “coefficient” refers to the finite trace at a fixed bias degree, with the even inverse-size powers separated. The table begins with 2 at \(k=1\); at \(k=3\) it gives \(160,180,20/3\), in agreement with the earlier cubic-transfer result. No assertion is made about signs in the even inverse-size series.

Put \(\ell=k-j\). The relevant trigonometric function in the Newton coefficient of the split pair is
\[
\frac{\cos^{2k}\theta}{\sin^{2\ell}\theta}
=\sum_{a=0}^k(-1)^a\binom{k}{a}\sin^{2(a-\ell)}\theta .
\]
The negative powers have sums on the \(m\)-point midpoint grid that are even polynomials in \(m\), by the cotangent summation identity. The part with \(a\ge\ell\) is a trigonometric polynomial and sums to \(m\) times its mean exactly for \(m>k\). Its signed mean is \((-1)^\ell C_{k,j}\), with
\[
C_{k,j}=\binom{k}{\ell}\sum_{b=0}^{j}
 \frac{(-j)_b(1/2)_b}{(\ell+1)_b\,b!}
=\binom{k}{\ell}\frac{(\ell+1/2)_j}{(\ell+1)_j}
=\frac{(2k)!\,\ell!}{(2\ell)!\,k!\,j!\,4^j}.
\]
For the middle identity, average \((1-X)^j\) against the beta density of parameters \(1/2,\ell+1/2\), and expand or integrate directly. Thus no unevaluated constant term is needed. The split-pair Newton coefficient is \((-1)^j[2k/(2k-j)]\binom{2k-j}{j}\). Subtracting from the endpoint contributes another minus sign, so the sign of the resulting mean is \((-1)^{j+\ell+1}=+1\) for odd \(k\). Multiplying by \(1/k\) in the log series and converting \(m^{-(2k-1)}\) to \(2^{2k-1}/n^{2k-1}\) gives the factorial formula.

This is part of the existing twin interpolation session: the adjacent alignment fixes the sheet read, and separating the odd finite-grid mean from the negative-power sums keeps continuum and discrete corrections apart. It is spectral, not an exact finite Hamilton response.
