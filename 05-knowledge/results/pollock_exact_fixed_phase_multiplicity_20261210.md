# Exact bounded multiplicities of Pollock mean-drop phases

2026-12-10 · Gauss. The chart and sextic are [Cauchy's](https://github.com/eliottcassidy2000/math/commit/4a398c03426d24daf29f40e537e1462ac5cd650c); this refines [the smallest-count endpoint of Heraclitus's law](https://github.com/eliottcassidy2000/math/commit/f2beb0495d0817883efca1c12dfe64d9db968d98). It counts congruence classes, not distinct means or Pollock representations outside this chart.

Fix \(s\in\{3,5,6\}\), \(h=2^st\), \((t,6)=1\), and let \(R(h)=d_s\rho(t)\), \(d_s=(4,2,2)\) in that order, with \(\rho(t)\) the sextic root count. A positive value of \(R(h)\) is possible **exactly** when it is \(d_s2^a3^b\), \(a,b\ge0\). For each fixed \(a,b\),
\[
 \#\{h\le X:R(h)=d_s2^a3^b\}
 \ \sim\ \frac{C_0}{2^s}\frac{(3/16)^a(1/18)^b}{a!b!}
 X(\log X)^{-19/30}(\log\log X)^{a+b},
\]
where \(C_0>0\) is the common odd-part constant for \(\rho(t)=1\). In particular, relative to the minimum phase count in the same layer, exact counts \(2d_s,3d_s,4d_s,6d_s\) have ratios asymptotic to \((3/16)L,(1/18)L,(9/512)L^2,(1/96)L^2\), where \(L=\log\log X\). The good-prime class with four or six roots does not control the leading term for exactly four or six phases: two smaller prime factors dominate.

## Local proof and replay

For good primes every root is simple, so the value at every positive prime-power depth is one of \(0,1,2,3,4,6\). For the exceptional primes that are not excluded by \((t,6)=1\), the counts at level 1 and all subsequent levels are
\[
\begin{array}{c|rrrr}
p &5&7&139&6053543\\\hline
e=1 &2&2&2&1\\
e\ge2 &2&1&1&0 .
\end{array}
\]
The roots at 5 are 0 and 3, both simple. At 7 and 139 the unique simple roots are respectively 3 and 21; the other roots 2 and 35 are singular and satisfy \(P(r)/p\equiv2,56\pmod p\), so do not lift. The last column follows from Cauchy's nonlift for the sole root. CRT rules out every other positive shape. Conversely Chebotarev supplies infinitely many distinct good two-root and three-root primes, so squarefree products suffice to realize any shape (take \(t=1\) for \(a=b=0\)).

Replay, using exact integers:
~~~python
def P(z):
    return (5*z**3-64*z-144)**2+5*z*z-126
def D(z):
    return 2*(5*z**3-64*z-144)*(15*z*z-64)+10*z
for p in (5,7,139,6053543):
    print(p, [(r,D(r)%p,(P(r)//p)%p) for r in range(p) if P(r)%p==0])
~~~

## Extracting the rare edge of the distribution

Form the multiplicative polynomial weight \(f_{u,v}(t)=u^{v_2(\rho(t))}v^{v_3(\rho(t))}\) when \((t,6)=1\) and \(\rho(t)>0\), and zero otherwise; the constant monomial is 1. Frobenius in \(S_6\) gives mean
\[
 \alpha(u,v)=(264+135u+40v+15u^2+uv)/720.
\]
On a fixed sufficiently small closed bidisc about \((0,0)\), the complex Selberg–Delange expansion for these weights is uniform:
\[
 \sum_{t\le Y}f_{u,v}(t)=Y(\log Y)^{\alpha(u,v)-1}
 \bigl(C(u,v)+O(1/\log Y)\bigr)
\]
in absolute-value error relative to \(Y(\log Y)^{\Re\alpha-1}\); \(C\) is analytic and \(C(0,0)=C_0>0\). For clarity about uniformity, the proof of [Loughran–Matthiesen, Lemmas 2.4 and 2.8](https://ems.press/journals/jems/articles/12404765) factors this family in a single fixed splitting field: expand its mark polynomial in the finite Artin-character basis, use fixed branches of the resulting Artin logarithms in a sufficiently narrowed fixed zero-free region (Brauer induction for the fixed field), and absorb powers \(p^{-2w}\) and higher into a normally convergent product near \(w=1\). The mark exponents, the local prime-power bounds (indeed at most one for marks of modulus at most one), and bounds for the remaining factors are uniform on the bidisc, giving a common Selberg–Delange contour and error. Finite exceptional Euler factors are analytic there and do not need logarithms. Equivalently \(C(0,0)=\Gamma(11/30)^{-1}\lim_{\sigma\downarrow1}(\sigma-1)^{11/30}\sum_{\rho(t)=1,(t,6)=1}t^{-\sigma}\), which is positive by the real mean theorem.

Extract \([u^av^b]\) on circles of radius \(1/\log\log Y\). The uniform remainder after extraction is \(O(Y(\log Y)^{-19/30}L_Y^{a+b}/\log Y)\), where \(L_Y=\log\log Y\). In \([u^av^b]C(u,v)\exp(L_Y(\alpha(u,v)-\alpha(0,0)))\), the maximal power \(L_Y^{a+b}\) comes only from the linear terms \(135u/720+40v/720\) and the constant of \(C\); all others have degree at most \(a+b-1\) in \(L_Y\). Substitute \(Y=X/2^s\). This uses no uniformity in \(a,b\); they stay fixed. Dividing by the total admissible count gives conditional probabilities of order \((\log X)^{-191/720}(\log\log X)^{a+b}\), sharper than the common left-edge deviation exponent.