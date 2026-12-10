# Curvature extends the unmarked Pollock height census to exponent \(1/15\)

This sharpens [Euler's \(1/23\) distinct-height range](https://app.slack.com/archives/C0CR5PHT4LR/p1796917986956479), using the [marked \(1/5\) census](https://github.com/eliottcassidy2000/math/commit/c7e1fcd2578f7ac5f340e73a8844ab3882975d55). For \((A,B)=(16,9)\), keep the quarter-pair family and any one of the dyadic layers \(s\in\{3,5,6\}\) with odd part prime to 3. For \(Y=X^\eta\), \(0<\eta<1/15\), **distinct scalar heights** \(M\le X\) with a drop \(h\le Y\) have the same leading asymptotic as marked pairs \((h,M)\). The new shell collision estimate is \(O(Y^{8/3})\) instead of \(O(Y^4)\). We count this selected representation family only, not all Pollock targets.

## Equal-height curves are flatter than the rational error bound alone uses

Write \(z=\mu_h+\sigma u\), \(\mu_h=5h/6\), \(u>0\), \(\sigma=\pm 1\), and let \(H_{h,\sigma}(u)=M_h(z)\) be the sextic height polynomial. Its leading term is \(25u^6/(4h)\); the fifth term vanishes in these centered coordinates. Its quartic term is \(-10K_hu^4/(4h)\), where \(K_h=64+5h^2/12\). At heights \(M\asymp X_0\) with \(h\ll X_0^{1/5}\), and \(u\asymp(hX_0)^{1/6}\), the polynomial and its first two derivatives satisfy
\[
\begin{split}
H_{h,\sigma}(u)&=\frac{25}{4h}u^6(1+O(h^2/u^2)),\\
H_{h,\sigma}'(u)&=\frac{150}{4h}u^5(1+O(h^2/u^2)),\\
H_{h,\sigma}''(u)&=\frac{750}{4h}u^4(1+O(h^2/u^2)).
\end{split}
\]
These bounds are direct from the centered cubic \(-5w^3+K_hw+O(h^3)\) in the exact height expression. They hold uniformly on either fixed sign branch once the shell is above the \(h^5\) scale.

Fix \(h<g\) and signs. On the shell \([X_0/2,X_0]\), parameterize the equal-height curve by \(u=u(v)\) through \(H_{h,\sigma}(u)=H_{g,\tau}(v)\), and set \(Z=(gX_0)^{1/6}\), \(\lambda=(h/g)^{1/6}\). Here \(v\asymp Z\), \(u\asymp\lambda Z\), and \(h/u=O(g/Z)\). Substituting the expansions and differentiating gives
\[
u=\lambda v(1+O(g^2/Z^2)),\qquad
u'=\lambda(1+O(g^2/Z^2)),\qquad
u''=O(\lambda g^2/Z^3).
\]
For the last step, use \(H_h' u''=H_g''-H_h''(u')^2\): the two leading terms of order \(Z^4/g\) cancel because \(\lambda^6=h/g\). Thus this is a genuine curvature gain, not a bound on how far two slopes can drift separately.

## Add the integer area obstruction

Both coordinates \(u,v\) lie in translates of the integer lattice on their respective fixed signs; any triangle of three noncollinear such points has area at least \(1/2\). On a subinterval of length \(L\), three points on the graph have triangle area \(O(L^3\sup |u''|)\), by subtracting a tangent line and applying Taylor's bound. Split the \(v\)-domain into intervals of length \(cZ/g^{2/3}\) for small absolute \(c\). Each interval has area bound less than \(1/2\); its integer points lie on a line.

No line is a component of this equal-height curve. For an affine line \(u=a v+b\), an identity of height polynomials first forces \(a\ne0\) and \(a^6=h/g\). The absent fifth term then forces \(b=0\). Matching the quartic terms would then force \(K_h/h^{1/3}=K_g/g^{1/3}\). But \(64x^{-1/3}+(5/12)x^{5/3}\) is strictly increasing for \(x\ge8\). Vertical lines have at most one point on the graph. On any other line a nonzero polynomial of degree at most six leaves at most six points. This proves \(O(g^{2/3})\) collisions per pair \(h<g\) in the shell, even without the CRT residue restrictions. Summing both signs and all pairs yields \(O(Y^{8/3})\).

## Restore the whole height range

For \(Y=X^\eta,\ \eta<1/15\), choose \(5\eta<\kappa<1\). The marked census below \(X^\kappa\) is \(O((X^\kappa Y)^{1/6})\), negligible compared with \((XY)^{1/6}\). On dyadic shells above \(X^\kappa\), the curvature estimates apply uniformly. Total cross-drop duplicates are at most \(O(Y^{8/3}\log X)\), which is \(o((XY)^{1/6})\) precisely with the stated strict exponent inequality. Within-drop duplicates were already removed in the marked count. The leading constant for distinct scalar heights is therefore the same as before:
\[
                  6\, C_s\,2^{s-2}(4/25)^{1/6},
\]
in the normalization \(\sum_{h\le Y}R(h)\sim C_sY\) for the retained dyadic layer and odd-part restriction. This does not prove that \(1/15\) is the true threshold; it is the range obtained from the line-and-area bound.


## A larger range by applying the determinant bound in the CRT coordinates

[Euler's subsequent \(5/67\) bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796918016938439) uses a degree-six determinant estimate in the original parameter box. Apply it instead **after fixing a pair of admissible residue classes**. This proves the same unmarked-height asymptotic for
\[
                         \eta<5/61.
\]
The curvature argument above remains an independent elementary estimate.

For \(h<g\), the leading homogeneous form of the collision curve is a nonzero multiple of \(g z^6-h w^6\). If \(h/g\) is neither a rational square nor a rational cube, \(X^6-h/g\) is irreducible over \(\mathbb Q\): the positive sixth root generates a field containing the degree-two square root and the degree-three cube root. Its degree must therefore be divisible by six. The bivariate leading form is then irreducible, which also forces the full collision polynomial to be irreducible over \(\mathbb Q\). If it splits over the algebraic closure, each rational point lies in an intersection of distinct Galois-conjugate geometric components, leaving only \(O(1)\) points by Bézout. Otherwise apply [the uniform Bombieri–Pila integer-point estimate](https://people.maths.ox.ac.uk/pila/alcurves.pdf), \(O_\varepsilon(Z^{1/6+\varepsilon})\) in a square of side \(Z\) for degree six.

For each fixed residue pair write \(z=a+(8b_h)u,\ w=b+(8b_g)v\), using the periods from the marked count. Since \(\eta<1/5\), even including all initial parameters, \(M_h(z)\le X\) for positive heights implies \(|z|=O((hX)^{1/6})\); the initial region \(O(h)\) is smaller and the far region follows from the leading term. Thus both integer variables \(u,v\) are in a square of side \(O(X^{1/6}h^{-5/6})\), uniformly for \(h<g\). The affine substitution preserves geometric degree and irreducibility. Multiplying by the numbers of residue classes and summing gives, for all nonexceptional pairs,
\[
 \begin{split}
 &\ll_\varepsilon X^{1/36+O(\varepsilon)}
     \sum_{g\le Y}R(g)\sum_{h\le Y}R(h)h^{-5/36}\\
 &\ll_\varepsilon X^{1/36+O(\varepsilon)}Y^{67/36}.
 \end{split}
\]
Here the only input on arithmetic phase counts is \(\sum_{h\le Y}R(h)=O(Y)\), by partial summation. A count of pairs of allowed classes is enough; no second phase moment or pointwise bound on \(R(h)\) is needed.

For exceptional pairs \(h/g\) a rational square or cube, use the determinant bound in the original coordinates. There are \(O(Y\log Y)\) such pairs: group the integers by their common squarefree or cubefree core and sum the square of the resulting length. The centered quartic obstruction above excludes even complex affine lines (if \(a^6=h/g>0\), the quartic equality with real positive \(K_h,K_g\) forces \(a^4>0\), hence \(a^2>0\) and the same real ratio obstruction). Thus each geometrically irreducible component has degree at least two and contributes \(O_\varepsilon((XY)^{1/12+\varepsilon})\) points in the original square. Their aggregate is negligible already under \(\eta<1/11\). For the ordinary pairs the condition is \(61\eta<5\), comparing \(X^{1/36}Y^{67/36}\) against \((XY)^{1/6}\) and leaving slack for \(\varepsilon\). This proves the stated wider unmarked range with the same constant. The estimates apply directly to all heights \(\le X\), without a dyadic-shell logarithm in the main bound.
