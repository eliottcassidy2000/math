# Fueter–Pólya through the boundary of one polynomial pencil

**Scope.** Take the two announced negatives in Alpöge's [statement archive](https://alpo.ge/statements_only.tar.gz) as inputs to the reconstruction, not as claims independently proved here. The results below are a boundary identity, an unconditional local obstruction and its exact density for the announced injection family, and a direct sharp lattice-count exponent for a trefoil-cusp family. The historical global reductions are [Bresciani, §4](https://arxiv.org/pdf/2101.01090) for the rational bijection and [Rawson, §§1–3](https://arxiv.org/pdf/2403.09440) for integer surjectivity. These papers are conditional in their global conclusions.

## 1. The two directions out of a polynomial pencil

Let \(t=P(x,y)\). Resolve the map from \(\mathbf P^2\) to \(\mathbf P^1_t\) by blowing up at infinity, and take a smooth compactification \(f:S\to\mathbf P^1\) with SNC boundary \(B=S\setminus\mathbf A^2\). Write the polar fiber \(f^*\infty=\sum_i m_i E_i\). Write \(D_j\) for the horizontal components of \(B\), and let \(r\) be the total number of geometric punctures of a general fiber (over all components if it is disconnected).

Over the algebraic closure the intersection identity is
\[
 r=\sum_j \deg(f|_{D_j})
   =\sum_{i,j}m_i(E_i\cdot D_j).
\]
Indeed, restrict the divisor \(f^*\infty\) to each horizontal curve. At a crossing \(E_i\cap D_j\), coordinates are \(z=0\) for \(E_i\), \(w=0\) for \(D_j\), and \(1/t=u z^{m_i}\) with \(u\) a unit. Thus a puncture multisection has base ramification index \(m_i\) there, not just one because the crossing is transverse. This is the honest analogy with modular cusp width. Blowing up the crossing merely reroutes the horizontal curve to a new vertical component of the same multiplicity; blowing up a vertical-vertical crossing inserts the sum of the two weights. The weighted total is unchanged.

An affine local section over a good DVR sees the **other** direction:
\[
 -v(t)=\sum_i m_i b_i,\qquad b_i=v(z_i(P))>0
\]
on the contacted polar branches, with missing contacts set to zero. In nonsplit charts this equation may be read after an unramified splitting extension. It extends the repo's [primitive-contact lattice](../absolute_reconstruction_20261209/PRIMITIVE_CONTACT.md): the same vector \(b\) gives a primitive line for truncated counting, but the target valuation needs the **unnormalized** vector paired against the polar multiplicities. The [Mazur cusp widths](../mazur_allowed_orders_cusp_widths_and_two_descents_20261209.md) give the horizontal normalization of the analogy, and the [105 cusp cube](../cusp105_cube_moore57_eight_sheet_20261130/README.md) is a reminder to retain which end carries a mark, rather than just its width.

For a geometrically integral smooth generic fiber \(C\), the open-fiber degree is \(2g(C)-2+r\), but the complete fiber uses \(2g(C)-2\). These are different tests. Removing at least three ends makes a rational curve log hyperbolic without changing its genus or its infinitely many rational points if it already has a rational point. Conversely, actual integral points in a fixed affine fiber are governed by Siegel, which is not a bound uniform in \(t\).

## 2. Exact criterion at good primes: a denominator of order one

Outside finitely many primes, the following are equivalent:
* \(P(\mathbf Q_p^2)\) contains at least one target of valuation \(-1\);
* Frobenius fixes at least one geometric multiplicity-one component of \(f^*\infty\).

For necessity, extend the affine point to the smooth proper good model. The contact equation forces exactly one geometric branch, of multiplicity one and contact one. Its uniqueness makes it Frobenius-fixed. For sufficiency, spread out the finitely many geometric components and all incidence loci. At sufficiently large good \(p\) a fixed component has a smooth \(\mathbf F_p\)-point off every other boundary component, by the point bound for smooth curves over finite fields (the genus and number of removed points are uniformly bounded here). Near that point \(1/t\) is a relative parameter. Smooth lifting over \(\mathbf Z_p\) realizes every prescribed \(1/t\in p\mathbf Z_p\setminus\{0\}\), and the lift's generic point is affine. In particular the absence of a fixed width-one component excludes **every** rational target with \(v_p(t)=-1\). Chebotarev gives the density as the derangement proportion on the width-one components. A single transitive orbit of size greater than one always has a derangement (by the orbit-counting lemma), but several orbits require the joint permutation action.

**Squarefree top part.** Let \(H=P_d\) be the degree-\(d\) binary leading form, squarefree over \(\overline{\mathbf Q}\), and \(d\ge2\). Good here means in particular good reduction of \(H=0\) on \(\mathbf P^1\).
* If it has no \(\mathbf F_p\)-root, then for every nonintegral affine pair, with \(a=\max(-v_p(x),-v_p(y))>0\), \(v_p(P(x,y))=-ad\). Scale the two coordinates by \(p^a\) and reduce \(p^{ad}P\).
* If it has a simple root, then \(P(\mathbf Q_p^2)=\mathbf Q_p\). In a chart of this root put \(x=p^{-a}\), \(y=p^{-a}u\), or interchange coordinates. For any target \(t\) choose \(a\) with \(ad+v_p(t)>0\) (take any positive \(a\) for \(t=0\)). The equation \(p^{ad}P(p^{-a},p^{-a}u)=p^{ad}t\) lifts the simple root by Hensel.
* Geometrically each leading root starts a chain. Near it write the map as \(U/z^d\), where \(z=0\) is the line at infinity and \(U\) is a regular parameter by simplicity. Repeated substitution \(U=zU_1\) in the base-point chart gives weights \(d,d-1,\ldots,1,0\), with the last component horizontal. The set of weight-one components is precisely the Galois set \(H=0\). Every general fiber has \(d\) geometric ends.

Do not replace the fixed-point condition by “a rational cusp exists.” For \(H=(X^2-2Y^2)(X^2-3Y^2)(X^2-6Y^2)\), no cusp is rational, but at every \(p\nmid 6\) at least one of \(2,3,6\) is a square. There is always a local cusp at these primes. This example passes the good-prime test and makes no claim of global surjectivity.

## 3. The exact good-prime obstruction for \(x^n+3y^n\)

For every odd \(n>1\), regardless of the threshold for injectivity,
\[
 v_3(x^n+3y^n)=\min\{n v_3(x),1+n v_3(y)\}
\]
for a nonzero pair, using the infinite valuation convention for zero coordinates. The terms cannot have equal valuation. Hence \(1/3\) is missed. At \(7\), for \(n=3\), the good reduction cusp equation \(u^3=-3\) has no root, so \(1/7\) is missed too. The pencil \(x^3+y^3\) has the same complex geometry up to rescaling, but its rational cusp makes its good \(p\)-adic image full. Complex genus or the number of ends misses that arithmetic distinction.

The exact density of good primes missing denominators of order one is
\[
 1-\frac1{\varphi(n)}\sum_{a\in(\mathbf Z/n)^\times}
             \frac1{\gcd(a-1,n)}.
\]
In fact let \(K=\mathbf Q(\zeta_n)\) and \(\alpha\) be the real \(n\)-th root of \(-3\). The Galois group over \(K\) is a subgroup of \(\mu_n\); if it had order \(d<n\), then \(\alpha^d\) would be in \(K\) and \(-3\) would be a \(q\)-th power there for some prime \(q\mid n/d\). This would put the real \(q\)-th root of \(-3\) in \(K\) as all the \(q\)-th roots of unity are already there. Its field is real, irreducible by Eisenstein, and not normal because \(q\) is odd; it cannot be a subfield of the abelian field \(K\). Thus the full group acts by \(j\mapsto aj+b\) on the \(n\) roots, with every affine pair present. A fixed point exists precisely when \(\gcd(a-1,n)\mid b\). The fixed-point proportion factors over prime powers by CRT. For \(n\) an odd prime the missing proportion is \(1/n\). This is an unconditional explanation of why the announced injection family does not come close to a bijection in this local sense; it does not assert injectivity at any new exponent.

## 4. Real thinness at an actual trefoil cusp

For coprime \(a,b\ge2\) and \(r\ge1\), put
\[
 Q_{a,b,r}(x,y)=(y^a-x^b)^2+x^{2r}.
\]
The curve \(y^a=x^b\) is the cusp model, including the repo's ordinary-\((2,3)\) geometry from the [two-cusp study](../planar_jc48_sep08_two_cusps.md). Here it is the narrow low-value tube of a scalar polynomial, not an assertion about a Keller map.

The number of pairs with \(Q_{a,b,r}(x,y)\le X\) is
\[
 O\!\left(X^{1/(2r)}+X^{1/(2a)+1/(2b)}\right).
\]
We have \(|x|\le X^{1/(2r)}\) and \(|y^a-x^b|\le\sqrt X\). In the inner region \(|x|^b\le2\sqrt X\), count a box with \(|y|^a\le3\sqrt X\). In the outer region each viable real \(a\)-th root branch gives an interval in \(y\) of length \(O(\sqrt X\,|x|^{-\theta})\), where \(\theta=b(a-1)/a>1\). The number of integer \(y\)'s is bounded by a constant plus this length. Sum the constants up to the cap on \(x\); sum the lengths from \(|x|\asymp X^{1/(2b)}\) using the convergent power tail.

For the trefoil \((a,b,r)=(2,3,2)\) the exponent \(5/12\) is sharp, even for **distinct values up to** \(X^{o(1)}\). The inner rectangle with sufficiently small fixed constants, \(|x|\le cX^{1/6}\) and \(|y|\le cX^{1/4}\), supplies \(\gg X^{5/12}\) pairs. At a fixed value \(m>0\) they give representations \(m=u^2+v^2\) with \(u=y^2-x^3\), \(v=x^2\); each signed representation has at most four source pairs. The classical sum-of-two-squares formula gives \(r_2(m)\le4\tau(m)\ll_\epsilon m^\epsilon\). This gives between \(\gg_\epsilon X^{5/12-\epsilon}\) and \(O(X^{5/12})\) distinct values. No uniform lattice equidistribution in a shrinking cusp is used. The earlier [universal carrier note](../planar_jc48_sep07_universal_genus.md) supplies a nearby but different phenomenon: the weighted exceptional cusp there forces genus; the tube here forces sparsity.

**Leading-form cross-check.** If \(P\) is bounded below on \(\mathbf Z^2\), its leading form is nonnegative on rational rays, hence on real rays. For squarefree \(H\) this means strictly positive off the origin. Degree \(d>2\) then yields at most \(O(X^{2/d})\) lattice points below \(X\). In degree two complete the square over \(\mathbf Q\); the nondegenerate positive quadratic form is a multiple of a norm from an imaginary quadratic field. At an inert prime avoiding denominators and scalar factors, every nonzero norm has even valuation. Infinitely many positive integers have valuation exactly one after subtracting the rational completed-square constant (choose a class modulo \(p^2\)); they are omitted. This isolates repeated real directions as the part not settled by this simple archimedean method. The classical Cantor pairing has precisely a repeated leading direction, but its crucial linear offset varies over \(0\le y\le x+y\) in the quadrant. On the full lattice the offset is unbounded in both directions at fixed \(x+y\), so the same map cannot have nonnegative range.

## 5. The remaining global dependency

Fix a center \(c\) and use the same cyclic pullbacks \(S_n:\ P(x,y)=c+u^n\) on both sides. On the rational side, assume a bijection and suppose the rational points of \(S_n\) are non-dense for two coprime exponents \(m,n>1\). Each non-density assertion forces a rational section over \(u\): the closed support has finitely many curves, and the projections of all higher-degree curves form a thin subset by Hilbert irreducibility, so at least one curve has degree one. The two sections pulled to \(t=c+s^{mn}\) agree at rational \(s\) by injectivity, hence as rational maps. Their coordinates descend to \(\mathbf Q(t)\), because the intermediate field degrees over \(\mathbf Q(t)\) are \(m,n\), so their intersection has degree one. That section contradicts injectivity and the density of \(\mathbf A^2(\mathbf Q)\). This is the two-section specialization of Bresciani's argument. His unconditional genus-zero and genus-one exclusions are separate: for genus one a boundary divisor \(D\) of degree \(r>0\) gives the explicit torsor map \(Q\mapsto[rQ-D]\); injectivity bounds the size of each completed rational fiber by \(r+1\), forcing these images into bounded torsion, a contradiction to density.

On the integral side, [Rawson's theorem](https://arxiv.org/pdf/2403.09440) needs integral non-density for one odd power pullback at center zero. Its proof uses Siegel, further odd cyclic covers of finitely many supporting curves, and the even-degree sign constraint on the residual polynomial parametrizations. Riemann–Hurwitz kills the low-genus alternatives on a supporting rational curve whenever the restricted function has at least three distinct zeros and poles; a one-zero/one-pole map survives that step. For a surviving parametrization \(t=\lambda s^e\), integrality on infinitely many \(s\) forces polynomial coordinate functions (a resultant bounds the denominators at the admissible bounded-denominator inputs), and nonnegativity on the full lattice forces \(e\) even. This is the point at which a quadrant would invalidate the argument.

A concrete reconstruction target is therefore a comparison estimate on these cyclic pullbacks that respects the marked boundary on both sides: two suitable rational non-density certificates in the high-genus case, and one odd integral non-density certificate or the low-complexity classification in the integer case. The contact equation and weighted Euler/degree data identify which boundary charts participate. They do not by themselves provide a global section bound or reconstruct Alpöge's proof.
