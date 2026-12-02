# Planar Jacobian: a generic source line cannot have exactly two collision pairs

**Theorem.** A nonautomorphic complex planar polynomial map with nonzero constant Jacobian has at least three distinct unordered collision pairs on a generic affine source line.

This builds on the [one-pair exclusion and the generic-direction inertia lemma](../planar_jacobian_generic_line_two_pairs_20261202/README.md), and the [moving-line area identity](../planar_jacobian_moving_line_gap_factors_20261202/README.md). “Pair” always means two distinct source points on the line having the same image; the theorem is not about the degree of a generic target fibre. It leaves the planar conjecture open.

## 1. A norm and a growth bound for any number of pairs

Write the line as y=sx+b, set k=C(s), and work on the normalized collision cover over the b-line. The two endpoints are p and q, their signed gap is δ=q_x−p_x, the horizontal midpoint is m, and g=1/δ² lies on the unordered cover. Let n be the number of generic unordered pairs (counting all sheets, whether or not g distinguishes them).

At a finite b-place the gap cannot vanish. This follows from the divided-difference argument: finite endpoints on the diagonal violate the nonzero Jacobian, and if the endpoints diverge with separation tending to zero the surviving top term of one horizontal divided difference is nonzero. Thus g is integral at all finite b-places. The generic source degree valuation has ramification index e=1 or 2. The prior inertia lemma gives exactly one finite-intercept escape place if e=2 and none if e=1. At that escape δ has pole order one on the ordered cover, the exchange is the local quadratic inertia involution, and the unordered valuation of g is +1. Indeed the invariant value group has index two (all invariant valuations are even, and δ² has order −2); the residue field of the unordered place is k because s has residue u=y/x in C(u). Consequently the product u_n of the n values of g is c(s) when e=1 and c(s)(b−β(s)) when e=2, for c≠0. The multiplicity in the norm is the residue degree times the valuation upstairs, not the ramification index over b.

**New bound at b=∞.** At every place above infinity each horizontal endpoint grows at most as fast as b. Otherwise one endpoint has a pole strictly larger than that of b. Choose a component polynomial of F whose leading homogeneous part does not vanish at the generic direction (1,s). Its evaluation at that endpoint has pole order exactly its degree times the horizontal pole order. The other endpoint cannot grow only as fast as b, since every monomial of its evaluation would have smaller pole order. Both endpoints would then have the same generic direction s. The inertia lemma makes them the unique quadratic partners; both means are integral in the completed degree field, so their intercept is integral as well. This contradicts b=∞. In particular δ=O(b) in the valuation sense, on every sheet. For the elementary symmetric function E_j of the n inverse-square gaps this gives
\[
 E_j\in k[b], \qquad \deg_b E_j\le 2(n-j)+(e-1).
\]
Indeed E_j is the product u_n times a sum of products of n−j squared gaps; valuations can be compared in a common splitting field.

We also use that no individual squared gap is independent of b, even after algebraic extension of k. Write f=δ². Closedness of δ db+δm ds gives f_s=m f_b+2f m_b. If f_b=0, m=A(s)b+B(s) with algebraic coefficients over k (the constants of the b-derivation are algebraic over k). At b=∞ the endpoints have the same nonzero leading vector (A,1+sA). If the direction varies with s it is transcendental over C, contrary to the opposite leading terms required by the inertia lemma. Thus the direction is constant. Make it vertical by a linear source change: the new horizontal gap is the old gap times a nonzero function of slope, the intercept changes affinely for fixed slope, and the new midpoint has zero coefficient of b. The moving-line equation then forces the new squared gap to be constant in both variables. A constant signed gap is impossible by iteration in a generic finite target fibre, as in the one-pair note. These arguments apply to the geometric sheets over an algebraic closure of k, by working on a finite separable extension in s whenever needed.

## 2. With two pairs, exactness removes the middle trace degrees

Suppose n=2 and write g²−Tg+u=0, where u=u₂. This polynomial is irreducible even over the algebraic closure of k with b still a variable: a split gives two polynomial roots in b since both are integral, and their product has degree at most one, forcing a b-independent root. Thus g separates the unordered pairs and generates their field over k(b); the actual midpoint is in that field. The ordered field adds r=1/δ, with r²=g. Section 1 bounds D=deg_b T by 2 for e=1 and by 3 for e=2. A zero trace is included with constant traces.

On the fixed pencil over algebraically closed coefficients, both signed gap differentials δ_i db are exact by the area identity. Their sum and difference are exact on a splitting field, and normalized field trace preserves exactness on either resulting square-root field. Since
\[
 (\delta_1\pm\delta_2)^2=(T\pm2\sqrt u)/u,
\]
when u=c this tests the square roots of T±2√c. When u=c(b−β), base change b=β+t² changes the tests, up to nonzero constants, to the exactness of
\[
 \sqrt{T(\beta+t^2)\pm 2\sqrt c\,t}\,dt.
\]
For e=1 and D=0 the two roots are b-independent. For e=1 and D=2 both quadratics would have to be squares: the residue at infinity of the square root of a quadratic is nonzero unless its discriminant vanishes. Two distinct constant shifts of the same quadratic cannot both have zero discriminant. For e=2 and D=1, putting T=a(b−β)+d gives the same square test and requires ad=c. But then the inverse-gap polynomial splits with roots d and a(b−β). For e=2 and D=2 the square-root expansion at t=∞ begins with a nonzero multiple of t², and its t⁻¹ coefficient coming from the nonzero linear term is nonzero; this again contradicts exactness. Only (e,D)=(1,1),(2,0),(2,3) remain.

## 3. The two low-degree rational cases

In the first two remaining cases b is a Laurent polynomial in r with coefficients in k. The ordered field is k(r), and the unordered field is k(r²); these follow by solving the equation for b and using the nonsquare of r² as a variable on the unordered parametrization. Exchange sends r to −r. Closure of the area form in (s,r) is equivalent to b_s=r m_r−m. The even rational solution in r is unique because the homogeneous solution is odd. With x=m−1/(2r), y=sx+b, the first-endpoint Jacobian in (s,r) is
\[
 J=m_s b_r-rm_r^2+\frac1{4r^3}.
\]
For every ordinary slope and r≠0 the parametrization supplies actual finite pairs by polynomial identity. The parameter is locally recovered from the endpoints by slope and signed gap; hence a zero of J would contradict first-endpoint étaleness. A Laurent polynomial nonzero on C× must be a monomial.

* **e=2, D=0.** Write b=β+U r²+V r⁴, V≠0. Then m=−β'+U'r²+(V'/3)r⁴. At r=∞ the leading direction is (V'/3,V+sV'/3), shared with the same leading terms by both endpoints. It is fixed by the inertia lemma. Align it vertically, so V'=0; degree and norm conditions in b are invariant in the new affine chart. Now
\[
 J=\frac1{4r^3}+r[(-\beta''+U''r^2)(2U+4Vr^2)-4U'^2r^2].
\]
The r⁵ coefficient gives U''=0. If U is not identically zero, the r coefficient gives β''=0 and then the r³ coefficient gives U'=0. If U≡0, the r³ coefficient gives β''=0 directly. Thus m=B constant, β=β₀−Bs. Substitution gives (x−B)^4(q_y+y−2β₀)=U(x−B)^2/2+V/8, excluding every collision with x=B after closure.
* **e=1, D=1.** Write b=W+U r²+V r⁻², U,V≠0. Then m=−W'+U'r²−V'r⁻²/3. The common leading direction at r=∞ again lets us align vertically, giving U'=0 in the new chart. Now
\[
 J=-2UW''r-\tfrac23 UV''r^{-1}+(2VW''+\tfrac14)r^{-3}
       +(\tfrac23 VV''-\tfrac49 V'^2)r^{-5}.
\]
If W''=0, the r⁻³ coefficient is nonzero, so V''=V'=0. The midpoint is constant B and multiplying the endpoint sum by (x−B)² again gives a nonzero constant term U/2, excluding x=B. If W''≠0 the r term forces V''=V'=0 and W''=−1/(8V). Put a=1/(8V), m=as+B₀, W=−as²/2−B₀s+W₀. Then y=W₀+(x−B₀)²/(2a)+U r², so the polynomial identity (q_x−x)²[y−W₀−(x−B₀)²/(2a)]=U excludes a collision with first endpoint on the coordinate parabola.

In each case there is one ordered collision component because both field steps are irreducible. Every full off-diagonal component dominates line space by the finite-line-fibre argument. Thus the identities extend to all collisions. The line, or the parabola after applying a triangular source automorphism, contradicts [Gwoździewicz's one-line theorem](https://arxiv.org/abs/alg-geom/9305008) for a counterexample.

## 4. The last cubic case reduces to one rational parameter

Now e=2 and D=3. Let H(t)=T(β+t²)+2√c t, a sextic. Factor H=R G² with R squarefree, absorbing constants as needed. The polynomial H is not a square: a square of a cubic with vanishing t⁵ and t³ coefficients must have the cubic's quadratic and constant coefficients zero, and then cannot have a nonzero t term. If ρ=deg R, exactness of G√R dt forces deg G≥ρ−1. Here is a short proof. The odd part of a primitive under √R↦−√R is a(t)√R. Its derivative equation is a'+aR'/(2R)=G. There can be no pole of a (at roots of R the pole's leading coefficient is proportional to −h+1/2 for integer h>0); at a root of R the equation then forces a=0 there. Hence a=R B and the right side is RB'+(3/2)R'B, whose degree is ρ−1+deg B. Since (6−ρ)/2=deg G, and ρ is positive even, we must have ρ=2.

The inverse-gap discriminant after b=β+t² is H(t)H(−t). Its square factor G(t)²G(−t)² descends as a square in b because G(t)G(−t) is even. The remaining R(t)R(−t) is quadratic in b; it is nonsquare by geometric irreducibility. So the unordered fixed-pencil curve is rational over algebraically closed coefficients, being the square-root cover of a quadratic with distinct roots.

Over b=∞ there are two distinct unramified points, since the inverse-gap discriminant has square leading term and even degree six. The large g has pole order three, and the small g, by the norm, has zero order two. There is just one finite zero of g, simple, at the inertia place over b=β. Choose a rational parameter v on this unordered curve taking values ∞,1,0 at these three points respectively. All choices, including any required square roots, can be made over a finite algebraic extension of k and used locally in s at an ordinary complex slope. The divisors of b and g give
\[
 b=\beta+U v+V v/(v-1),\qquad g=\lambda^2 v(v-1)^2,\quad U V\lambda\ne0.
\]
In particular the ordered curve is v=z², r=\lambda z(z²−1), with exchange z→−z. The fixed-pencil form db/r has residue (U−3V/8)/λ at z=1. Exactness gives V=8U/3. In what follows w=z², and
\[
 K=w+\tfrac83 w/(w-1),\qquad b=\beta+UK,\qquad r=\lambda z(w-1).
\]

## 5. The cubic fails the joint differential and étale tests

For variable s, let ν=λ'/λ. Closure of the moving form is
\[
 r m_z-r_z m=r_z b_s-r_s b_z. \tag{1}
\]
The midpoint is even and grows at most as z² at z=∞. This follows also from Section 1 because b grows as z². In (1) the coefficient of z⁴ after division by λ gives the z² coefficient of m as −3U'+2νU. Both endpoints share the leading vector (−3U'+2νU, U+s(−3U'+2νU)) at infinity. If its direction varies with s, the degree-valuation partner has opposite leading terms, a contradiction. Work in source coordinates making this fixed direction vertical. The construction of the parameter (by three marked places) and the residue calculation remain valid there, so 3U'=2νU in that chart. The unique even rational solution of (1) is now
\[
 m=-\beta'-\tfrac{10}{3}U' w/(w-1).
\]
For verification, putting m=−β'+U'M reduces (1) to
\[
 2w(w-1)M_w-(3w-1)M=(3w-1)K-3w(w-1)K_w.
\]
The displayed solution satisfies this identity, and the homogeneous solution is a multiple of the odd function z(w−1).

At z∉{0,1,−1,∞} on an ordinary slope, the endpoint formulas again give actual finite collisions by polynomial identity. The allowed finite extension of the slope parameter is unramified at an ordinary slope. Local recovery of z does not require r_z≠0: the unordered normalization is parametrized by w, but a possible failure to recover z differentially must have b_z=r_z=0 (since slope, intercept and gap are regular endpoint functions). Here r_z=λ(3w−1); at w=1/3, b_z=2Uz[1−(8/3)/(w−1)²]≠0. Thus the parametrization has injective differential throughout this open chart, and its first-point Jacobian cannot vanish there.

Set x=m−1/(2r), y=sx+b. Expanding J=x_s b_z−x_z(x+b_s) and using (1) to cancel its mixed terms gives
\[
 J=m_s b_z-m_z(b_s+m)+\frac{r_z}{4r^3}.
\]
Let L(w)=z³(w−1)³J. It is a polynomial and, with B₂=β'', D₂=U'', E=U'^2, equals
\[
 \frac{3w-1}{4\lambda^2}
 -2U w^2[B_2(w-1)+\tfrac{10}{3}D_2 w]\big((w-1)^2-\tfrac83\big)
 -\tfrac{20}{9}E w^3(3w-5). \tag{2}
\]
In particular L(0)≠0 and L'(0)/L(0)=−3. Étaleness permits roots only at w=1, hence L=(w−1)³/(4λ²). Comparing (2), subtracting the known linear part, and dividing by w² gives
\[
 -2U[(B_2+\tfrac{10}3D_2)w-B_2](w^2-2w-\tfrac53)
 -\tfrac{20}9 E w(3w-5)=(w-3)/(4\lambda^2).
\]
The constant, cubic, and quadratic coefficients give U B₂=9/(40λ²), B₂+10D₂/3=0, and E=3U B₂/10. The linear coefficient on the left is then −3/(20λ²), while the right is +1/(4λ²). This contradiction excludes the cubic, and therefore the two-pair case.

## Next target

The norm and growth bounds apply to any number n of pairs: the j-th elementary symmetric inverse-square-gap coefficient has intercept degree at most 2(n−j)+e−1. With three pairs this no longer reduces the degrees to a single quadratic curve; the next task is to combine the exact gap differentials across three sheets with the first-endpoint étale test. No claim is made about n≥3.

The supporting cubic coefficient identities can be replayed with `node replay.js`.
