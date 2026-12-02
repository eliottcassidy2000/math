# Planar Jacobian: exact area on the projected collision curve

This develops the [every-source-line gate](../../../01-canon/theorems/THM-3987-gwozdziewicz-every-line-height-two-three-weight-floor.md) and the repo's [first-order collision transgression](../../../01-canon/theorems/THM-4411-first-order-collision-transgression-seminormal-tradeoff.md) in a different direction. Instead of prescribing target normal forms or local endpoint jets, keep the *entire algebraic family of two colliding inputs* and project it to their base and separation. The resulting exactness test survives forgetting the endpoints. The complex planar conjecture is not settled here.

## 1. A necessary condition on every same-line collision component

Let \(F=(P,Q):\mathbb C^2\to\mathbb C^2\) have constant Jacobian \(\kappa\ne0\). Fix a parallel source pencil, using source coordinates \(x,y\), with \(x\) marking its lines. Put
\[
{\cal C}=\left\{(x,y,z):
\frac{P(x,z)-P(x,y)}{z-y}=
\frac{Q(x,z)-Q(x,y)}{z-y}=0\right\}
\]
using polynomial divided differences. This is a closed algebraic set and it has no point on \(z=y\): there the two divided differences become \(P_y,Q_y\), which cannot both vanish. Its points are exactly the ordered collisions on the same line.

Each fixed-\(x\) fibre of \({\cal C}\) is finite. Indeed the corresponding parametrized line image is an immersed polynomial curve. The line is finite over the image (one nonconstant polynomial coordinate suffices to make its parameter integral). The normalization of the image is an affine line: its compactification has genus zero by domination by \(\mathbb P^1\), and at most one omitted point since the source affine line maps onto the affine normalization. The finite polynomial map of lines to the normalization must have degree one, or its derivative would vanish somewhere and the original parametrization would fail to be immersive. A finite birational normalization has distinct inputs over only finitely many image points. Thus if \(F\) is not an automorphism, [Gwoździewicz's one-line theorem](https://arxiv.org/abs/alg-geom/9305008) forces nonempty finite collision fibres at **every** \(x\). In any chosen pencil at least one irreducible collision curve then dominates the full base (has dense image, possibly omitting finitely many values). The same test applies after any polynomial change of source coordinates that is an automorphism.

**Area theorem.** For every dominating irreducible component \(C\) of \({\cal C}\), let \(\delta=z-y\) and let \(E\) be the irreducible curve obtained by taking the closure of the projection to \((x,\delta)\). Then
\[
                     \delta\,dx \text{ is exact in } \mathbb C(E).
\]
In fact there is a polynomial \(S(x,y)\) with \(dS=P\,dQ+\kappa y\,dx\), since that form is closed and polynomial. On \(C\) the functions \(P,Q\) agree at its two endpoints, so
\[
       d\bigl(S(x,z)-S(x,y)\bigr)=\kappa\,\delta\,dx.
\]
The field extension \(\mathbb C(C)/\mathbb C(E)\) is finite and separable. Taking the normalized field trace commutes with differentiation and sends the displayed primitive to a rational primitive on \(E\), after division by \(\kappa\). The proof requires neither a generic transverse double point nor any one-to-one assumption on the projection. In particular passing to a higher finite cover cannot kill a genuine algebraic period of \(\delta\,dx\).

## 2. Immediate exclusions and two controls

- **Any conic with two distinct points at infinity is excluded.** Parametrize its normalization by \(t\in\mathbb C^\times\), with
  \(x=at+b/t+c,\ \delta=dt+e/t+f\). This is an affine change from the form \(uv=1\), so \(ae-bd\ne0\). The residue of \(\delta\,dx\) at zero is \(ae-bd\). An exact rational differential has zero residues. The obstruction remains after deleting points or lifting to a finite cover.
- **A finite projection onto a parabola is excluded too.** On the parabola, \(\delta\) is a nonconstant polynomial in an affine parameter, hence vanishes at a finite point. A finite dominant projection is surjective and would give a collision with zero separation. More generally an affine-line normalization with \(\delta\) nonconstant cannot be the target of a finite lift to the normalization of the collision component if a zero of \(\delta\) is present.
- **Any smooth real oval of the gap curve with nonzero enclosed area is excluded.** On the oval the rational primitive cannot have a pole, as its derivative is regular there. The integral of \(\delta\,dx\) is the signed area, nonzero by Green's theorem. Here the compact oval is in the projected plane, not just a loop in an arbitrary covering.
- **A two-ended rational control shows what can survive.** If the projected normalization is \(\mathbb C^\times\) and \(\delta\) is a unit there, put \(\delta=c t^j\). For a Laurent polynomial \(x(t)\), the one obstruction is a nonzero \(t^{-j}\) coefficient in \(x(t)\) when \(j\ne0\); equivalently the product's \(dt/t\) coefficient must vanish. With \(x=t+t^{-1},\delta=t^2\) the test passes: the primitive is \(t^3/3-t\). In contrast, \(\delta=t\) fails. The first control even has a finite \(x\)-projection and a unit gap. Exactness alone cannot exclude every two-ended family.

## 3. The cyclic-power gap test: a full polynomial obstruction space

Suppose the projected function field has the form \(\mathbb C(x,u)\), with \(u^m=f(x)\) irreducible over \(\mathbb C(x)\), \(m\ge2\), and \(\delta=g(x)u\), with \(g\) polynomial. Take \(f\) polynomial and \(m\)-th-power-free: at every root its multiplicity is between 1 and \(m-1\). Let \(R\) be the monic radical of \(f\) and \(r=\deg R\).

Then the necessary and sufficient condition for **differential exactness** is that \(g\) belong to the image of the polynomial operator
\[
     L_f(B)=R B'+\left(R'+\frac{R f'}{mf}\right) B,\qquad B\in\mathbb C[x].
\]
To see this, project a putative rational primitive onto the character \(u\mapsto\zeta u\) of the cyclic extension. This leaves a primitive \(a(x)u\) and gives \(a'+(f'/mf)a=g\). At a pole of rational \(a\), its leading derivative cannot cancel the leading pole from \(f'/mf\): the local coefficient is \(-h+\mu/m\) for positive pole order \(h\) and root multiplicity \(\mu\in\{0,\ldots,m-1\}\). Thus \(a\) is polynomial. At each root of \(f\), the coefficient of the possible simple pole forces \(a\) to vanish there; so \(a=RB\), which gives the operator. The converse follows by direct differentiation.

The map takes a degree-\(j\) nonzero polynomial to degree \(j+r-1\), with leading coefficient multiplied by \(j+r+\deg f/m\ne0\). Descending cancellation of leading terms therefore gives a unique remainder of degree less than \(r-1\). Exactness is exactly the vanishing of that remainder. There are \(r-1\) independent linear obstructions on the polynomial weight \(g\).

In particular if \(\delta^m=f(x)\) itself is in reduced form and \(f\) has **two or more distinct roots**, it cannot be the gap equation of a dominating collision curve. If \(f\) has one root, exactness does not rule it out. Weighted gaps on positive-genus curves can also pass: for \(f=x^3-x,\ m=2\), the weight \(g=f'\) has primitive \(2u^3/3\). Thus the restriction is algebraic integration, not simply genus. This complements the repo's [hyperelliptic mate obstruction](../../../01-canon/theorems/THM-3975-danielewski-one-arm-modification-cubic-control-and-hyperelliptic-no-mate.md), whose differential lives on a different curve.

## 4. Close the one-root exception whenever a leading coefficient survives

Even when a reduced one-root gap passes integration, a zero at finite \(x=a\) must be paid for at infinity. On a branch of the normalization above such a point, \(\delta\to0\) while \(y,z\) cannot both remain finite. Otherwise the divided differences give a forbidden diagonal point. Hence both tend to infinity with \(\delta/y\to0\).

For any component \(P=\sum_j p_j(x)y^j\) of positive \(y\)-degree \(d\), if \(p_d(a)\ne0\), dividing the vanished difference quotient by \(y^{d-1}\) and letting \(x\to a\) gives \(d p_d(a)\ne0\), a contradiction. The same holds for \(Q\). The sharper valuation form: if \(x-a\) has order \(v>0\), and \(y\) pole order \(h>0\), the minimum of
\[
             v\,\operatorname{ord}_a(p_j)-(j-1)h
\]
over \(j\ge1\) with \(p_j\ne0\) must occur at least twice; likewise for \(Q\). The positive separation valuation makes all higher corrections to \(j y^{j-1}\) strictly later. A polynomial collision candidate with a proposed zero of separation must therefore pass *both* endpoint Newton polygons with the same slope, as well as the area test.

Consequently, if in some coordinate pencil one component has nonzero constant \(y\)-leading coefficient and positive \(y\)-degree, **no dominating collision component can have a reduced polynomial power gap \(\delta^m=f(x)\) with \(f\) nonconstant**. The multi-root models fail exactness, and the single-root models fail escape. This is a conditional exclusion for a type of projected collision, not an assertion that a hypothetical counterexample has that type.

**Hostile check.** The repo's [Catalan analytic thickening](../../../01-canon/theorems/THM-3545-catalan-self-intersection-keller-thickening-boundary.md) has a surviving one-root gap. In a local parameter \(r\), use
\[
 x=1-r^4,\qquad P=3y^2+2(1-r^2),\qquad Q=y^3-r^2y.
\]
For \(r\ne0\), the determinant in \((x,y)\) is \(-1\): the determinant in \((r,y)\) is \(4r^3\), and \(dx/dr=-4r^3\). The collision \(y=-r,z=r\) yields \(\delta^4=16(1-x)\). At the missing endpoint \(x=1\), the coefficients are not holomorphic in the original \(x\), much less polynomial. This illustrates exactly why the polynomial escape test is additional to the differential test.

The replay checks the cyclic-power operator's degree staircase on 768 integer inputs, the elliptic weighted control, and the determinant and collision identities for the analytic hostile. A next step is to compute the projected collision eliminant in an admissible Newton chart and prove that its *dominating factors* are of restricted type; that missing restriction, not the integration check, is the remaining global obstacle on this route.
