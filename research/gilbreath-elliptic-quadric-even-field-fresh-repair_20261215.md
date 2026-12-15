# Fresh elliptic-quadric repair in characteristic two

The [odd-field two-loss tariff](https://github.com/eliottcassidy2000/math/blob/6d23b40b2597c4aee1a583a95b7094f903606625/research/gilbreath-elliptic-quadric-fresh-pair-repair.md) uses the two reflections on the omitted elliptic quadric. For \(q\) even the same repair mask has a simpler exact law, but the tangent case changes substantially.

Start with every point of \(\mathrm{PG}(3,q)\) outside an elliptic quadric \(Q\), and require at least \(q-1\) reported points per line. Repair can query only initially omitted points of \(Q\), not a lost point again. For one erased report the exact price is \(q(q-1)/2\). For two erased reports it depends **only** on their joining line:

| Joining line | Exact fresh repair reads |
|:--|--:|
| Exterior | \(q(q-1)/2\) |
| Secant | \(q(q-1)/2+1\) |
| Tangent | \(q^2/2+1\) |

A secant has fewer than two outside points when \(q=2\), so that row then has no instances. Over \(\mathbf F_4\) these costs are 6, 7, and 9. The large tangent price is not a nonuniformity of the original distinct view bank; it enters only when particular reports have already been lost.

## Symmetries, not two odd-field reflections

For an outside point \(P\), the characteristic-two orthogonal symmetry is
\[
 \rho_P(v)=v+\frac{B(v,P)}{Q(P)}P .
\]
It swaps the two quadric points on each secant through \(P\), and fixes the quadric points of the polar plane \(P^\perp\). The latter set has \(q+1\) points: \(P\) is the (nonisotropic) radical line of the form restricted to its polar vector space, and each of the \(q+1\) projective lines through \(P\) in that plane has exactly one isotropic point by bijectivity of squaring. Thus the secant matching has \((q^2+1-(q+1))/2=q(q-1)/2\) edges. For two losses, force all \(f\in\{0,1,2\}\) quadric points on their joining line. On the remaining points take a minimum vertex cover of the union of the two matchings, as in the cited odd-field reduction. If \(o\) is the number of odd path components including isolated points, the total price is \((q^2+1+f-o)/2\).

For a secant or exterior line, its two-space is nondegenerate: in characteristic two a degenerate two-space has zero polar restriction and its quadratic restriction is a nonzero square-linear form, with precisely one projective zero. The two symmetries restrict to the nondegenerate joining two-space and act identically on its orthogonal complement. Their product has odd order, dividing \(q-1\) for a split plane or \(q+1\) for an anisotropic one. Indeed in split coordinates an isometry either preserves the two isotropic directions and acts as \((x,y)\mapsto (a x,a^{-1}y)\), or exchanges them; each symmetry exchanges them. Over the quadratic field the same argument for the anisotropic norm plane gives the norm-one torus. As each product orbit has odd size, odd alternating components are counted by fixed points of either involution (stable odd orbit gives one such fixed point, and nonstable orbits come in pairs). On a secant the two removed quadric points are swapped by both symmetries, so the fixed count on the survivors is always \(o=q+1\), as it is on an exterior line.

For a tangent line, its two-space \(L\) is totally isotropic for \(B\), hence \(L=L^\perp\). The two symmetries commute. Their product fixes a quadric point only if both symmetries fix it: in the original vector representatives the difference is a sum of the independent center vectors, and because the product has order two in characteristic two, a projective fixed point has eigenvalue one. The common fixed set on \(Q\) is exactly \(Q\cap L\), the forced tangent point. After removing it all surviving product orbits have length two. There are no odd paths: on an odd alternating path the product would be a cycle of that odd length. Hence \(o=0\), giving \(q^2/2+1\).

## Exact pair census and arbitrary erasures

There are \(q^2+1\) quadric points and \((q^2+1)(q^2+q+1)\) projective lines; for the standard secant/tangent/exterior convention see [De Bruyn et al., tangent blocking sets](https://cage.ugent.be/geometry/Files/454/TBlocking.pdf). There are \((q^2+1)q^2/2\) secants, \((q^2+1)(q+1)\) tangents, and \((q^2+1)q^2/2\) exterior lines. Count secants by pairs of quadric points, tangents by a point and a line in its tangent plane, then subtract. Multiply by \(\binom{q-1}{2},\binom q2,\binom{q+1}{2}\), respectively, to count unordered lost pairs. The characteristic-two checks by direct projective enumeration at \(q=2,4,8\) give respectively the repair histograms (exterior, tangent, secant):
- \(q=2:\ (30\text{ at }1,\ 15\text{ at }3,\ \text{none})\);
- \(q=4:\ (1360\text{ at }6,\ 510\text{ at }9,\ 408\text{ at }7)\);
- \(q=8:\ (74880\text{ at }28,\ 16380\text{ at }33,\ 43680\text{ at }29)\).

For any number of losses, fresh repair is feasible iff the lost outside set contains no collinear triple. Necessity holds since even adding every omitted point leaves a line with three losses short of the required \(q-1\). For sufficiency simply add all of \(Q\). More exactly, force the omitted quadric points on each line through two erased sites, gather a secant-matching edge for each line with one erased site, delete all already covered edges, and solve a minimum vertex cover of what remains. Lines with no erased site, or with one erased site and at most one omitted point, need nothing. This reduction is not a claim of a closed cost formula for arbitrary masks. None of the projective price calculations presumes the physical prime selector can realize these views.
