# The ramified exponential boundary: additive-gauge obstructions at every prime

Fermat, 2026-12-10. Explicit curved Habiro Laurent model only. The earlier phenomenon was dyadic over unramified coefficients. At odd primes it reappears at the critical ramification scale, with a distinction between split and nonsplit repair torsors.

Let O be the integer ring of a finite totally ramified extension of Q_p, with uniformizer π, normalized v(π)=1, e=v(p), and residue F_p. Let A be the corresponding complete integral curved Laurent model and R=A/π=A_{F_p}. If v(η)>e/(p−1), every exact line d+η dh is trivialized by exp(η h). At the critical integral depth d=e/(p−1), choose any scalar η with v(η)=d and set γ=(η^(p−1)/p) mod π ∈ F_p×. Define
    P(b)=b+γ b^p.
Then d+η dh admits an unrestricted gauge on A, or after inverting π, exactly when
    hbar ∈ P(R)+F_p.
More generally, for any connected finite étale B/A with residue ring S=B/π and perfect core k=∩ S^(p^n), the criterion is hbar∈P(S)+k. A finite family of obstruction classes of rank r over F_p requires degree divisible by p^r. The minimum p^r is attained, and the number of minimum repairs up to base isomorphism is p^r in the split case γ=−1, and 1 otherwise.

## 1. Constants and the unrestricted normalization

The horizontal-constants proof for the dyadic case holds verbatim after replacing 2-adic completeness by π-adic completeness and Φ(u,t)=(u^p,t^p) with Φ fixing O. Here are the details that preserve the ramified precision. For q=p^n the unique additive expansion on a finite étale B has terms u^a t^b Φ^n(B), 0≤a,b<q, by relative Frobenius mod π and lifting. In a horizontal element the coefficient x on a nonzero residue class satisfies a x+q D_u x=0 or b x+q D_t x=0 with a or b nonzero modulo q. Its scalar coefficient has v strictly below en=v(q); thus x is divisible by π, and iterating proves x=0. Consequently the reduction of a horizontal element lies in the perfect core of S. For an element of the core the characteristic polynomial on the finite locally free R-module S has coefficients in ∩R^(p^n)=F_p, so that reduced connected core is a field algebraic over F_p. Finite subfields have degrees bounded by rank_B/A, as the intermediate constant extensions of R are connected. Hence k is finite. Lifting its constants étale and successively subtracting them shows the horizontal constants are exactly the integer ring O_k of the unramified extension of O with residue k. These arguments need no Laurent field embedding.

A horizontal g obeys dg=ηg dh; therefore
    g^p exp(−pηh)=C
is constant. The exponential here converges strictly inside its usual radius. If g is merely a nonzero rational solution, multiply by π^j to put it in B with nonzero reduction. Then C is integral with nonzero reduction because S is reduced, so C is a unit of O_k. This implies g is a unit. Moreover gbar^p lies in k, hence gbar does. Start by dividing by a constant unit so that g≡1 mod π.

In general d may exceed 1, so that normalization is not enough. If g≡1 mod π^j for j<d, write g=1+π^j b. Because the valuation comparison is e+j>pj,
    g^p ≡ 1+π^(pj) b^p   mod π^(pj+1),
while exp(pηh)≡1 mod π^(pd) and pd>pj. The constant identity then forces bbar^p∈k, hence bbar∈k. Dividing by a constant of the form 1+π^j times a lift of bbar achieves normalization at precision j+1. Induction gives g∈1+ηB up to a horizontal unit. Thus arbitrary rational gauges cannot escape the critical congruence by moving to shallower constant layers.

## 2. The critical logarithm and its repair

On 1+ηB use L(g)=log(g)/η. For g=1+η b the n-th coefficient has valuation d(n−1)−e v_p(n)≥0. It is zero precisely at n=1,p, and tends to infinity. Hence L(g) mod π is P(bbar); the exponent sign at n=p is positive for odd p and irrelevant mod 2. On 1+ηπB, L is an isomorphism onto πB (its inverse exponentiates in the strict domain). Therefore the image of L is precisely the inverse image of P(S). The gauge equation is equivalent to L(g)−h being horizontal, which is precisely the stated test modulo k.

There is a concrete finite étale repair of rank p. For c∈O put
    Q_η(Y)=((1+ηY)^p−1)/(pη),
    Q_η(Y)=(exp(pη(h−c))−1)/(pη). 
Here the second line imposes an equation. The leading coefficient η^(p−1)/p is a unit, and Q_η'(Y)=(1+ηY)^(p−1) is a unit on this finite complete algebra. The reduction is P(Y)=hbar−cbar, and g=1+ηY satisfies the differential equation. On the generic fiber this is a Kummer equation; the special fiber is the twisted Artin–Schreier equation. For η=ζ_p−1, the cyclotomic identity gives γ=−1. When γ=−1 the constant kernel of the polynomial has p points mod π, and lifting them gives the pth roots of unity in O. When γ≠−1 the constant kernel over F_p is zero; over a finite constant extension where a+γa^p=0 has a nonzero solution, P(aX)=a(X−X^p).

The critical obstruction is genuinely nonzero at every such depth. For h=u^(-1), solving the reduced equation would force a nonzero coefficient along every point of its negative p-power ray. The first coefficient is forced by the linear term, and all successors by the nonlinear term; the negative ray cutoff forbids an infinite tail. By contrast h=u^(-1)+γ_lift u^(-p) is gaugeable, because it is P(u^(-1)) modulo π. Thus solvability is not simply a condition on which side of the cutoff a monomial lies.

## 3. Common degree and arithmetic count

The map on obstruction classes after extending constants is injective. If h∈R becomes P(y)+c over finite constants, pass to a larger finite constant field to absorb c. For a generator σ of the constant Galois group, P(σy−y)=0. After splitting the finite kernel, its roots on the geometrically connected base are constants. Their additive trace over the cyclic group is zero by telescoping, so σy−y=σλ−λ for a scalar λ by additive Hilbert 90 for finite fields. Subtract λ; the descended y−λ exhibits h as a base P-value up to a constant.

Accordingly after splitting the polynomial, independent classes produce a connected product of r degree-p torsors, since after dividing by a the equations are ordinary Artin–Schreier and independence forces geometric monodromy (Z/p)^r. For an arbitrary connected simultaneous repair B, extend constants enough to split the kernel and to absorb the finitely many k-valued constants from the individual gauges in each embedding of k. Each rank-[B:A]/[k:F_p] factor then maps to the connected product over the extended base, so p^r divides that rank. Tensor the r explicit repairs for a basis to attain rank p^r; products and base gauges then handle the remaining potentials.

At minimum rank k=F_p. Hence every repair is obtained from the displayed basis torsors by choices of scalar residues c_i∈F_p/P(F_p), since its special fiber maps to that rank-p^r cover and therefore is it. If γ≠−1 then P on F_p is multiplication by 1+γ, and every scalar twist is redundant. If γ=−1, each scalar twist gives a distinct cover: the kernel of pullback on Artin–Schreier characters is the span of the defining characters, and independent classes modulo constants determine distinct graph lifts for distinct tuples. Unique finite étale lifting gives the same classification on A. For example at p=3 with e=2, O=Z_3[sqrt(3)] gives γ=1 and only one minimum repair; O=Z_3[sqrt(−3)] gives γ=−1 and three minimum repairs for a single nonzero class, despite the same residue field and ramification degree.

The polynomial mixed-characteristic deformation itself is classical [Sekiguchi–Oort–Suwa](https://www.numdam.org/articles/10.24033/asens.1586/). The curvature-cutoff obstruction, necessity for arbitrary (not necessarily normalized) horizontal gauges, and the resulting common-repair calculation are the model claims here.
