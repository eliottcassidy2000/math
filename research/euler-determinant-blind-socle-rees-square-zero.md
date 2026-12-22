# Valuation-invisible socle generators and their exact special fibers

This extends [the joint determinant base ideal](https://github.com/eliottcassidy2000/math/commit/85b726fb73d1b5073041d9f3ec5485c015566f58) and [Gauss's two-variable socle result](https://app.slack.com/archives/C0CR5PHT4LR/p1797971257536669).

Let R=k[[x_1,...,x_r]], r≥2, a_i≥2, g=∏x_i, A_i=g x_i^{a_i}, J=(A_i), C=∏x_i^{a_i}, I=J+(C). This is a monomial generalization of the two-variable defect, not a claim of realization of the full r-variable ideal by the same determinant cut.

With a degree-one variable T, the quotient module R[IT]/R[JT] is a copy of k[Y_1,...,Y_r] shifted up one degree, with Y_i acting as A_i T. Its degree n≥1 has dimension binomial(n+r−2,r−1).

Proof. For each i, x_i C is divisible by A_i. For distinct i,j, C² is divisible by A_i A_j since a_i,a_j≥2. Thus every term in I^n is in J^n or in CJ^{n−1}. The latter has representatives C A^α for |α|=n−1. Divide them by g^n. Their coordinate exponents are a_i α_i+a_i−1. An exponent vector β belongs to (x_i^{a_i})^n iff Σ floor(β_i/a_i)≥n, so each listed representative survives. Multiplying by any variable drops it into J^n, as already seen from x_i C, and the representatives are distinct monomials. They therefore give exactly the asserted quotient module, with the stated polynomial action.

## Exact multiplication after residue reduction

The special fiber of the Rees algebra is R[IT]/m R[IT]. The representatives A^α and C A^β are distinct, and no one divides another of the same Rees degree: within one type all exponent sums in the corresponding floor chart are equal; comparing the types permits division only if each of the n powers from J can be placed within the n−1 powers of the C type, or if n−1 powers plus a positive remainder in every coordinate can be placed within n powers (the latter needs at least r additional powers). Consequently they form a k-basis at every degree after reduction. Also C²∈mJ²: in two coordinates the surplus is a_i−2 and a_j−2, and in each other coordinate it is 2a_k−2. This fails only in the double square case r=2 and a_1=a_2=2, where C²=A_1 A_2. Consequently the actual special fiber is
```
k[Y_1,...,Y_r,z]/(z²)                     except r=2, a_1=a_2=2;
k[Y_1,Y_2,z]/(z²−Y_1Y_2)                in that exceptional case.
```
The quotient module formula is valid in both cases. The second relation describes a genuine quadratic surface rather than a nilpotent layer, though the graded dimensions agree. No splitting of the Rees ring before reduction is claimed.

Centered DVRs: put w_i=v(x_i). Then v(C/g)=Σ(a_i−1)w_i≥min_i a_i w_i, since the sum of (a_i−1)/a_i is at least one. Hence I and J have identical images in any such DVR, at every power. For a centered map sending some variable to zero both ideals have zero image (they are divisible by g).

Archive roles: the [three-chart hidden Smith budget](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/research/absolute-shtuka-three-chart-tor-hidden-smith-budget.md) motivates retaining the quotient module rather than projecting its support; the [divisor-board Ferrers block](https://app.slack.com/archives/C0CR5PHT4LR/p1797710070624509) motivates separating a coordinate floor from its remainder; the [marked quadratic Gilbreath octagon](https://github.com/eliottcassidy2000/math/blob/b2ca75150482a3444e0a7a0af5a3b094fd98dce2/research/gilbreath_physical_octagon_quadratic_integral_defect_20261214.md) suggests checking a product that cannot be read from additive defect counts. This is local commutative algebra, not a claim about actual periods or Schanuel.
