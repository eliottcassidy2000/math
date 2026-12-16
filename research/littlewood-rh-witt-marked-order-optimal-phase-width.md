# Exact phase width for one marked interaction order

The [étale versus square-zero comparison](https://github.com/eliottcassidy2000/math/blob/5b8e9d3144935c6797ad568df9c0f207640b2d89/research/rh-witt-phase-product-etale-width-versus-square-zero.md) reads the linear tap total. Here read **one specified order r**, including the mixed terms, and let d≥r be the largest interaction order that can survive. As in the earlier setup use R=Z/p^k, P_z(T)=∏(1+z a_j T^j)−1, and count the total R-module ranks of the phase algebras. Each decoder is fixed, R-linear, and applied coefficientwise. Write P_z(T)=Σ_{j=1}^d z^j L_j(T) and request L_r alone, not L_1 through L_r. This is a finite observer model, not a graph-size or RH estimate.

The sharp widths are
```
any free unital R-algebra:   r if d<2r, and r+1 if d≥2r;
étale:                      max(r,d−r+1),
                             except r+1 when d=2r−1 and p divides r.
```
At each prime where the order-d interaction can occur, Boolean mixed differences for all its subfaces force the reduced decoder to satisfy ℓ(z^j)=[j=r] for 1≤j≤d; cancellation of a surviving coefficient is legitimate modulo p after division by its known power of p. Several phase reads can be regarded as one direct-product algebra with the sum of their ranks. Conversely, these moment relations over R are sufficient, regardless of degree collisions among monomials.

## Free-algebra width

The r vectors z,z²,…,z^r are independent over the residue field. Pair them with x↦ℓ(z^(r−i)x), i=1,…,r: this yields a triangular square matrix with ones on its diagonal. If the space has exactly rank r then z is invertible (the unit lies in the span of the positive powers, so 1=z times an element). If d≥2r, z^(r+1) pairs to zero with all the same functionals, since its pairings are the moments r+1 through 2r. Thus z^(r+1)=0, contradicting invertibility. This proves the additional unit of width.

If d<2r, use R[z]/(z^r−1) and extract the z^r=1 coordinate: among exponents 1 through d only r contributes. If d≥2r, use R[z]/(z^(r+1)) and extract z^r. These give both optima. The first construction is allowed to be non-étale if the residue characteristic divides r.

## Étale width and its single extra boundary

In a reduced residue algebra, take the product Q of minimal polynomials of the nonzero components of the phase z. Its constant term is nonzero and its degree is at most the total width w. If w≤d−r, evaluation of z^r Q(z) gives zero (including at the zero components), while its decoded value is Q(0), impossible. Together with the triangular lower bound this gives w≥max(r,d−r+1).

Set w=max(r,d−r+1). For the upper bound choose a monic degree-w polynomial with unit constant and with coefficients c_i=0 for
```
r−(d−w) ≤ i ≤ r−1.
```
The unit constant makes z invertible, so the powers z,…,z^w form a basis. Set the required impulse moments on that basis. For n>w through d, use the recurrence from multiplying the polynomial by z^(n−w). The only lower term that could have nonzero decoded value has i=r−(n−w), which is in the prescribed zero window. This proves all the required moments.

To make the quotient étale, if p∤w use z^w−1. If p|w and w>r, use z^w+z^(w−1)+1; the exponent w−1 is outside the zero window and prime to p. If w=r and d≤2r−2, use z^r+z+1 (now exponent one lies outside the zero window). In each case the polynomial's derivative is a unit on its roots modulo p: a nonzero monomial with no zero root. Thus these are valid étale charts.

The remaining case w=r, d=2r−1, p|r cannot have rank r. Indeed rank r and the forced first r moments make the phase invertible and the r positive powers a basis. Its monic polynomial of degree r, multiplied by z^s for s=1,…,r−1 and decoded, forces all coefficients of indices 1,…,r−1 to vanish. The polynomial is z^r+c with c nonzero, inseparable in this characteristic. But the phase generates the entire rank-r algebra, which is reduced after reduction by hypothesis. Going to w=r+1 removes the obstruction by the constructions just given. For r=1 this recovers d for the étale width versus two for the unrestricted width once d≥2.

For example, a second-order mark at d=3 needs width two in odd characteristic and three étale coordinates in characteristic two. The unrestricted rank-two chart is always available. At d=4 the same second-order mark needs width three in either model. This is a boundary in the allowable read algebra, separate from the cost of physically routing a single tap or reading all interaction orders simultaneously.
