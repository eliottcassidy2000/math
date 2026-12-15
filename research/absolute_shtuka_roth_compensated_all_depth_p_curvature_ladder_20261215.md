# The compensated Roth derivative has an exact all-depth p-curvature ladder

This continues the [length-two vertical return](https://github.com/eliottcassidy2000/math/blob/59f543a4b622fa3c32815546cec822b56802bc78/research/roth-compensated-derivation-p-curvature-vertical-mark.md) and [bounded all-depth transport](https://github.com/eliottcassidy2000/math/blob/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d/research/absolute_shtuka_roth_all_depth_graph_derivative_bounded_membership_transport_20261215.md). Work on the actual generic length-n Witt variables X,Y,Z in characteristic p. Let Q_(A,j) be infinitesimal addition of V^j[T] on the named Witt vector A, with T the raw tangent parameter. Write x,y for the two heads and g=x f_x(x,y), with f the mod-p form. The compensated operation is D_X=x Q_(X,0)+g Q_(Z,0). Its Y version is obtained by interchanging the two inputs.

**Exact return.** For every 1≤j<n,
```
D_X^(p^j) − D_X^(p^(j−1))
   = x^(p^j) Q_(X,j) + g^(p^j) Q_(Z,j).
```
At j=n this difference is zero. Thus the returns reveal one marked *new* input/output Witt coordinate at each layer rather than repeating the first vertical shift. They are not a Frobenius change of base or an unshifted terminal map.

## The restricted Witt tangent identity

Translation-invariant derivations stay translation invariant under pth composition: the composition commutes with translations and is a derivation in characteristic p. A translation-invariant derivation is determined by its value at the identity. At the identity Q_0^p is the mixed coefficient of t_1…t_p in the Witt addition [t_1]+…+[t_p]. Its level-i coordinate is homogeneous of ordinary degree p^i in these parameters. Thus only level one contributes. There the integral polynomial is (sum t_i^p−(sum t_i)^p)/p, whose mixed coefficient is −(p−1)!≡1. Therefore Q_0^p=Q_1. Because Verschiebung is additive, the same mixed coefficient computation starting with V^j[t_i] gives Q_j^p=Q_(j+1), with the last one zero by truncation. These calculations use the actual Witt law, not coordinatewise addition.

Put T=x Q_(X,0), S=Q_(Z,0). The identity Q_(X,0)(x)=1 gives T^p=T+x^p Q_(X,0)^p by the Stirling expansion: the intermediate S(p,k) vanish mod p, as follows from their alternating power sums. The derivation identity
```
(T+gS)^p = T^p + g^p S^p + T^(p−1)(g) S
```
holds because S fixes the base containing g, and commutes with T. For a direct check, expand in powers of S, whose coefficients are operators on the base. The top coefficient is g^p. For the lower ones, replace S temporarily by ∂/∂z on an ordinary indeterminate. The pth power is then a derivation, equals T^p on the base and sends z to T^(p−1)g. Test on each b z^i with base element b and i<p to identify all the lower coefficients, since i! is a unit. Back in the Witt calculation, T acts as x∂_x on g, and g=x f_x has no term whose x-degree is a multiple of p. Hence T^(p−1)g=g. This proves the first difference in the ladder.

The first difference commutes with D_X because it is a polynomial in D_X. Taking its pth power gives the next difference. The invariant Q's commute on each additive Witt group, and coefficients x^p,g^p are killed by derivations. Repeatedly applying Q_j^p=Q_(j+1) proves the whole ladder.

## Exact weight tolls and invariants on both axes

The jth return has normalized discounted toll κ p^j/p^(n−1) in balanced weights 1,1,d−κ, and ordinary toll (d−1)p^j/p^(n−1). In fact Q_(Z,j) on digit i has homogeneous coordinate weight increment −p^j in raw Witt units, using weighted homogeneity of Witt addition with t_j assigned weight p^j. The output multiplier g^(p^j) has input weight dp^j. The bounds are attained already on Z_j when g is nonzero. The original derivation kills the Witt graph difference and the marked powered-head generators; all these returns do the same. The [Leibniz transport of bounded rows](https://github.com/eliottcassidy2000/math/blob/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d/research/absolute_shtuka_roth_all_depth_graph_derivative_bounded_membership_transport_20261215.md) therefore applies with the stated ordinary and discounted shifts, keeping the relation cap unchanged. This does not show that the released caps have slack.

There is also an exact description of what both compensated operations miss. Change polynomial coordinates to (X,Y,R) where R=Z−F(X,Y) is the full Witt difference. The change is invertible by Witt addition. Both operations fix every R_j. On the input coordinates they are simply x Q_(X,0) and y Q_(Y,0). If a polynomial is killed by both operations, the ladder implies it is killed by every Q_(X,j), Q_(Y,j), cancelling the nonzero head factors in the polynomial domain. Each Q tower is triangular with unit diagonal on the raw coordinates: Q_j first reads coordinate j and sends it to one. Descending from the top coordinate shows that all ordinary partial derivatives in the X,Y coordinates vanish. Conversely every input pth power is killed. Thus the common kernel is exactly
```
k[R_0,…,R_(n−1), X_0^p,…,X_(n−1)^p, Y_0^p,…,Y_(n−1)^p].
```
On the actual graph the kernel reduces to the relative Frobenius subring of the inputs. Over the prime field those generators evaluate just like the original coordinates; agreement at prime-field points is therefore insufficient to test invariance as a polynomial.

The [hidden-direction atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) motivates looking beyond the head return. The [marked staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) separates an exact named shift from the cost of its representation. The [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) still asks for a common comparison across primes and at infinity; this is an all-coordinate statement at one prime only.
