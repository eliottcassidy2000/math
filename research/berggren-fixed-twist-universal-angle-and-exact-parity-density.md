# Fixed Berggren twists: a universal angle law and an exact parity factor

Let Q(x,y)=3x⁴−16x³y+30x²y²−32xy³+27y⁴, and let C_D be the projective double cover Dz²=Q(x,y). Fix an everywhere locally soluble squarefree D>0 **for which a rational point exists**. Let r and R be the rank and regulator of its Jacobian, using the Néron–Tate normalization h(x(P))=2ĥ(P)+O(1). The [fixed-twist rank argument](https://github.com/eliottcassidy2000/math/blob/eca4d55e50ac27a6faafb5ca8ba87a5e1a329853/research/berggren-orientation-fixed-twist-positive-rank-and-parent-density.md) gives r>0 and exactly four rational torsion points.

For a real interval I in (1,∞), count distinct actual primitive parent slopes t=m/n in I with m≤B on the fixed twist. Then the asymptotic is
```
Vol(unit ball in R^r) / sqrt(R) × (log(B)/2)^(r/2) × μ(I),
μ(I) = integral_I dt/sqrt(Q(t,1)) / integral_R dt/sqrt(Q(t,1)).
```
In particular, the real angle law is the **same for every fixed soluble twist**, even though rank and regulator change. This extends the [rank-one height asymptotic](https://github.com/eliottcassidy2000/math/blob/6106d17f4226cdd52b3514d0560fee1576c2beb0/research/fermat-berggren-minus-three-fixed-twist-height-asymptotic-20261215.md), with no unknown parity fraction: exactly half the asymptotic count of all slopes has opposite parity, in every real interval. The three primitive parity classes (odd,even), (even,odd), (odd,odd) have proportions 1/4, 1/4, 1/2 respectively. Here t=m/n, not its reciprocal.

## Elliptic height on the marked projection

Choose a rational origin on C_D and identify it with its Jacobian E. Its cover involution is P↦T−P, with T rational. The function x(2P−T) is invariant under that involution and descends to a degree-four rational function of t: the total degree is 8 before quotienting by the double cover. Applying the rational-map height identity to this descended function gives
```
4 h(t) = h(x(2P−T)) + O(1) = 2 ĥ(2P−T) + O(1).
```
Thus the height cutoff is squeezed between two translated ellipsoids in the free Mordell–Weil lattice, with squared radius (log B)/2+O(1). This centering works even when the cover involution is not negation in the chosen rational frame. Lattice volume gives the stated ball/regulator factor, initially multiplied by four for torsion. Both real sheets give distinct rational lifts over every rational parameter counted, so divide by two for slopes.

## Why the real and finite reads separate

A finite collection of projective congruence conditions pulls back to a clopen set on the product of the local elliptic groups. It is a union of cosets of a sufficiently small product of open subgroups, by compactness. On rational points this is a union of cosets of a finite-index subgroup of the Mordell–Weil group. Intersect with the kernel of the real component character as well. Every surviving coset is asymptotically uniform on its full real circle: the finite-index subgroup contains a nontorsion real rotation, and a fixed lattice shift changes the ellipsoid count by a relative o(1). Applying that shift to a nonzero Fourier character gives vanishing normalized character sums. Consequently every finite local condition that occurs on rational points keeps the same real angular distribution. This does not assert that all locally soluble marked cylinders occur.

The real Haar differential on either sign circle is proportional to dt/sqrt(Q(t,1)). The factor depending on D cancels under normalization and the two circles project to the same measure. Combined with lattice volume this proves the angle law for any finite union of real intervals whose endpoints have zero measure.

## Two involutions settle parity without a local closure calculation

Use the projective quartic symmetries
```
A(m,n) = (m+n,m−n),   B(m,n) = (2m−5n,m−2n).
```
Renormalize each pair to primitive coordinates. A swaps the union of the two opposite-parity classes with the odd–odd class: opposite-parity inputs give primitive odd–odd outputs, and for odd–odd inputs division by 2 gives an opposite-parity pair. B swaps the two opposite-parity classes and fixes the odd–odd class. Each is an involution on the counted rational slopes; each changes multiplicative height by at most fixed factors in both directions. The global height counts for each parity class have leading terms from lattice volume and the finite-image frequencies. The involutions therefore equate the total opposite-parity and odd–odd leading terms, then split the opposite-parity term equally. Independence of the real read transfers these proportions into every fixed real interval. Multiplying the lattice count by 4/2/2 now gives the claimed prefactor.

The same proof gives, for any fixed nonempty parent interval, a count through tree depth d between positive constants times (log d)^(r/2) and d^(r/2). Indeed an inverse Berggren move strictly decreases the larger positive Euclid parameter, so depth is at most the parent height; forward moves increase the maximum by at most a factor of three. These are bounds, not an exact depth law. None of the averaging samples only Fermat rungs.

A midpoint quadrature with t=tan θ and the polynomial Q(sin θ,cos θ) gives μ((1,∞)) about 0.6898. The integral, not its decimal, specifies the constant.
