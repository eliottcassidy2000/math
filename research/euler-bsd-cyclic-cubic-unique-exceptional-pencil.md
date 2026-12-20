# The group-law trace detects cubic exceptional pencils

The [commuting-box theorem](https://github.com/eliottcassidy2000/math/blob/76a4b678b74bf1b8c829247998279afcb1b1cabc/research/bsd-primitive-pencil-commuting-cubic-box.md) gives a universal three-pencil bank for an abelian coordinate field. In **cyclic cubic degree**, the group-law trace decides exactly whether there is one exceptional pencil or none. The x pencil is always primitive. This is about selecting a pencil for a fixed point, not proving its sector bound in BSD.

Let F/k be a cyclic cubic field extension in characteristic zero and P an affine point of a nonsingular short Weierstrass curve E/k, with coordinates generating F. With a generator g of its Galois group, put Q=gP and R=g²P. The group-law sum T=P+Q+R is k-rational. We have three distinct conjugates because P generates F. Also x(P) cannot be in k: then y(P) would have degree at most two. Since 3 is prime, x(P) generates F and the three x-values are distinct.

The exact classification is the following equivalence:
```
some nonprimitive direction ⇔ T=O ⇔ P,Q,R collinear.
```
Indeed a nonprimitive value lies in k (there is no intermediate field), so all three points lie on its rational pencil line. Conversely collinearity means their line is Galois-invariant and descends to k, and a nonvertical line identifies an affine linear pencil value. The chord-and-tangent law gives the equivalence to T=O. Since the line is unique there is at most one such direction. For example, over Q the polynomial x³−3x+1 is irreducible with square discriminant 81. Its three roots produce three cyclic cubic points (x,0) on E:y²=x³−3x+1. Their sum is O and the horizontal line realizes the unique bad direction. Translating this Galois orbit by a rational point S with 3S≠O instead gives trace 3S and hence *no* bad direction.

More generally, whenever a rational linear pencil has relative degree three, the three-point fibre is a full nonvertical line intersection, so the relative trace of those points is O. If F/k is Galois with group G and the pencil-value field has stabilizer H of order three, this shows Σ_(h∈H)hP=O. Decomposing into left cosets then shows the absolute trace over k is also O. Consequently **any nonzero absolute trace eliminates every degree-three bad pencil**, even for nonabelian G. The degree-two case instead has a recognizable midpoint: P+gP equals minus the third line intersection, rational over the pencil-value field; it need not vanish.

This gives a concrete rationality-step diagnostic: when the trace is already known to be nonzero, only involution pencils can consume the nonprimitive-direction budget. It is separate from the Frobenius-sector estimate needed to apply a given pencil in the manuscript.
