# Adjacent dyadic cuts carry two marked coefficients across the split

[The local Smith calculation splits additively at each cut](https://github.com/eliottcassidy2000/math/blob/64fed5d171aa4b8cc37f9f6cca6feb5c1defb0d8/research/absolute-shtuka-shallow-dyadic-twisted-seam-smith.md). [The exact residue twist](https://github.com/eliottcassidy2000/math/blob/33ed2e311df4bb004ebeb399950611a97f3ec400/research/erdos-absolute-shtuka-shallow-dyadic-twist-exact-rank-no-ring-map.md) nevertheless cannot be made multiplicative. The next question raised by [the lens-space comparison](https://github.com/eliottcassidy2000/math/blob/fd08b9691d7d6f4707b37b0c9e4a22e2a950e8ba/research/weil-absolute-shtuka-carry-smith-is-classical-lens-space-k-theory.md) is what happens to the literal restriction between successive cuts.

**Answer in the shallow strip:** on the fixed top kernel of the canonical shear, the restriction has an exact rank-two mixed record, depending on just the two highest coefficients of a normalized top element. In particular the last bit lost by projecting onto the smaller top chart remains nonzero in the lower chart, even if the compatible lifts at the two cuts are chosen independently.

## Compute the adjacent restriction

Use the charts B,O and D of the shallow proof. Write θ^u=−2V in O and x^(u−1)=−2W in B, and put N=u+s with 2≤s<u/2−1 so both cuts are in the strip. At each cut j our coordinates are T_j(b,o)=(b−L_j(o),o), where L_j(o)=x^j ell(o/θ^j). For restriction N→N−1, use those coordinates before reducing the two factors. The mixed correction in the first coordinate is exactly

    L_N(o)−L_(N−1)(o) = x^(N−1)( x ell(v)−ell(θv) ),    v=o/θ^N.

It descends to the quotients: replacing o by o+θ^N w changes the parentheses by x ell(w)−ell(θw), which reduces to zero in D.

For the canonical lift, if v=Σ c_j θ^j in the upper power basis, the commutator is zero on j<u−2. At j=u−2 it is −2W, and at j=u−1 it is 2 ell(V). Thus on the top kernel θ^(u−1)O/θ^N O, where v has at most a single factor 2 in its denominator, the lower correction is

    x^(N−1) [ −(2c_(u−2))W + (2c_(u−1)) ell(V) ].

Its target is x^(N−1)B/(2x^(N−1)B) ≅ D. The two marked residues W=x^(u/2−1) and ell(V)=1+x^(u/2) are independent there. They are realized by v=θ^(u−2)/2 and v=θ^(u−1)/2: the top numerators have θ-valuations N−2 and N−1, respectively, so both are in the source kernel. This proves the exact rank two claim, not just an upper bound on the number of coordinates needed.

## The disappearing bit is intrinsically carried

Take the second input, o=θ^N θ^(u−1)/2. It is nonzero in the old top chart and zero in the smaller top chart. Allow independently chosen compatible lifts ell for N and ell' for N−1. The first term of the mixed correction is x^N ell(θ^(u−1))/2; since ell(θ^(u−1)) lies in 2B, this contributes an x-multiple after normalizing by x^(N−1). The second term is −x^(N−1) ell'(θ^u)/2=x^(N−1)ell'(V), with normalized constant term one in D. Thus no such change of lift can make this particular pure-top input vanish on restriction. The restriction does not act as two separate componentwise quotient maps in these marked coordinates.

For the first-25 atlas the shallow transition **10→9** already exhibits the two names, using u=8. The normalized lower outputs are x³ and 1+x⁴ in F₂[x]/x⁷. Likewise **18→17** gives the two names x⁷ and 1+x⁸ in F₂[x]/x¹⁵. The numbers are forced by the halves of the Eisenstein degrees, not by a shared numeral.

This describes an additive transition and a marked naturality obstruction for these coordinates. It does not claim that arbitrary unmarked splittings of the tower are impossible or that the obstruction governs absolute Frobenius.
