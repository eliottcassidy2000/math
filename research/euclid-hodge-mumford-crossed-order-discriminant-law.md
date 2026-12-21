# The cubic discriminant determines the entire crossed-order defect

Combine the [odd-prime order](https://github.com/eliottcassidy2000/math/blob/0250c1ac66d06796db024464f56cf6d77e51acb5/research/fermat-mumford-crossed-spectral-order-general-odd-primes.md) and the [dyadic order](https://github.com/eliottcassidy2000/math/blob/fb0183200f8f5e9e42f509118c7c09221451df9a/research/euclid-hodge-mumford-dyadic-crossed-order.md). For a cubic field with maximal-order discriminant Δ, write d=v₃(Δ) and P=∏_{p>3, v_p(Δ)=2}p. The additive quotient of the normalized spectral order in its ambient order is
```
(Z/6)^3 × Z/2 × (Z/4 if 2 | Δ) × (Z/3^b if d≥3) × Z/P,
b=2 for d=3,4; b=3 for d=5.
```
This is a direct-product presentation, not necessarily ordered invariant factors. It determines the full additive group from Δ, with no generator or residue-coordinate names needed. This does not determine the conductor ring up to isomorphism or any geometric integral-cycle image. The dyadic conductor-ring distinction already supplies two different local gluing types with the same dyadic additive group.

## Missing step: maximum wild different exactly forces the extra scalar digit

At odd p>3, the only cubic tame ramification patterns with positive discriminant exponents are e=2 (exponent 1) and e=3 (exponent 2). At p=3, the non-totally-ramified cases have exponent 0 or 1 by the same tame rule. The totally ramified cubic has integer ring Z₃[π] for a uniformizer with Eisenstein equation π³+uπ²+vπ+w=0. As the three derivative valuations are distinct modulo 3, the different exponent equals min(5,1+3v₃(u),3v₃(v)). Thus d=3,4,5 in the wild case, and d=5 exactly when both u,v lie in 9Z₃.

Put τ=Tr/3, K=ker τ, and a=v₃ of the content of the bilinear form τ(xy) on K. The Gram determinant identity gives d=3+v₃(det(τ(xy)|_K)). Thus a≥1 requires d≥5; a≥2 is impossible. For the converse at d=5, Newton sums show τ(π)=−u/3 and τ(π²)=(u²−2v)/3 are divisible by 3. The recurrence from the Eisenstein equation puts τ(π³),τ(π⁴) in 3Z₃ too. Consequently the Gram entries on the basis π−τ(π),π²−τ(π²) of K are all divisible by 3. This proves a=1 iff d=5 and shows that the local symmetric form has Smith invariants (1,1), (1,3), (3,3) for d=3,4,5 respectively.

The scalar defect computed from products in the odd-prime order is therefore 9 at the first two wild discriminant exponents, and 27 at the last. This supplies the last ingredient for the direct product above. At 2 only whether ramification occurs matters to the additive quotient, equivalently whether Δ is even.