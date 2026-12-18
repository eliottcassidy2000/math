# Exact coefficient-field extensions for optimal Witt corners at rough depths

18 December 2026. For p>=5 prime, let N=p^a, a>=2, and retain the single element x^(N−p)y^(N−p) in a quotient of K[x,y]/(x^N,y^N). The [geometric dimension minimum and prime-field obstruction](https://github.com/eliottcassidy2000/math/blob/2f3786d96a98025fa994b452065cc029dba310cd/research/witt-two-coordinate-corner-sharp-syzygy-bound.md) gave (N−p+1)^2−(p−2)^2 over the closure, but not over F_p at rough depths. Here the extension degree to attain it is exact.

**Theorem.** If every prime dividing a exceeds 2p−2, the geometric minimum is attained over F_(p^b) **if and only if gcd(a,b)>1**. In particular the least extension degree is the smallest prime divisor of a. If a is prime >2p−2, the allowed fields are exactly those whose extension degrees are multiples of a. These minimum degrees are unbounded even with p fixed.

More generally, attaining the geometric minimum is automatic when d=gcd(a,b)>=2. When d=1 and gcd(a,lcm(1,...,2p−2))=1 it is impossible, with saving at most (p−3)^2. The proof below gives an intermediate root-count test involving d and only the degrees of the factors of the marked dual form.

## From a low-degree relation to a short Frobenius clock

Use the linked syzygy theorem: at geometric equality, the leading dual form g has degree e=2p−2 with nonzero middle coefficient and divides U x^N+V y^N, with U,V linear over F_(p^b). The lower-degree case is excluded by the degree filtration; the rank-saving formula forces a relation in degree one. If U,V were proportional, the expression would be a pure N-th power times one line. Any degree-e factor is a power of one line or a power times one other line, with zero middle coefficient by Lucas's theorem. Hence U,V are independent. On every projective root z of g the relation is

    phi^a(z) = M(z),      phi(z)=z^p, M in PGL_2(F_(p^b)).

All those roots are distinct: the derivative of Frobenius is zero and the derivative of the Möbius map is invertible, using a local coordinate also at infinity.

Let L be the least common multiple of the degrees over F_(p^b) of these roots; each degree is at most e, so L divides lcm(1,...,e). Then phi^(bL) fixes every root. Put d=gcd(a,b). If gcd(a/d,L)=1, choose a positive integer t with (a/d)t=1 mod (b/d)L. On these roots phi^(at)=phi^d. Iterating the same relation t times does **not** ordinarily give M^t, because phi^a may move its coefficients. Instead it gives

    phi^(at)(z) = M^(p^((t−1)a)) ○ ... ○ M^(p^a) ○ M(z),

where each superscript on M applies Frobenius to its coefficients. This is still a single Möbius map. Thus all e roots solve an equation phi^d(z)=M_*(z), which has at most p^d+1 projective solutions by homogenizing to degree p^d+1. In particular d=1 is impossible for p>=5. This argument avoids an assumption that M and the absolute Frobenius commute over the extension field.

At rough a with gcd(a,b)=1 the required inverse always exists. In its absence of degree-one syzygies, the same kernel count from the linked theorem yields the (p−3)^2 maximum saving over each such field, not just the prime field.

## Sufficiency in the common subfield

If d>=2, all projective F_(p^d) points are fixed by phi^a, so are simple roots of x^N y−xy^N. There are p^d>=e+1 affine points. Some e-element subset has nonzero elementary symmetric function of order p−1, so its homogeneous root polynomial has the required nonzero middle coefficient. To see this, if all j-subsets gave zero at order k>0, compare adjoining two different elements to any fixed (j−1)-subset. The difference is their nonzero difference times the degree-(k−1) elementary symmetric function. This descends to the impossible vanishing of order zero. All coefficients lie in F_(p^d), hence in F_(p^b). The resulting degree-one syzygy attains the geometric minimum.

At p=5 and a=11, the closure saves nine dimensions but no extension of degree 1 through 10 attains that saving; the first extension is F_(5^11). In contrast at a=33, extension degree 3 suffices by the common-subfield argument (the rough-depth necessity does not address a=33).

This is a **separable finite-field** field-of-definition obstruction for an optimal quotient retaining one corner. It is distinct from the [purely inseparable generic one-line obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/8a33fd70f2780c27e4195e0297bac41efaacd43d/abstract-concepts/witt-carry-generic-inseparable-descent-degree.md) for optimal directional carries and from [all-prime shared carry rank](https://github.com/eliottcassidy2000/math/blob/1d39270848b832f2229bcc05d0a113468088e68b/research/witt-all-prime-socle-eggert-via-iterated-cartier.md). Compare also [prime-field no-saving congruences](https://github.com/eliottcassidy2000/abstract-structures/blob/d055e36a125e7bfbdb4d516fc09811b6fe96ef00/abstract-concepts/witt-corner-prime-field-no-compression-frobenius-residue.md), which exclude even smaller savings in a separate congruence class. No cross-prime descent or statement about actual Lean witnesses follows.

## A congruence excluding every geometric saving over an extension

For b>=2 there is a complementary stronger obstruction when a≡1 modulo b*lcm(1,...,e): in that case the full monomial-box dimension (N−p+1)^2 is needed over F_(p^b). This extends the linked prime-field congruence to extension fields.

Indeed a root of the degree-e dual form cannot have multiplicity >=p. Otherwise g contains a p-th power of a linear form, and its cofactor has degree p−2, so the central exponent p−1 never occurs. There are more than e projective F_(p^b) points, hence choose one not a root as infinity. This change of coordinates preserves the nonzero central coefficient: writing the form as a coefficient functional by the socle pairing, that coefficient scales nontrivially, or directly note that every degree-e monomial except x^(p−1)y^(p−1) has an exponent >=p and cannot contribute to the middle coefficient under any linear change; the central monomial scales in that slot by det^(p−1). The syzygy remains of the form U x^N+V y^N with the same bound on deg U,V. Dehomogenize in the new chart. At each root z in an extension of degree ell<=e, z^(p^a)=z^p by the congruence. On its local factor (t−z)^mu, with mu<p, this equality also holds for t^(p^a) and t^p, because the difference of their values at z is zero and both nonconstant terms vanish. Hence t^(p^a)≡t^p mod g. A syzygy of coefficient degree k<p−2 would force g to divide U(t)t^p+V(t), of degree at most p+k<e. This polynomial can vanish identically only when U=V=0 since k<p. The reference rank sum therefore has no loss. In particular for any fixed B one can arrange this no-saving condition simultaneously for all degrees 2≤b≤B by taking a≡1 mod lcm(1,...,B)lcm(1,...,e); the prime-field case is already covered by the linked result.