# Exact exceptional residues of the normalized Pascal carry matrix

The all-precision norms in [Ramanujan's simultaneous basis proof](https://github.com/eliottcassidy2000/math/commit/c1ba89261e500f74bf4fd5ed477d3fe82b888afc) and [the independent cyclotomic factor proof](https://github.com/eliottcassidy2000/math/commit/b796ac6c2edcd061df3376feaefd01ddd8d3275b) separate every carry over the rational function field. This note gives the exact determinant divisor **before** passing to that field. At any dilation depth d>=2 the normalized read loses rank precisely at the p values Z in F_p, even over an algebraic closure, and nowhere else. At depth one only F_p minus {0,−1} is exceptional (none at p=2).

Write q=p^d and Z=x^q. The read matrix has q columns, one for each normalized basis product B_k/p^W(k) after evaluation, written in the basis 1,x,...,x^(q−1) over the polynomial ring in Z and reduced mod p. Its determinant is a nonzero constant times a product of powers of (Z−c), c in F_p. Here are all multiplicities, with b indexing norm stages from 0 through d−1:

    mult(c) = sum_b p^(d−1−b) M_b(c)

For odd p,

    M_b(c) = [p(p−1)/2] * [(p^(2b)−1)/(p+1)]
             + [(p−1)/2] * indicator(c not in {0,−1}).

At p=2, M_0(c)=0 and M_b(c)=(4^b−1)/3 for b>=1, independently of c. Thus in binary the determinant is, up to a unit,

    (Z²+Z)^[(2^(2d−1) − 3*2^(d−1) + 1)/3].

For example the binary multiplicities per branch point are 0, 1, 7, 35 at depths 1, 2, 3, 4. This describes exactly when specialized marked comparison reads are independent; it is not a statement about consecutive prime gaps.

## Leading norm factors, including their coefficients

At stage b let U=x^(p^(d−b−1)) and V=U^p. The normalized factors with larger root order p^j and valuation <1 have leading coefficients proportional to a+cV, where (a,c) is the pair of root exponents modulo p, not both zero. Each pair occurs p^(2j−2) times, by choosing the two higher exponent strings. Multiplying over the nonzero pairs gives, up to a unit, (V^p−V)^(p−1): the a+cV factors with c=0 contribute only units, and each finite root appears p−1 times. For odd p the normalized norm therefore has the form
     
    R_b(U) = const * L_p(U) * (V^p−V)^[(p^(2b)−1)/(p+1)],

where L_p(U)=sum_(1<=j<p) (−1)^(j−1) U^j/j is the divided first interior. Its derivative is (1−U^(p−1))/(1+U), with simple roots exactly F_p minus {0,−1}. At p=2 and b>=1, the four order-at-most-two factors instead produce Q(U)=U^6+U^5+U^3+U², and the higher orders give (V²+V)^[(4^b−4)/3]. As Q'(U)=V²+V, differentiating gives the stated binary stage multiplier. For b=0 in binary R_0(U)=U.

## Determinant by thickening one point

At a single inseparable step, the basis change from (1,U,...,U^(p−1)) to (1,R_b,...,R_b^(p−1)) has determinant (R_b'(U))^[p(p−1)/2]. To see this, extend the coefficient field to F_p(U); the new copy of the variable is U+epsilon with epsilon^p=0. Translate both power bases to powers of centered variables (unit triangular). The diagonal entries of the resulting matrix in the epsilon basis are (R_b'(U))^j, j=0,...,p−1. Expressing the determinant back in V gives the exponents M_b(c) above, since (U−c)^p=V−c for c in F_p.

In the full tower each stage contributes its determinant norm to F_p(Z), raised to the number p^(d−1−b) of later basis positions. Taking that inseparable norm raises to p^b, so at a root c, (V−c)^(p^b)=Z−c. Multiplying the factors gives the formula. Over the polynomial ring with Z^p−Z inverted the normalized read matrix is therefore unimodular; the original read has just the p-weights W(k) there. Direct finite-field specialization independently checked the vanishing criterion for all 29 test points at p=2,3,5,7 across the small stages.
