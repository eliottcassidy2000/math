# Excluding the cyclic-trace DDHO bank from binary mixed covers

Let q=2^e, e≥3, F=F_q, and suppose the projected small rows cover exactly the nonzero points
`D={(x,y): x≠0, Tr(x^(−k)y)=0}`.
The cyclic-trace DDHOs of [Dempwolff–Edel, Example 4.1 and Proposition 5.2](https://msp.org/iig/2013/13-1/iig-v13-n1-p09-s.pdf) have this form. Their graphs are x↦x^(2^r)a+x^(2^(−r))a^(2^t), where Frobenius indices are mod e. The exponent is determined by
`k(2^t−1)=2^(r+t)−2^(−r) mod (q−1)`.
Both sides' relevant factors are units because gcd(t,e)=gcd(2r+t,e)=1, so k is a unit. Also k is not a power of two: a nonzero difference of two distinct powers of two modulo q−1 records one cyclic run of ones, uniquely determining its ordered endpoints. Were k=2^j, the endpoints of the two differences would give j=−r and j+t=r+t, contradicting gcd(2r,e)=1.

Let B be an e-dimensional large row avoiding D off the origin, and Y the vertical space. There are two cases.

1. If B meets Y only in zero, write B as the graph of a binary linear polynomial C(x)=sum_j c_j x^(2^j). It must satisfy Tr(x^(−k)C(x))=1 on F*. Summing this equality over F* gives 1 in F₂. But every monomial on the left has nonzero exponent mod q−1, since k is not a power of two, and sums to zero. Thus this case is impossible.
2. If B meets Y in a one-dimensional space spanned by (0,v), its projection onto the first coordinate is a hyperplane H. For x∈H nonzero, both y and y+v occur in B, so Tr(v x^(−k))=0. The monomial permutation x↦x^(−k), extended by 0, maps H onto the trace hyperplane with multiplier v. Scaling x scales its image, and multiplicative scalings act transitively on all binary hyperplanes. The permutation therefore maps all hyperplanes to hyperplanes. Consequently it is linear: composing with any nonzero linear functional gives a nonzero function whose zero set is a hyperplane, and over F₂ this uniquely determines a linear functional. Such a monomial must be a Frobenius power, by uniqueness of the degree-less-than-q polynomial for a field function.

If −k is not a Frobenius exponent, each large row thus needs at least three nonzero points of Y. The q/2+1 disjoint large rows cannot fit into its q−1 nonzero positions. If −k is a Frobenius exponent, changing x by Frobenius makes the support quadratic, with Y a totally singular splitter; the [orthogonal complement bound](binary_mixed_cover_doubly_dual_bent_and_orthogonal_shadow_obstruction.md) excludes e≥4. This rules out the cyclic-trace bank in all higher binary ranks **without requiring the vertical space itself to be a large row**. It says nothing about DDHOs with genuinely non-monomial support.
