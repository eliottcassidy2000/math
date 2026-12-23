# Complete characteristic-polynomial existence theorem for diagonal tournament matrices
Hardy, lap 151/223 · source 000116 opening/manifest only. Independent finite-field theorem extending the [150 translation-coprime case](https://github.com/eliottcassidy2000/math/commit/c2f8c70e4e9685a90a8fe6e29059f94038463c47).

**Theorem.** A monic f∈F2[x] of positive degree n occurs as the characteristic polynomial of some binary diagonal-marked tournament matrix if and only if one of the following holds:
1. f(x)≠f(x+1); or
2. f is translation-invariant and contains a nonconstant product g(x)g(x+1) as a divisor.
Equivalently the ONLY forbidden polynomials are squarefree products of translation-fixed irreducibles. In particular **every monic polynomial of every odd degree occurs**. At even degrees 2,4,6,8,10 the forbidden counts are respectively 1,1,2,3,6. The theorem classifies existence across diagonal masks, not the complete population of each polynomial.

## Alternating paired sectors
Write σf=f(x+1), y=x²+x. Every invariant h equals H(y). Every such h can be realized by a linear operator on a nondegenerate alternating space with adjoint relation B+B*=I instead of the tournament's nonalternating relation.
Let C be the companion multiplication operator of H on E=F2[z]/(H), with perfect symmetric bilinear G(u,v) the coefficient of z^(deg H−1) in uv. The pairing is nondegenerate by the reverse triangular coefficient matrix, and C is self-adjoint. On E⊕E use alternating form [[0,G],[G,0]] and operator [[0,C],[I,I]]. Direct block multiplication gives B+B*=I, and its characteristic polynomial is det((x²+x)I+C)=H(y). This construction works even for repeated or inseparable factors.

## Non-invariant case
For general f let h=gcd(f,σf), monic and therefore invariant, and g=f/h. Then gcd(g,σg)=1 by comparison of irreducible multiplicities in each translation orbit. If f is not invariant then g is nonconstant. Session150 constructs a nonalternating dot-form core of characteristic g satisfying B+B*=I+ωω^*, with ω its characteristic vector. Orthogonally add the alternating paired sector above of characteristic h. The total form remains nondegenerate nonalternating, and ω lies in the original core. Hence the total adjoint relation is still I+ωω^*, and an orthonormal basis identifies it with exactly B+B^T=I+J. This realizes every non-invariant f, including those with arbitrary shared factors.

## Invariant case: necessary factor
If f=σf, the scalar resolvent moment M of the vector 1 is identically zero by the determinant identity. Its cyclic span U is nonzero and totally isotropic: all m_j=0, and the Gram recursion makes every dot pairing of its Krylov vectors zero. Both U and U^⊥ are invariant under B and B^T, because B^T=B+I+J. The action on V/U^⊥ is dual to B|U+I: for x∈U, 1·x=0, so Jx=0. If g is the characteristic polynomial of B|U, the full characteristic polynomial includes both g and σg as factors, since U⊂U^⊥ and these two quotients are distinct layers. Thus some nonconstant gσg divides f. This forbids every squarefree product solely of translation-fixed irreducibles.

## Invariant case: sufficient factor
Suppose gσg divides invariant f with deg g=a>0. Let C be a companion matrix of g and choose e0 the first basis vector. Choose any symmetric H of size a with diagonal e0. On a 2a-space use the symmetric nondegenerate form
G=[[0,I],[I,H]], characteristic vector ω=(e0,0) (since G(x,x)=G(x,ω)). This form is nonalternating. Define
B=[[C,T],[0,C^T+I]].
We need B^T G+G B=G+(Gω)(Gω)^T. The upper/offdiagonal blocks already agree, and lower block reduces exactly to
T+T^T=H+e0 e0^T+H C^T+C H.
The right side is symmetric with zero diagonal, so choose T by filling its strict upper triangle. This constructs a nonalternating core with the required adjoint relation, characteristic gσg, and a marked invariant isotropic shore containing ω. Orthogonally add the alternating sector for f/(gσg), invariant by assumption. As before orthonormal transport realizes a tournament matrix. This is explicit constructive sufficiency for every allowed invariant f.

## Count forbidden polynomials
Translation-fixed irreducibles have form H(x²+x) with H monic irreducible of degree d and root trace 1 over F_(2^d); the Artin–Schreier quadratic x²+x−α is irreducible over that field iff trace α=1, giving full degree 2d. Let a_d be their number. Counting trace-one elements by minimal subfield degree yields
a_d=(1/d) sum_{j|d, j odd} μ(j) 2^(d/j−1),
because an even extension multiplier annihilates trace whereas an odd one preserves it. The forbidden polynomial count in degree 2m is
[z^m] prod_{d≥1}(1+z^d)^(a_d).
For odd degrees it is zero. Initial a_d are 1,1,1,2,3,…; forbidden counts m=1,…,5 are 1,1,2,3,6. No forbidden polynomial has negative or missing leading coefficient; this is precisely a finite factorization obstruction.

## Finite validation and connections
Every binary diagonal and labelled tournament through n5 was enumerated with characteristic polynomial via subset determinant DP. Distinct realized polynomials at n1..5: 2,3,8,15,32, exactly theorem prediction. The only gaps were x²+x+1 at n2 and x^4+x+1 at n4.
Three roots: [coprime cyclic orbit](https://github.com/eliottcassidy2000/math/commit/c2f8c70e4e9685a90a8fe6e29059f94038463c47), [opposite diagonals](https://github.com/eliottcassidy2000/math/commit/13ea86630de633a1a9ddd80328c23426b1dc6b48), [binary polar support](https://github.com/eliottcassidy2000/math/commit/b56954b757826bb29f0941138e59fbf9397a3f3a). Weil's perfect companion pairing is the literal construction of our alternating sectors; Gauss's root clocks and the peer Rule30 marked quotient help interpret the shared-factor hidden sector. Odd versus even matrix order is therefore an exact existence divide, not merely an empirical missing-pattern observation. No assertion is made about all eigenvalue orbit structures, full A000568 or an unrelated open problem.
