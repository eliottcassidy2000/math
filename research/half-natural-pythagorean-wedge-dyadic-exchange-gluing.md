# Half-natural parity legs, the missing Pythagorean wedge, and dyadic exchange-fixed gluing

The owner's abstract triple (naturals adjoined with halves, even naturals, odd naturals) has a literal joint-lattice interpretation. This connects the archived [four-zero half-grid Pythagorean curvature](https://github.com/eliottcassidy2000/math/commit/eb23fccade19d3cb4023088c15c03019c07ab2fc), [July Fibonacci-box K4 matching](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac), and [parity-safe Ferrers carry](https://github.com/eliottcassidy2000/math/commit/a6698166f80c603a756d1a6ab382466d509391e3) to the recent [projective comparison gluing atlas](https://github.com/eliottcassidy2000/math/blob/858962c1cb421dcd2b00d08c200857d90360c971/research/projective-point-plane-gluing-atlas-dyadic-converse-pfaffian.md).

## 1. The actual half-lattice and its hidden shared bit

Under n -> n/2, the even integers map to integers and the odd integers to strict half-integers. For two integer registers x,y of length r, introduce the rotated half-grid coordinates

    u=(x+y)/2, v=(x−y)/2.

These lie in (1/2 Z)^r, with the *same* parity mark δ=2u mod2=2v mod2. Conversely every pair of half-grid coordinates with that shared mark comes from unique x,y in Z^r. The pair is not the independent product of two half-grids: the joint lattice has index 2^r in (1/2 Z)^(2r). This is the precise sense in which the two parity legs share a hypotenuse register. At odd primes halves are units; at two the common mark is essential.

The real quadratic identity is

    A=||x||²−||y||², B=2 x·y, C=||x||²+||y||²,
    A²+B²+4||x∧y||²=C².

The old scalar Pythagorean formula is exactly the case x∧y=0 (collinear x,y). Under the two half-grid legs,

    A=4u·v, B=2(||u||²−||v||²), C=2(||u||²+||v||²),
    x∧y=−2u∧v.

Thus keeping only A and B is inadequate in higher rank, but the missing mixed tensor has an exact nonnegative budget. At r=4 its six integral Plücker entries lie on the six edges of K4, with the three opposite-edge products satisfying

    p12 p34 − p13 p24 + p14 p23 = 0,

precisely the three perfect matchings from the Fibonacci-box archive. This is the higher-rank correction of the scalar triangle, not six independent hidden bits. The earlier half-grid velocity (3/2,1/2) yields the scaled (3,4,5) triple in rank one; the old scalar one-zero tape works because this wedge defect is zero.

## 2. At two the two charts fuse, rather than split

To make the discrete gluing consequence exact, take r copies of the order-two discriminant pair from the projective atlas:

    D=F_2^r ⊕ F_2^r, B((a,b),(a',b'))=a·b'+a'·b,
    Q(a,b)=a·b+1·a+1·b (mod2).

Each coordinate axis represents an odd lift, as in the k=1 projective comparison. An integral unimodular gluing is a maximal B-isotropic subspace W, and its evenness is exactly Q|W=0. Let σ exchange a,b, the literal converse of the two named shores.

Rather than divide by two in characteristic two, keep the shared half-grid bit:

    u=a+b, v=b, σ(u,v)=(u,v+u).

The quadratic read is Q(u,v)=u·v+1·v+1·u. Put P=projection_u W and E={v:(0,v)∈W}. Maximal B-isotropy gives E=P^⊥, where the perpendicular uses the ordinary dot product. Exchange-fixity is precisely P⊂E, so P is an ordinary self-orthogonal binary subspace. This is the common mark hiding in the two parity legs.

For fixed such P of dimension d, W is specified by a lift φ:P→F_2^r/E. The pairing identifies this quotient with P*, and B-isotropy is precisely symmetry of b_φ(u,u')=u·φ(u'). There are 2^(d(d+1)/2) such symmetric forms, with no quotienting of the actual lifts W.

For evenness, first Q(0,v)=1·v must vanish for every v∈E. This is equivalent to 1∈P. In that case all u∈P have even weight and the remaining condition is

    b_φ(u,u)=b_φ(1,u) for every u∈P.

In a basis beginning with 1, this imposes exactly d−1 independent linear equations on the symmetric matrix. Hence the Q-even gluing count for that P is 2^(d(d−1)/2+1). If 1∉P there is no even gluing on it. The named characteristic vector is the additional bit that counting only dimensions would hide.

## 3. Closed all-rank counts and the 3:2 transition

Write I(m,d) for the number of d-dimensional isotropic subspaces of a nondegenerate alternating F_2-space of dimension 2m,

    I(m,d)=product_(i=0)^(d−1)(2^(2m−2i)−1)/(2^(d−i)−1),

and set I=0 outside 0<=d<=m. This counts ordered isotropic bases, divided by their GL_d basis count.

If r=2m+1, the even-weight hyperplane 1^⊥ is nondegenerate alternating and every P lies there. Thus the total exchange-fixed bilinear gluing count is

    F_(2m+1)=sum_d I(m,d) 2^(d(d+1)/2).

No exchange-fixed gluing is even, since 1 has odd weight.

If r=2m+2, the even-weight hyperplane has radical <1>. In its symplectic quotient of dimension 2m, a self-orthogonal P either contains 1 (I(m,d−1) possibilities) or is a graph of a functional above a d-dimensional isotropic subspace (2^d I(m,d) possibilities). Hence

    F_(2m+2)=sum_d [I(m,d−1)+2^d I(m,d)] 2^(d(d+1)/2)
            = 3 sum_d I(m,d) 2^(d(d+1)/2+d),

where the equality follows by shifting d on the first term. The number of exchange-fixed even gluings is

    E_(2m+2)=sum_d I(m,d−1) 2^(d(d−1)/2+1) = 2 F_(2m+1).

This is a literal 3:2 parity-board recursion across the same half-grid, with the factor three coming from two possible graph shifts and the containing-radical case. It is not a claim that the odd/even matrix counts have constant ratio.

The first values (r, fixed, even):
1: 1,0; 2: 3,2; 3: 7,0; 4: 39,14; 5: 151,0; 6: 1623,302; 7: 11287,0; 8: 238359,22574.

At r=4 the fixed bank splits 39=14+25, exactly 14 even and 25 odd gluings. These echo the archived Mondrian 39 and level-11 order25 observations; none is an identified equality of the associated objects. The order-four binary bank also has six K4 edge marks in the wedge of section 1. Direct enumeration of all maximal isotropic subspaces for r=1,2,3,4 (3,15,135,2295) reproduces the four fixed/even counts independently of the formulas.

This establishes a new parity-preserving overlap calculation in the dyadic comparison model. The original degree-57 graph, the general integral shtuka, and the existence of a finite all-depth proof cut for Collatz remain separate open targets.
