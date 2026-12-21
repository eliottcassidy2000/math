# Halves, evens and odds: a primitive four-site false positive for the Moore split

The [odd summand row](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/THIRTY-ONE.md) keeps both the midpoint and the offset of a pair. If S=u+v and D=u−v, integer gluing is exactly S=D mod 2, whereas the scalar identity S²=D²+4uv does not record this mechanism. It is Euclid's right triangle when u and v are squares. For a vector pair the useful replacement is the orthogonal decomposition under the swap: `(u,v)=(u+v,u+v)/2+(u−v,v−u)/2`. This separates the quadratic receipt from reconstruction on the address lattice, as in the [arithmetic cut rank card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/arithmetic-cut-rank-versus-parity-shadow.md). The [old midpoint barrier](https://github.com/eliottcassidy2000/math/blob/667d7b7ded178ac8c72de4b1cf31952cb0d0c0a0/research/lagrange-moore-positive-relation-mass-fifty-midpoint-obstruction.md) concerns a literal average and is still a 2-adic address constraint.

## A different split: the two Moore eigenshores

Condition throughout on a degree-57 Moore graph. On the zero-sum space, write B=A+8I and let P=B/15 be the orthogonal projector onto the +7 space. Then I−P is the projector onto −8. For an integer zero-sum numerator x,
```
||x||² = ||Px||² + ||(I−P)x||²,
||Px||² = (8||x||² + x^T A x)/15.
```
The split costs no new power of two. It is dyadic on addresses x/2^t iff Bx is zero mod 15. Equivalently the quotient of the zero-sum integer lattice by the sum of its two integral eigenlattices is exactly the image of B mod 15 on that lattice: if Bx=15y, then y and x−y are integral vectors in the two respective eigenspaces. Thus the entire gluing obstruction factors into two residue boards, mod 3 and mod 5; squared norms test just one quadratic value on each.

**Private-neighbor lemma.** Whenever the support S of x has at most 57 sites, every site v in S has a private neighbor outside S. Each other site of S blocks at most one neighbor of v: itself if adjacent (no triangles), or its unique common neighbor with v if not. At a private neighbor w the coordinate (Bx)_w=x_v. Hence for support at most 57, the least denominator of either projection of an integer x is exactly 15/gcd(15,{x_v}). This is a coordinate proof, not an eigenvalue bound on rank. For a dyadic address divide by its given power of two as well, allowing ordinary cancellation at 2.

**Smallest primitive false positive.** Pick four sites inducing just the edge ab. Such sites exist: after choosing a,b, choose c outside their closed neighborhoods, then d outside the three closed neighborhoods (their union has size at most 174). Put x=e_a−e_b+e_c−e_d. Its norm square is 4 and x^T A x=−2, so both spectral norm squares are 2. Yet both vector legs have exact denominator 15. In simplex terms (e_a+e_c)/2 and (e_b+e_d)/2 are valid half-addresses and both projected difference energies are 1/2, but their split has odd denominator 15. Even knowing both energies *exactly* cannot certify the legs in the dyadic lattice.

Here “primitive” means gcd of nonzero coordinates one. There is no smaller primitive false positive, even for arbitrary signed coefficients. With two sites, the norm numerator is 14m² or 16m², so integrality requires 15|m. At three sites put coefficients (m,n,−m−n), label ab the only edge if there is one, and put the center at c if there are two. The three possible numerator forms are:
```
no edge:  16(m²+mn+n²)
one edge: 16(m²+n²)+18mn
two edges:14(m²+n²)+12mn.
```
The no-edge form is anisotropic modulo 5 (discriminant −3 is a nonsquare), forcing both coefficients divisible by 5. Either other form is anisotropic modulo 3, forcing both divisible by 3. Thus none is primitive. Each *individual* odd prime can already be hidden on three sites in a nonprimitive example: use (5,5,−10) on an independent triple to retain denominator 3, and (3,3,−6) on the single-edge triple to retain denominator 5. In both cases both energies are integers. By contrast, with four sites and the primitive witness, both primes are hidden simultaneously.

The result separates literal halving, integer norm receipts, and actual eigenshore addresses. It does not require each eigenshore lift in a general positive tie, and so does not rule out a 1,730-tie certificate.
