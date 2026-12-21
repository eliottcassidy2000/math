# All-d rigidity of odd cyclic product crowns

Extend the [two-rail converse](https://github.com/eliottcassidy2000/math/blob/8bb383a106094b2f54aef14b6d05581fcf5ff16e/research/shannon-crown-parallelogram-independent-odd-rails-rigidity.md) to arbitrary dimension. This gives the precise boundary of the [odd-product construction](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md), independent of prime-field root calculations.

**Theorem.** Let G be a finite abelian group of odd order and a_1,...,a_d nonzero elements whose Boolean subset sums are distinct. Put A=∏(1+x_i), where x_i represents a_i, and q=2^(d−1). A binary B satisfying A^- B=q(J−1) exists iff G is the internal direct product of the cyclic subgroups <a_i>. In that case B is unique and disjoint from A. The theorem concerns this cube seed, not arbitrary A of the same size.

Proof: set S=J−2B, so S is a ±1 vector and A^- S=2^d δ. For each i, the odd-order factor 1+x_i^-1 is invertible over Q[G], with inverse S_i/2, where S_i is the alternating sum on <a_i>. Hence S=∏S_i. Fix any i, put
```
U_i = (1+x_i^-1)S/2 = ∏_(j≠i) S_j ,
H_i = sum_(j≠i) <a_j> .
```
The first expression forces coefficients of U_i to be in {−1,0,1}. The second expression shows that on H_i each coefficient is the signed sum over the fiber of the addition homomorphism from the product of all other cyclic subgroups. Each fiber has the same **odd cardinality** (all groups have odd order), so no coefficient on H_i can vanish. Thus U_i is exactly ±1 on H_i and zero elsewhere.

Consider any x_i-cycle. The equation (1+x_i^-1)S=2U_i forces signs of S to alternate at each position where U_i=0, and to agree at positions where U_i=±1. An odd cycle cannot consist entirely of zero U_i values. Thus every x_i-coset meets H_i, implying G=H_i+<a_i>.

Let K_i=H_i∩<a_i>. The intersection of an x_i-cycle with H_i, if nonempty, has its positions spaced by ord(a_i)/|K_i|, an odd number. The intervening zero positions number an even integer. Consequently the nonzero signs of U_i at successive such positions must agree. This is true on every cycle, so U_i, including its zero entries, is invariant under translation by every k∈K_i.

But U_i is invertible over Q[H_i]: each alternating factor S_j is twice the inverse of 1+x_j^-1 in that ring. Therefore (k−1)U_i=0 implies k−1=0 after multiplication with its inverse. This forces K_i trivial. Since this holds for each i, any relation ∑b_i=0 with b_i∈<a_i> forces every b_i=0; together with generation this proves the direct-product claim. Sufficiency and uniqueness follow from the previous alternating-product construction.

The proof needs both the parity of a fiber and the invertibility of the common register; neither alone says the rails are independent. In particular the odd-product phenomenon is exactly rigid even when d≥3, without testing pairwise overlaps alone.

## Cyclic count
For G=Z/n, n odd, let w=ω(n). The number of unordered d-element generator sets giving these cube seeds is **S(w,d) φ(n)**, with S(w,d) the Stirling number of the second kind. Indeed split the w distinct prime-power factors into d nonempty unlabeled blocks. Each block gives the order of one rail, and the product of the individual totients is φ(n). Distinct prime-power factors must be assigned in their entirety to one independent rail. The count is for generator sets, not equivalence classes of translated seed vertices.

For n=15, d=2, the count is 8 as previously. For n=105, d=3, the count is φ(105)=48. At n=81, no cyclic d≥2 cube works; C3^4 supplies exactly the 81-port q8 construction, and deletion of one label gives exact 81 ports for the 80-label crown using [Littlewood's area obstruction](https://github.com/eliottcassidy2000/math/blob/1a8086e97455da442f5f3ebd1ba52a013fc11782/research/littlewood-gilbreath-crown-port-area-and-projective-restriction.md).

For d=3 a finite cyclic audit through n=45 found no nonindependent instance (nor could there be an independent example, since these odd n have at most two distinct prime factors). The theorem is independent of that audit.

## Unifying archive
The [squarefree Ferrers slot geometry](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-gilbreath-carry-tensor-full-generalized-support-hierarchy.md) now corresponds literally to partitioning the prime-power factors into marked rails. The [Petersen pentagonal holonomy](https://github.com/eliottcassidy2000/math/blob/a4391c57ce8b7999cf9624d0031532455e06e602/04-computation/petersen_pentagon_holonomy_20261209.js) offers an independent odd-cycle phase constraint. The [Recamán inverse-pair register](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-recaman-normalizer-one-pair-cube-seam.md) similarly separates actual factor symmetry from scalar cardinality. The all-d theorem is a rank-optimal **cube-seed** exact-multiplicity statement for formal crowns, not a proof of a prime-gap or automorphism-tower conjecture.