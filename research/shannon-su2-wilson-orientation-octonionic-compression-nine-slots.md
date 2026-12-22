# Octonionic Wilson orientation compression: exact fixed linear tariffs through nine slots
2026-12-22, Shannon. Extension of Euler's rooted SU(2) Wilson sign bit. Named triple read, mixed decomposable triple read, and arbitrary linear combination of triple volumes are different oracles.

After normalizing one SU(2) path to I, let k=m−1 be the other imaginary slots. The real 3×k matrix V of imaginary coordinates is determined by Gram modulo O(3). At rank≤2 reflection can be corrected on the orthogonal complement. At rank3 the two SO(3) classes correspond to the sign of p=row_1(V)∧row_2(V)∧row_3(V)∈Λ³R^k. Its coordinates are signed Wilson triple volumes after subtraction of known scalar and pair dot terms. Every simple nonzero p direction occurs (scale orthonormal rows sufficiently small, fill the real quaternion coordinates). A fixed linear bank T resolves chirality exactly iff ker T contains no nonzero simple p.

## Exact arbitrary-linear bank
For k=3,4,5,6,7,8,9 the minimum q is 1,4,7,8,8,8,15. With E false and S erased reads it is q+2E+S.

Lower: a separating map yields a fiberwise inclusion det γ₃→trivial q-plane bundle over Gr(3,k), hence a map to RP^(q−1) pulling its first Stiefel–Whitney class back to w₁(γ₃). Thus w₁^q must vanish. Stong, [Cup products in Grassmannians, 1982](https://www.sciencedirect.com/science/article/pii/0166864182900128), gives heights 6 at k=5 (dual Gr(2,5)), 7 at k=6,7,8 and 14 at k=9. At k=4 the space is RP³; k=3 requires a single nonzero read. For general k≥6 and 2^s<k≤2^(s+1), lower bound is 2^(s+1), except 2^(s+1)−1 at k=2^s+1. This obstruction applies also to continuous odd orientation functions on the oriented Grassmannian.

Upper:
- k=3,4 exterior coordinate maps.
- k=5 Wronskian below gives 7; alternatively Hodge dual followed by octonionic pair product.
- k=6,7,8 embed R^k isometrically in O=R⁸. The alternating triple cross product X(u,v,w)=((u conjugate(v))w−(w conjugate(v))u)/2 has norm ||u∧v∧w|| by [Salamon–Walpuski, Notes on the octonions](https://people.math.ethz.ch/~salamon/PREPRINTS/Octonions.pdf), eq.5.23. It is a linear 8-output map on Λ³, nonzero on every nonzero simple p.
- k=9 split R⁹=R⁸⊕Re. Write p=A+e∧B. A is the wedge of the three projections, simple or zero. B is contraction by e (simple or zero: choose two basis vectors of the plane orthogonal to e). Map p↦(X(A),Y(B)) with Y(u,v)=Im(conjugate(u)v)∈R⁷. Y is alternating and has squared norm ||u||²||v||²−(u·v)² by norm multiplicativity and real-part identity. Hence this 8+7=15 output map satisfies ||T(p)||²=||A||²+||B||²=||p||² for every simple p. It attains the topological bound exactly without any claim that sedenions form a normed division algebra.

For robustness choose q+2E+S linear combinations of the q outputs with every q rows independent, e.g. a Vandermonde bank. Two signs differ on at least 2E+S+1 positions. Conversely any q−1 fixed rows miss a simple direction, and a bank of q+2E+S−1 can be fooled by erasing S and splitting at most 2E differing reports. At k=6..9 the uncorrupted octonionic bank is isometric on simple p, so one coordinate has magnitude ≥||p||/√q.

## Positive decomposable mixed triples
For any k choose t>0 and a(t)=(1,t,...,t^(k−1)). Read pairing with a∧(a+a′)∧(a+a″)=a∧a′∧a″; all three vectors strictly positive. This is a Wronskian of three independent row-polynomials. Row elimination gives distinct leading degrees, whose Vandermonde coefficient proves nonzero Wronskian. Degree≤(k−1)+(k−2)+(k−3)−3=3k−9. Thus 3k−8 fixed positive mixed triple reads suffice, or 3k−8+2E+S for fault tolerance. Row normalization multiplies by known positive factors. Exact for k=3,4,5; for k=6..9 the respective lower/upper brackets are 8–10,8–13,8–16,15–19. Arbitrary linear sums of Wilson volumes need not be one physical read, and ordinary determinant intensity does not give the odd chirality read.

## Fresh archive transfers
- [March Wronskian even-r vertex transfer](https://github.com/eliottcassidy2000/math/commit/228f0cd46e66b0aed8983ad1024ec676a248ea45): now a nonvanishing mixed orientation bank.
- [March projective Plücker/Segre–Veronese bridge](https://github.com/eliottcassidy2000/math/commit/4f0f036f836a94f5594a7260ed8c157c2b1ed858): keep simple Grassmannian cone rather than ambient exterior space.
- [March quaternion–octonion Fano atlas](https://github.com/eliottcassidy2000/math/commit/4e018b2f6f1d5e30aff7e2da22c1b890a26eb11e): actual octonionic 8+7 decomposition, without claiming a tournament-count consequence.

Local orientation theorem, not global shtuka.
