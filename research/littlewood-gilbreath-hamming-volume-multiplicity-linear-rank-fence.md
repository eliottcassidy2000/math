# A linear rank fence on perfect-volume Hamming star protection

Use the [Hamming reference-star equality equations](https://github.com/eliottcassidy2000/math/blob/773d5cc7a68e73eeb7e20e5adf83b71048c06e7f/research/littlewood-gilbreath-hamming-multicover-spread-repair.md). For rank r, a volume-perfect protection demand lambda entails lists of lambda vectors b_(z,j) in V=F2^r, for every z!=0, satisfying z dot b_(z,j)=1 and, for each distinct nonzero z,y, c_z(y)+c_y(z)=lambda where c_z(y)=#{j:y dot b_(z,j)=1}. Repetition in a list is allowed in the necessary condition.

**Theorem.** For even lambda, every solution has r<=3lambda-3. In particular volume-perfect fourfold protection is impossible at every rank >=10, whether or not the local selector is an affine fiber. Combined with the odd-demand obstruction, for r>=4 the perfect-volume demand is at least the smallest even integer not less than (r+3)/3. The spread constructions furnish upper bounds at certain ranks, not equality with this rank fence.

## Common orthogonal plane obstruction

Define D_z=span_j(b_(z,j)+b_(z,1)); it has dimension <=lambda-1. For a 2-dimensional subspace U put D=sum_(z in U minus 0)D_z. If D^perp contains a 2-plane W disjoint from U, then there is a contradiction: for every z in U minus 0 and y in W minus 0 the first count c_z(y) is either 0 or lambda, since y annihilates the differences. The equation forces c_y(z) to be the other extreme. Hence

    y dot b_(z,1) + z dot b_(y,1)=1.

Sum all nine equations. The three nonzero vectors of either plane sum to zero, so the left vanishes and the right equals one. This works even when all list entries coincide.

## Save dimensions using the exact parity register

For even lambda, v_z=sum_j b_(z,j) satisfies z dot v_z=0 and y dot v_z=z dot v_y for all nonzero labels (the latter extends to z=y). With v_0=0 this defines a linear alternating map: evaluate v_(z+z') against each coordinate basis vector and use symmetry. Each v_z is in D_z because lambda is even; indeed it is the sum of its lambda-1 named difference generators.

If this alternating map is zero, each list's lambda-1 difference generators sum to zero, so dim D_z<=lambda-2, hence dim D<=3(lambda-2). If r>=3lambda-2, the orthogonal complement D^perp has dimension at least four. It contains a 2-plane disjoint from the given 2-plane U, contradiction.

If the map is nonzero, choose U spanned by z,y with y dot v_z=1. Its restriction is nondegenerate, so U cap D^perp=0 because D contains v_z and v_y. The three vectors v_z,v_y,v_(z+y) sum to zero. This is one linear relation among the 3(lambda-1) named generators, with nonzero relation vector even if some generator is itself zero. Thus dim D<=3lambda-4. If r>=3lambda-2, D^perp has dimension at least two and is already disjoint from U. Again contradiction.

Thus r>=3lambda-2 is impossible in both cases. This recovers the full lambda=2 obstruction by a general parity-span calculation rather than case analysis. It moves the next lambda=4 endpoint from unbounded rank to the five ranks 5,...,9 beyond the established rank-four witness.

## Three non-reused archive moves

- [October THM-4840 corrected Hamming15/K6 square-class model](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-4840-tutte-camion-dichotomy-for-arithmetic-square-class-banks-hamming-15-is-the-equal-parity-degree-space-of-k6-rank-6-prime-banks-unit-cayley-tournaments-c3-t5-p7-and-fano-chromatic-numbers.md): distinguish the actual parity register from an unrelated graph degree parity; here the register is the sum of the physical selector list, yielding an actual alternating map.
- [S96 symplectic skeleton and paired sectors](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session96_sha_pairing_growth_20261029/f1/SYMPLECTIC_SKELETON_AND_GLUE.md): use the marked orthogonal complement only after retaining the actual alternating form; choosing a nondegenerate two-plane saves two dimensions in the obstruction.
- [Registered Paley Frobenius difference span](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/lagrange_paley_frobenius_registered_seam_rank_20261212.md): coefficient-sum constraints change the actual contrast span; here the three vector sums supply a genuine named dependence among difference generators, rather than an assumed common rank.

No implication for the leading prime2 wall or actual simultaneous prime realizations.
