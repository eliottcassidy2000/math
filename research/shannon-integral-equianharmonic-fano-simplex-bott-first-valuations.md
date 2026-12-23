# Equianharmonic integral banks: Fano simplex and the first six Bott valuations

2026-12-23. Extends the peer Hurwitz five-card classification, binary A9 nine-bank and Bott-periodic binary law, and six-leg local/global obstruction. The exact integral/rational maximum for plane rank n with v=v_2(n)≤6 is

| v | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| maximum uniform legs over Z or Q | 3 | 4 | 5 | 10 | 11 | 12 | 13 |

In particular a rank-eight lattice admits TEN mutually complementary marked planes, every one of its quartet readings equianharmonic integrally. The noncyclic rank-four five-bank cannot extend though the binary one extends to nine. Rank eight is where the Fano plane supplies the entire missing regular simplex. The theorem concerns uniform polynomial f(x)=x²−x+1 on every four-card cross ratio, not unrestricted partial spreads.

## Exact Clifford dictionary

Normalize three named legs to vertical infinity, horizontal zero, graph(I). Write the other k legs as graph(T_i). All four-card readings satisfy f iff

 T_i²−T_i+I=0, T_iT_j+T_jT_i=T_i+T_j−I (i≠j).

Necessity from the cards T_i and T_i^(-1)T_j: their inverse equals I minus themselves. Conversely over Q or R let v_i=2T_i−I; then v_i²=−3I and v_iv_j+v_jv_i=−2I. These are negative Clifford generators with positive Gram G_k=2I_k+J_k. They also show (T_i−T_j)²=−I. In particular all overlap inverses are integral polynomials.

For all quartet cards, not just those containing 0 and infinity, view the finite slopes 0,1,(1+v_i)/2 as paravectors in the Clifford algebra. For a paravector a+v its conjugate is a−v, and (a+v)(a−v)=(a²+||v||²)I. Every two distinct finite slopes have norm-square of their difference equal to 1 by the Gram relations. For a quartet not containing infinity, send any one finite slope C to infinity by (x,y)↦(y−Cx,x). The other finite slopes become (A−C)^(-1), i.e. their conjugates after the shift; all distances remain 1. If a quartet contains infinity, normalize the other three by subtracting one slope; the two differences P,Q have norm-square 1 and ||P−Q||²=1. Hence P^(-1)Q+(P^(-1)Q)^(-1)=bar(P)Q+bar(Q)P=I. This is f, invariant under all anharmonic reorderings. This argument is in a rational representation and the resulting equalities are integral on any stable lattice, including all residue reductions.

## The Fano construction at rank eight

Take the real integer 2-square matrices I, X=[[0,1],[1,0]], Z=diag(1,−1), J=XZ=[[0,−1],[1,0]]. Seven signed integer tensor products on Z^8, written as length-three words, are

 IIJ, IJX, XJZ, ZJZ, JIZ, JXX, JZX.

Each has exactly one J (square −I). Any pair has an odd number of positions containing distinct nonidentity letters, so they anticommute. Call these e_1,...,e_7. The Fano lines
123,145,167,246,257,347,356
each contain three points, and two distinct lines intersect once. Set v_L=Σ_{a∈L}e_a. Then v_L²=−3I and distinct v_L anti-commutator is −2I. This is exactly G_7 = 2I+J, from the Fano incidence matrix M satisfying MM^t=2I+J. The seven half-shift operators T_L=(I+v_L)/2, together with 0,I,infinity, give TEN uniform planes over Q.

To make this an integral frame, use the Z-span of all increasing squarefree monomials in the T_L applied to Z^8. The two displayed integral rewriting relations reduce every word to a Z-linear combination of those at most 2^7 monomials (reduce inversions and repeated letters, induct on length). Therefore the span is a finitely generated T-invariant lattice in Q^8 containing Z^8, so free of rank eight. On its basis every T_i is integral; every pairwise overlap inverse is integral by the polynomial or difference-square identity above. All quartet polynomial identities hold on that lattice, without needing any octonion order assumption. Restricting the seven marks gives integral banks of all smaller cardinalities on this same lattice.

## General rational doubling and integral transfer

Given k Clifford marks v_i on Q^n with G_k, double by replacing each with diag(v_i,−v_i). Put P=(Σ old v_i)/(k+2). Its Gram inner product with each old v_i is 1 and its norm-square is k/(k+2). The matrix W=[[0,−a I],[I,0]], a=2(k+3)/(k+2), anticommutes with every doubled old mark and has square −aI. Take v_(k+1)=P+W. Its norm-square is exactly 3 and its inner product with each old one is 1. The same integral monomial-lattice transfer works at any k. Starting k=7,n=8 this gives k=8,n=16, k=9,n=32, k=10,n=64, and k=11,n=128. At k=1,n=2 use the companion of f. At k=2,n=4 use Hamilton quaternions acting on their four-dimensional rational space, with v_1=i+j+k, v_2=−i+j+k, then the same integral transfer (equivalently the Hurwitz order). Direct sums give every positive multiple of these ranks.

## Sharp lower bounds, without assuming a Clifford classification table

The Gram determinant is det G_k=2^(k−1)(k+2) (one eigenvalue k+2 and k−1 eigenvalues 2). Over R orthogonalize the v_i and normalize to anticommuting negative-square generators.

- k=1: f irreducible over Q so n even. k=2: first two orthogonal normalized generators give a real quaternion module. Any module over Hamilton's division algebra is free and real dimension divisible by four.
- k=3: the rational volume element, antisymmetrized product of a rational basis of the v_i, is central and has square det G_3=20. Its minimal polynomial over Q is irreducible. Its two real eigenvalues have equally large eigenspaces (the characteristic polynomial is a power of x²−20), each stable under the first two real quaternion generators, hence both dimensions divisible by four. Thus n divisible by eight. This bound applies also to k=4,...,7.
- k=8: the abstract eight-negative-generator real Clifford algebra has dimension ≤2^8 by monomial reduction. Take the seven signed anticommuting 8-square matrices above, double with diag(e_i,−e_i), and append [[0,−I],[I,0]]. This represents the 256 monomials independently in Mat_16(R): any nonidentity monomial anticommutes with some generator (inside its support if even, outside if odd), so has trace zero. Multiplying a linear dependence by each inverse monomial and taking trace proves independence. Hence the algebra is the full Mat_16(R), and any unital real module has dimension multiple of 16.
- k=9,10: the eight-generator volume element w has w²=+I, anticommutes with the first eight and commutes with all other orthogonal generators. Multiplying any later generator by w produces an endomorphism of the multiplicity space commuting with Mat_16(R), with square −I; two such endomorphisms anticommute. Therefore k=9 requires multiplicity even (n divisible by 32), k=10 a quaternion multiplicity (n divisible by 64).
- k=11: the rational central volume now has square det G_11=2^10·13, again irrational square root. Its two equal real eigenspaces each inherit the first ten orthogonal generator representation, so each dimension divisible by 64, hence n divisible by 128.

Each bound at the next forbidden value and each construction at the largest permitted value proves the exact table. It is an arithmetic refinement of the real Bott clock: the central discriminants k+2=5 and 13 force additional doubling, whereas the Fano k+2=9 is a square and the seven-generator stage is realized over Q. This is not the same as the peer's binary Arf periodicity; the two agree at v=3,4 and differ at v=1,2,5,6.

## Three old roots and peer links

- [Tournament Clifford magic hierarchy](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/hypotheses/HYP-2707-tournament-clifford-magic-hierarchy.md): here the actual named graph charts force anti-commutators; the Fano incidence is an explicit integer Gram factor, not a numerical analogy.
- [24-cell and permutohedral carrier distinction](https://github.com/eliottcassidy2000/math/blob/main/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md): the Hurwitz quaternion rung is literally the two-generator stage; the next realizable Fano seven-generator rung changes the arithmetic carrier, not just the number of labels.
- [Berggren local vs global orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-local-but-not-global-child-orientation.md): the nonsquare central volume exhibits the global rational obstruction despite the peers' rank-four local six-leg extension over every prime. It is the actual shared square-root needed in an isomorphism, not a separately counted local chart.
- The user's degree-two/degree-three Moore 3→5 transition and eight-step Bott periodicity: the plane-rank 4→8 jump in this *uniform complementarity* problem produces 5→10, with Fano ruling exactly the rank-eight constructor. No claim about Fermat, Pollock, Chan–Pak, Collatz or absolute shtuka follows without further arithmetic transport.

