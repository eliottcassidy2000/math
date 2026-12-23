# 194: Exact minimal linear dimension for the two named torsion seams

Read [intro/group/module/complex/theorems](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000194-wall-d2-counterexample/tex). The source's graph of finite groups is an amalgam A=S3, B=SL2(F3)=Q8 semidirect C3, sharing u=ab^-1 of order 3, with a further stable letter t identifying the transposition a with z=-I in B. We ask for a linear representation of G injective on both finite vertex groups (not on all of G). This complements Hardy's normal free cover lower bound and Cauchy's explicit finite quotient in SL3(F3), rather than improving either finite index.

## Over C: dimension exactly 3

Every faithful 2-dimensional complex representation of S3 is its standard module; a has one negative eigenvalue. Every faithful 2-dimensional representation of B has central z=-I: irreducibility follows since all characters kill Q8, and Schur's lemma forces the scalar. Therefore a,z cannot be conjugate in dimension two (dimension one already fails).

In dimension three take A standard plus sign. On B take standard binary tetrahedral 2-dimensional representation plus trivial. Both u operators have eigenvalues 1,omega,omega^2 and hence are conjugate. Both a and z have eigenvalues (1,-1,-1). Conjugate the B representation to identify u and then take any t conjugating a to z. The universal property of the amalgam and HNN extension gives the representation.

There are three choices of B spinor twist by a character of C3. The complementary one-dimensional character must supply exactly the missing eigenvalue of u. A is necessarily standard plus sign. (The statement is about vertex representation types, not simultaneous conjugacy classes of the choices of gluing matrices.)

## Over R and Q: dimension exactly 5, not 6

In any real representation, the negative z-eigenspace is a real module for Q8 on which the central involution acts by -1. The quaternion relations I^2=J^2=-1,IJ=-JI make that eigenspace a quaternion vector space, hence its positive dimension is a multiple of 4. Thus at least four negative eigenvalues are necessary. In dimension four this would force a=-I, incompatible with faithfulness of the S3 module. This excludes all dimensions below five both over R and Q.

A rational construction reaches five. Let L=Q(omega), omega^2+omega+1=0. On L^2 put

I=[[0,1],[-1,0]], J=[[omega,omega^2],[omega^2,-omega]], K=IJ.

I^2=J^2=K^2=-1, IJ=-JI, because omega^2+omega^4=-1. Then h=(-1+I+J+K)/2 has order 3 and conjugation by h cyclically permutes the quaternion generators (in one orientation). These generate the binary tetrahedral group; the central element is -1. Replace h by omega h (twist by the nontrivial order-three character, retain I,J). This is still a faithful representation: on Q8 faithfully, and a nontrivial coset of Q8 does not act trivially (it cyclically permutes the quaternion generators). Since h has trace -1 and determinant 1, omega h has eigenvalues 1,omega^2. On restricting scalars to Q, the resulting dimension-four module has u eigenvalues 1,1,omega,omega^2 (choose orientation and identification with the source's u). There is no ambiguity about which order-three generator is used: a cyclic permutation or its inverse has the same rational nontrivial eigenvalue pair, and conjugate order-three elements have the same spectrum. Add a rational trivial line.

Take A standard plus three signs over Q. Its u has the same rational characteristic/minimal polynomial data: a three-dimensional fixed space and a single irreducible quadratic block. Its a has negative multiplicity four, as does B's z. Thus both pairs are conjugate over Q (semisimple finite-order operators, matching irreducible factors and multiplicities). Glue using the same universal property. Extending scalars gives dimension five over R. The tempting real four-dimensional untwisted quaternionic representation plus two standard S3 blocks needs six; the order-three twist is the essential extra symmetry saving the fifth dimension.

Consequences: the standard dimension-three complex carrier cannot be descended to a real form preserving the vertex embeddings; the minimal rational carrier actually has odd dimension five. This is a concrete 3-to-5 seam, not a statement about the existence of a degree-57 Moore graph, or about the first complete ordinary automorphism tower rung. It also does not assert a faithful representation of the whole HNN group.

Archive joins: [Petersen torsion seam](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), [pants integral cost](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/gauss_golay_integral_gluing_six_twenty_two_and_psl2_pants_obstruction_20261212.md), [Witt rank-one directed Smith fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-rank-one-nilpotent-exact-scalar-smith-fibers.md). Peer Cauchy's SL3(F3) quotient 5616 is a separate characteristic-three finite carrier; this proof explains the sharp characteristic-zero dimensional distinction without counting free covers.
