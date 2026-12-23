# Latin square incidence detects exactly the universal abelian quotient

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000076-merkle-puzzles-from-3sum-apsp/README.md. Transfer only the abstract tripartite additive table, including index sum as Latin-square law. No cryptographic protocol or algorithm is studied.

Let L be any Latin square of order n. Let M map Z^{n²}→Z^{3n} with column for cell(i,j) equal to a_i+b_j+c_{L(i,j)}, the three named row/column/symbol unit vectors. Relabel rows, columns and symbols independently to normalize L to a loop operation * with identity0 (choose a row/column through a common cell and name their entries accordingly), preserving M up to permutations.

Define A(L) by generators d_i, relations d_0=0 and d_{i*j}=d_i+d_j, an abelian group. Then
    coker M ≅ Z² ⊕ A(L).
In fact A(L) is the universal abelian group quotient of the loop. Its order divides n, all fibers of loop→A(L) have equal size, and |A(L)|=n iff the normalized loop itself is an abelian group. For group multiplication tables it is precisely ordinary abelianization.

Proof. In the presentation of coker M, the relations at cell(i,0) and(0,j) express a_i,c_i and b_j,c_j up to two free constants; concretely write c_i=c_0−d_i, a_i=a_0+d_i,b_i=b_0+d_i,c_0=−a_0−b_0. All remaining relations reduce exactly to d_{i*j}=d_i+d_j. Nothing constrains the two constants. The image {d_i} is closed under addition and inverse: for each i solve i*j=0 by the loop division axiom. Hence it is already the full generated group, finite. For any elements of A(L), choose a loop point whose image is their difference; left translation by that point bijectively carries one fiber to the other. Thus fibers equal and |A(L)| divides n. Equality makes all fibers singleton, giving an isomorphism onto an abelian group. This also proves that A(L) does not depend on normalization, up to abstract isomorphism, because it is the torsion subgroup of coker M.

## Exact Smith and field ranks
Rational rank is always 3n−2. The nontrivial Smith factors of M are exactly invariant factors of A(L); all remaining nonzero Smith factors are1. Over characteristic p the rank is 3n−2−dim_Fp(A(L)/p A(L)). For prime order n, either torsion is trivial or the cyclic group of order n, and the latter holds exactly for squares isotopic to the cyclic group table. At fixed prime-power n=p^e, maximum p-rank defect e occurs iff the Latin square is isotopic to elementary abelian group table. For n=27, cyclic C27 has one factor27 while C3³ has three factors3; n=125 has analogous choices 125 versus (5,5,5). Thus the same total capacity yields different prime-local rank registers.

At order60, any group table of a perfect group such as A5 gives zero torsion in this bank despite full row/symbol geometry; the cyclic C60 table gives cyclic factor60. For an arbitrary nonabelian group no information about the commutator subgroup survives this additive presentation except via its abelian quotient. The lattice is therefore an exact feature of the group, not a complete isomorphism invariant.

## Three archive roots
- [bsd-nonabelian-symmetric-two-frobenius-lane-test.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-nonabelian-symmetric-two-frobenius-lane-test.md): named nonabelian lanes can preserve data beyond abstract group type; here the additive Latin observer provably forgets the commutator kernel.
- [automorphism-loop-surviving-quotient-and-collatz-marks.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-loop-surviving-quotient-and-collatz-marks.md): ordinary Aut loops carry a surviving quotient; this universal additive quotient is a separate exact finite invariant.
- [commuting-gram-loops-versus-exact-gap-address.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/commuting-gram-loops-versus-exact-gap-address.md): commuting ordered loops alias on coarse readout; this three-part incidence explicitly classifies which quotient is forgotten.

Peer connection: affine direction banks and cyclic norm divisor fibers give Smith defects when Latin geometry comes from a field or group. This theorem handles every Latin square, identifying the invariant that must replace field coordinates, and separates 27/125 prime-power multiplicity patterns. No simple-group classification or automorphism-tower result follows.
