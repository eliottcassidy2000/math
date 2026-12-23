# The Hurwitz five-leg spin obstruction survives every modulus except two

Follow [dyadic stabilizer tower](littlewood-equianharmonic-hurwitz-dyadic-stabilizer-tower.md), and peer's [all-modulus global-local image count](https://github.com/eliottcassidy2000/math/commit/6e64c1e00ab3fe9a8e6a6694ae4f8d83509890db). Separate two different tests: making a single lift an involution, and making a Klein four of lifts commute. The former depends on local quadratic residues; the latter is stronger and detects all nonbinary precisions.

Let R=Z/M for M≥2, H_R=H⊗R, and use the canonical rank-one integral five-leg object reduced to R. Its named stabilizer K_R=H_R^× (up to opposite ring) has center R^×. This last assertion works over composite moduli too: in basis 1,i,j,θ, commuting with i,j imposes d=0 and 2b=2c=0, then commuting with θ imposes b=c=0. The units i,j,θ suffice for this test. Distinct legs stay distinct modulo M because they are pairwise complementary.

Let C be the integral centralizer of the named Hurwitz units: the order120 nontrivial double cover of A5. It acts left-quaternion-linearly, so also centralizes K_R. The even-name preimage equals K_R times the reduction of C; to prove it, choose an integral representative in C of the desired even permutation and subtract it by composition, leaving a named automorphism. For M>2 the reduced C is still isomorphic to C: its only possible reduction kernel fixes all names, so belongs to ±1; -1 is not +1. Its intersection with K_R is exactly ±1. For M=2 it reduces to A5.

It follows the centralizer of K_R in the even-name subgroup is
```
D_R = (R^× × C)/⟨(-1,-1)⟩         (M>2)
D_(F2) = A5.
```
The kernel of D_R→A5 is R^×. The center is not obtained by separately choosing a sign in each leg; it is a single scalar.

A double transposition of the five names has a lift g∈C with g²=-1 (peer explicit Hurwitz representative, and all double transpositions conjugate). Thus an involutive lift inside D_R exists exactly when u²=-1 in R^×: every lift is ug. By the elementary odd-prime square-residue test and Hensel iteration this occurs iff 4∤M and every odd prime divisor of M is 1 mod4. At odd prime powers p^h with p≡1 mod4 there are exactly two such lifts over each chosen double transposition. This local gate agrees with the even/odd root behavior of the marked signed wedge.

But the full extension is **never split for M>2**, even when each individual double transposition has an involutive lift! Choose two different nonidentity elements of a Klein four in A5 (same fixed name), and representatives g,h in C. Then g²=h²=(gh)²=-1 because all three nonidentity permutations are double transpositions. These equations imply gh=-hg, or [g,h]=-1. Multiplying g,h by arbitrary central scalar units cannot alter that commutator. Therefore in D_R any lifts of those two commuting permutations still have commutator -1≠1 when M>2. A section of A5 would preserve commutation, contradiction. Conversely M=2 is precisely where the commutator vanishes and the section exists.

This gives a simple all-prime dictionary:
- binary: actual tetrahedral/icosahedral parity-fiber product;
- odd primes 1 mod4: each individual square can be made +1 but the two-name commutator remains -1;
- odd primes 3 mod4 or modulus divisible by4: even the individual-square repair fails.

For example mod5 and mod13 a locally chosen square root of -1 changes the order of each double-transposition lift, but cannot produce a commuting Klein four. This is an exact example of the difference between a local quadratic-norm correction and a shared nonabelian transport, with no claim about an absolute shtuka.

Three archival roots: [Petersen five triples of spin lifts](../05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md), [five-torsion non-split icosahedral carry](../05-knowledge/results/torsion_five_non_split_icosahedral_carry_20261206/README.md), and [quaternion cyclotomic norm port](quaternion-cyclotomic-norm-signature-and-sharp-real-port-budget.md). Here the old Petersen double-transposition spin relation acts on actual five named integral planes, and the norm budget can repair each individual square but not the whole transport.
