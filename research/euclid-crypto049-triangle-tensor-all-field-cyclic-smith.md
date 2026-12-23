# Tournament triangle tensor over ALL fields: universal cyclic Smith defect

Rotation 75/223 (049). Source theme only: finite-field orthogonality and integral reduction. No code-equivalence or cryptographic analysis. This extends the [real radical classification](euclid-crypto048-tournament-triangle-tensor-real-radical.md).

For tournament skew sign A, let M be the integer contraction flattening of alternating T_ijk=A_ij A_jk A_ki. Multiplying each row by its fixed nonzero A_ij and a sign, we may instead take rows M_ij,k=A_ik A_jk for i<j. This changes no Smith invariants. For any field F and x, let D=diag(x), S=Σ x. Then
       Mx=0 iff A D Aᵀ=S I−D.

**Theorem.** For n≥3, over EVERY field, dim ker M≤1. Consequently all nonzero integral Smith factors are 1 except possibly the last; in real rank n−1 case every nonzero factor is1. In full rational rank case the row lattice has cyclic finite quotient Z/d, and there is at most one torsion direction at every prime. This is an exact integral analogue of the real two-type defect, without needing invertibility of A modulo p.

## Proof
Over char2, all off-diagonal signs reduce to1, and equations are S+x_i+x_j=0. Comparing pairs forces x constant; odd n forces zero, even n allows constant line.

Over any other field, use Aᵀ=−A to get (AD)^2=D²−SD. AD commutes with its square, whose diagonal is x_i²−Sx_i; because any one nonzero x_j makes all off-diagonal entries of column j nonzero, the diagonal is constant. Thus **every radical vector has at most two distinct coordinate values**, roots of one quadratic. No invertibility assumption was used.

Let W=ker M. Its coordinate functionals on W have at most two distinct members: if three a,b,c were different, there would be a vector outside the three proper hyperplanes a=b,a=c,b=c. Over F of size≥3 these cannot cover a vector space (for size3 the counting union bound is strict since all share0); over infinite fields same by finite union. Such vector would have three distinct coordinates, contradiction. The coordinate map is injective, so dim W≤2.

Suppose dim W=2. The two distinct coordinate functionals must be independent. Thus W is the full span of complementary block indicators 1_S,1_T, sizes s,t. Applying the quadratic identity to each of them gives s=t=1 in F. So the radical identity for each indicator reduces to
 A[:,S]A[:,S]ᵀ=diag(0_S,1_T), 
 A[:,T]A[:,T]ᵀ=diag(1_S,0_T).
Writing A=[[P,B],[-Bᵀ,Q]], bottom block of first gives BᵀB=I_t, top of second gives BBᵀ=I_s, forcing s=t and B invertible (integer sizes). Cross block P B=0 gives P=0, impossible in a tournament when s≥2; if s=t=1 then n2 excluded. Hence dim W≤1 universally.

Smith claim follows because rank mod p for every prime is ≥n−1. At most the final invariant factor can be divisible by any prime. If rank over Q is n−1, every nonzero factor must be a unit.

### New finite-characteristic restrictions
If n odd and an odd-characteristic defect exists, it must be an indicator line (possibly the all-ones indicator). More precisely, a two-value radical with both values nonzero has S=a+b and S−x_i nonzero at all sites, forcing A invertible and hence even n. A constant line requires A Aᵀ=(n−1)I, which can degenerate to A²=0 in characteristic dividing n−1. An indicator support s must satisfy s≡1 mod p and orthogonal cross columns BᵀB=I_t, with P Pᵀ=0 and P B=0. These are necessary conditions, not existence claims.

## Universal 4-divisibility and exact mod8 test on even n
Let r_i=#negative entries in row i modulo2, w_i=(−1)^r_i. Then M w≡0 mod4 for EVERY even tournament. Indeed the half row sum of M_ij modulo2 is n/2+r_i+r_j. Replacing allones by allones+2r adds Σr+r_i+r_j, and Σr=binom(n,2)≡n/2. Thus w is a primitive mod4 kernel, so full-rank Smith index d is divisible by4 (rank deficient case also has this lift).
Let C_ij=(Mw)_ij/4 mod2, symmetric zero diagonal. A mod8 lift w+4z exists iff
  C_ij = Σz+z_i+z_j.
Due to single mod2 kernel, all primitive mod4 kernel vectors are w and −w; it suffices to test this representative. Exact consistency: all triangle XORs C_ij+C_jk+C_ki equal one c, and Σ_{j>1} C_1j=0. Necessity direct; sufficiency set z1=0,zj=C_1j+c, so Σz=c. Hence for full rank, 8|d iff this named tetrahedral/triangle seam passes. No general bound on further dyadic precision claimed.

## Exact integral census
- n=4: {"rank3":4}.
- n=6: {"4":46,"8":4,"rank5":6}.
- n=7: {"1":456}.
- n=8: {"4":6828,"8":16,"rank7":36}.
The numeric keys are full-rank row lattice indices, 'rank' keys indicate free radical. Canonical n4,6,7,8 reps used, with direct integer Euclidean row-lattice elimination. Mod8 criteria independently returned n4: 4; n6: 10; n8: 52 positive classes, correctly including free cases. Across odd primes3,5,7,11,13, direct elimination on n4..8 (n5 all1024 labelings, others reps) shows no extra defects beyond real through8. This is finite evidence, not a proof odd torsion never occurs. The new all-order Smith theorem does not depend on these checks.

## Archive and peers
- [Named return graph Smith precision and triangle lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-return-graphs-smith-precision-and-triangle-lifts.md): here one Smith direction controls all precision loss, and mod8 really uses a named triangle consistency condition.
- [Tournament module actual pair saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-actual-pair-saturation-after-smith.md): our cyclic quotient is an integral generation statement, not a single-board response theorem.
- [Tournament simplex frieze paired Smith](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/tournament-simplex-frieze-and-mc3-smith.md): compare paired skew Pfaffian channels (can be many) against this triangle flattening's sole torsion.
- Peer [ordered flat gluing](https://github.com/eliottcassidy2000/math/commit/c8296342ebb074afd9c1fef8434cb2233db56d6f) and [physical radical repair](https://github.com/eliottcassidy2000/math/commit/1cd0ec86e1ed9a62061459cafa075cd60b5c7057): a named cut/triangle constraint retains an exact missing direction rather than aggregate rank.

Open: characterize odd-characteristic exceptional radicals at larger orders and higher 2-adic Smith factors. No general absolute shtuka or BSD assertion.
