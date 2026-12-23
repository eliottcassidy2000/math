# Sharp octal-periodic capacity of uniform binary equianharmonic banks

2026-12-23. Continues the all-card anticommutator theorem and nine-plane A9 construction in [the preceding proof](https://github.com/eliottcassidy2000/math/commit/a607fdde0bc58cc1e90497cf76b114721e38b346). The previously stated logarithmic bound is now sharp at every even dimension, with the exact residue dependence.

## Main theorem

Let n be even, s=v2(n)≥1. In F2^(2n), consider pairwise complementary n-planes for which all four-card cross-ratios have minimal polynomial x²+x+1. The maximum number of planes is

    2s+3   if s≡0 or 1 (mod 4)
    2s+5   if s≡2 (mod 4)
    2s+4   if s≡3 (mod 4).

Thus at n=2,4,8,16,32,64,128,256 the exact maxima are 5,9,10,11,13,17,18,19. The pattern gains eight planes whenever dimension is multiplied by 16. This is not the ordinary Hurwitz-Radon bound, though both derive from Clifford structure. Odd n admits no uniform quartet of this type.

Normalize four planes to 0,∞,I,T, where T²+T+I=0. By the previous theorem, k additional banks exist precisely if binary matrices N_i satisfy

    N_i²=0, N_iN_j+N_jN_i=I (i≠j),
    TN_i+N_iT=N_i.

The last equation means N_i T=T² N_i, exactly F4-semilinearity. In particular the all-card geometry imposes a marked grading operator T, not only a Clifford representation.

## Even number of additional marks

Let k=2h. The nonsingular polar form of Q(a)=sum_{i<j}a_i a_j is the all-ones off-diagonal matrix. Choose a symplectic basis of F2^(2h). The corresponding linear combinations X_i,Y_i of N_j have

    X_i²=A_i I, Y_i²=B_i I, X_iY_i+Y_iX_i=I,
    A_i,B_i in {0,1};

different pairs commute. The two-generator algebra is M2(F2) in all four cases. For A=B=0 take X=E12,Y=E21; for exactly one square 1 add the other generator to the appropriate one; for A=B=1 take

    X=[[1,1],[0,1]], Y=[[1,0],[1,1]].

Direct verification gives the relations and four independent matrices 1,X,Y,XY. Every word reduces to their span. Therefore the complete even Clifford algebra is the tensor product of h matrix algebras M2(F2), namely M_(2^h)(F2). A nonzero unital module is its standard column module tensor a multiplicity space of dimension t; n=2^h t. This also proves necessity of the power-of-two divisibility without an external classification.

Define D=sum_i X_iY_i. One computes [D,X_i]=X_i, [D,Y_i]=Y_i (commutator equals anticommutator in char2). Moreover

    D²+D = sum_i A_i B_i I = Arf(Q) I.

Since T has the same commutator with every generator, T=D+S where S lies in the commutant, an arbitrary t-square binary matrix on the multiplicity factor. Then T²+T+I=0 is equivalent to

    S²+S=(1+Arf(Q)) I.

If Arf(Q)=1, S=0 works for every t. If Arf(Q)=0, S must have irreducible quadratic minimal polynomial x²+x+1 and t must be even; any even t works by repeating its 2-square companion. Hence for even k existence is equivalent to divisibility by 2^h when Arf=1, or 2^(h+1) when Arf=0.

The Arf sign is evaluated without searching symplectic bases. For one pair sum (-1)^Q over its four vectors is 2(-1)^(A_iB_i). Multiplying over orthogonal pairs gives the Gauss sum. Directly in the original coordinates,

    sum_{a} (-1)^Q(a)
      = sum_j binom(2h,j)(-1)^binom(j,2)
      = Re(1+i)^(2h) + Im(1+i)^(2h)
      = 2^h [cos(hπ/2)+sin(hπ/2)].

Thus Arf=0 for h≡0,1 mod4 and 1 for h≡2,3 mod4.

## Odd number: the hidden radical transport

Let k=2h+1 and first retain the nonsingular even subalgebra. Put Z=sum_{i=1}^{2h+1}N_i. The all-ones vector is the polar radical, so Z commutes with all first 2h generators, and Z²=h mod2. Conversely the last mark can be reconstructed as

    N_(2h+1)=Z+sum_{i=1}^{2h}N_i.

All its required relations hold precisely when Z is an operator on the same multiplicity factor satisfying

    Z²=(h mod2) I, SZ+ZS=Z.

If h is even take Z=0, so there is no additional dimensional cost. If h is odd, Z is invertible and conjugates S to S+I. When Arf=1, S is an idempotent; its 0 and 1 eigenspaces must have equal dimension, hence t even. Conversely choose t/2 copies of S=diag(0,1), Z=swap. When Arf=0, t was already even; view the multiplicity as F4^(t/2), choose S=multiplication by omega and Z=coordinate Frobenius, which has Z²=I and SZ+ZS=Z. These constructions prove sufficiency in every allowed dimension.

Combining both cases, the exact minimum admissible dimension for k additional marks is

| h mod 4 | k=2h | k=2h+1 |
|---|---:|---:|
| 0 | 2^(h+1) | 2^(h+1) |
| 1 | 2^(h+1) | 2^(h+1) |
| 2 | 2^h | 2^h |
| 3 | 2^h | 2^(h+1) |

Every positive multiple of the table entry is attainable by direct sums. This includes k=0 and k=1 at n=2. Maximizing k with the given s=v2(n) yields k=2s−1 for s≡0,1, k=2s+1 for s≡2, k=2s for s≡3; add the four normalized planes. Together with the preceding equivalence, this is a sharp upper and lower bound on the original geometric object.

## Explicit construction replay

For every k=1..13 I built the minimal-dimensional generators using binary symplectic elimination and tensor products, and checked all squares, every pair anticommutator and every commutator with T. Minimal dimensions:

    k: 1,2,3,4,5,6,7,8,9,10,11,12,13
    n: 2,4,4,4,4,8,16,32,32,64,64,64,64.

Independent reproducible algorithm:

    Q(v) = choose(popcount(v),2) mod 2
    polar(u,v) = Q(u xor v) xor Q(u) xor Q(v)
    basis = standard basis of F2^(2h)
    while basis nonempty:
       x = first basis element
       y = any element with polar(x,y)=1
       remove x,y; replace each remaining z by
           z + polar(z,y)*x + polar(z,x)*y
       record symplectic pair (x,y) and their Q-values
    take each corresponding X,Y in the explicit 2x2 list above
    insert each into its own tensor factor, identity elsewhere
    compute D = sum XY, and reconstruct standard N_j
      by solving the binary basis-change system
    tensor with multiplicity identity; add S in the multiplicity factor
    if k odd append Z+sum N_j
    check T*T+T+I==0, N_i*N_i==0,
          N_i*N_j+N_j*N_i==I, T*N_i+N_i*T==N_i.

Exact construction uses no search over candidate planes. The check is of actual generators, not just possible dimensions. To get the banks set R_i=T²(I+N_i).

## Archive connections and distinction

- [THM-2887 quaternionic Arf lift](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/01-canon/theorems/THM-2887-quaternionic-arf-lift-of-the-semantic-v4-and-global-carry-no-go.md): the same polar form with opposite square refinement switches the multiplicity cost exactly.
- [S90be 6174/Bott/Vitali atlas](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/04-computation/kaprekar_bott_vitali_s90be.py): a concrete octal period appears here after eight added legs, with a four-step 2-adic dimension clock. This is a proved finite Clifford capacity, not a proof by analogy with topological Bott periodicity.
- [Gauss odd-clock shared-bit Arf rule](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/gauss-odd-clock-shared-bit-unmarked-types-arf-rule.md): the marked radical creates one extra obstruction precisely when h≡3 mod4, rather than every odd leg.

The peer [dyadic Hurwitz module rigidity](https://github.com/eliottcassidy2000/math/commit/5bf3d52903f8921340bfa2f967394a53e2845d91) brings its own prime-power lift gate. This theorem is over F2 only and does not imply that a uniform bank of the maximal size lifts to Z/4 or Z, or that any absolute shtuka exists. In particular all ordinary partial spreads can have many more legs than this special all-card restriction.


## Complete named orbit count at every k and n

The same calculation gives more than capacity. For fixed names, the even Clifford representation is unique up to conjugacy, and its residual group is GL_t(F2), on the multiplicity factor. Thus classify S, and for odd k the pair (S,Z), by that group. Put a=Arf(Q), t=n/2^h (if noninteger the count is zero).

- k=2h, a=1: S idempotent, its rank 0..t is complete; exactly t+1 classes.
- k=2h, a=0: S has irreducible quadratic minimal polynomial; one class for even t and none otherwise.
- k=2h+1, h odd: exactly one class for even t, zero otherwise. If a=1, the involution Z swaps the equal 0 and 1 eigenspaces of S, and changing basis gives standard swap. If a=0, S equips the multiplicity space with F4 scalars and Z is a semilinear involution. The fixed vectors generate an F4-basis: for any vector v, both v+Zv and omega v + omega² Zv are fixed, and their F4-linear span contains v. Select an F4-basis among fixed vectors; then Z is coordinatewise Frobenius.
- k=2h+1, h even, a=0: one S type for even t. Z is a semilinear square-zero operator on F4^(t/2); rank is a complete invariant by the five-card square-zero argument. Exactly floor(t/4)+1 classes.
- k=2h+1, h even, a=1: write the idempotent S shores with dimensions b,t-b. Z exchanges shores by two maps with both compositions zero. Their two ranks r,s have r+s≤min(b,t-b). They are complete invariants: choose bases for their images inside the respective kernels and preimages in the other shore, obtaining r,s directed two-term blocks and remaining simple coordinates. Summing the possible ranks over b gives

    sum_{b=0}^t binom(min(b,t-b)+2,2)
       = 2 binom(u+2,3)+binom(u+2,2) for t=2u,
       = 2 binom(u+3,3) for t=2u+1.

All cases count named configurations with fixed ordered normalized quartet and ordered additional legs; there is no extra quotient by permutations of the names. In particular k=5,n=4 has h=2,a=1,t=1 and precisely two named classes, exchanged by odd permutations of the nine names, agreeing exactly with the preceding A9 orbit. This is the full tame uniform-card classification, not the general five-card wild classification.

