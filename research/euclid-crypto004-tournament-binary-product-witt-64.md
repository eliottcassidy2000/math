# 004 — Exact binary tournament matrix-product fiber, Witt nullity census, and literal 8×8 / 64 ambiguity

Source [000004 matrix-product overview](https://github.com/anthropics/crypto-notes/tree/main/notes/000004-fast-frodokem), tree 64ca8696be4683533535c6996ef973d395b424b7. The source's general mathematical motif is multiplication of rectangular matrices. User has repeatedly asked for a structural dictionary from binary square matrices to tournament metagraph tilings, especially the 8×8/64 ambiguity. This session studies only ordinary binary tournament adjacency matrices and their abstract products; no cryptographic implementation, attack, arithmetic tuning or scheme claim.

Three atlas inputs: [sudoku-tournament-ghost-matrix-multiplication.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sudoku-tournament-ghost-matrix-multiplication.md); [tournament-common-commutator-and-projective-comparison-fiber.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-common-commutator-and-projective-comparison-fiber.md); [split-witt-six-mark-integral-bases-and-gauge-bit.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/split-witt-six-mark-integral-bases-and-gauge-bit.md). The Sudoku 64-matrix bank distinguishes edit and product actions; the shared commutator card retains named return information; the split-Witt six-mark bank prices six pair coordinates. Here SIX pair bits arise literally as the maximal product ambiguity in an eight-site tournament, rather than only a numerical echo. Peer [one-side common margin] work likewise emphasizes retaining labeled matrix data; this is not a score feasibility criterion.

## Product fibers and exact repair

Let A,B be n×n tournament adjacency matrices over F2, so diagonal zero and A+A^T=J+I, likewise B. Fix A and a valid product AB. Write K=ker A, dimension k. Every other tournament B' yielding the same product differs by X=B'-B, which is symmetric with zero diagonal (alternating in char2) and whose image lies in K. Conversely every such X is a valid difference. If U is a basis matrix of K (n×k), then the difference is uniquely X=U M U^T with M arbitrary k×k alternating. Indeed choose any left inverse L of U; image condition and symmetry give X=U (LXL^T) U^T, and M is alternating because X is. So EVERY nonempty AB fiber has precisely 2^C(k,2) elements, canonically the alternating tensor space Lambda²K in a chosen frame. This is an exact structural product dictionary, not just a bit-count bound.

Retain BA as well: X A^T=0 by transposition of A X=0, hence
 X A = X(J+I+A^T)=X+(X1)1^T.
Thus from the change in BA, its diagonal reveals X1, subtract the row-constant term and recover X completely. Therefore the pair (AB,BA) recovers B uniquely for every tournament A, even singular. More economically, reading entire named rows of BA recovers the corresponding rows of X by subtracting their diagonal; after reading rows R the remaining difference space is Lambda²(K∩{x_R=0}), with dimension C(k-rank projection_R K,2). Exactly k−1 appropriately chosen rows suffice for k>=1 (none if k<=1); fewer cannot kill the wedge. If only diagonal BA is read, contraction by the all-ones functional on K gives k−1 independent bits when that functional is nonzero, otherwise none. This derives a geometric distinction among ordinary product, reverse product, diagonal and off-diagonal observations in the matrix-halves language.

## Exact maximal nullity and entire distribution

For all tournament A, x^T A x=Q(x)=C(wt(x),2) mod2, independent of orientation. Polar form of Q is J+I. Thus K is totally singular: Q vanishes on every vector in K. Conversely every totally singular subspace K can be contained in the kernel of some tournament adjacency A. Start with any A0, seek alternating X such that X u=A0 u for u∈K. As a bilinear form prescribe X(v,u)=v^T A0 u on all v and u∈K. This is consistent with symmetry and zero diagonal on K exactly because Q|K=0 and its polar vanishes there. Choose a complementary basis and fill the free alternating block arbitrarily. Every such A=A0+X is a tournament and vanishes on K. The number is exactly 2^C(n-k,2) independent of which K. Hence max nullity equals maximum totally singular dimension of Q.

Compute from n mod 8:
 0: n/2; 1: (n+1)/2; 2: n/2; 3: (n-1)/2;
 4: n/2-1; 5: (n-1)/2; 6: n/2-1; 7: (n-1)/2.
Proof: Gauss sum sum_x (-1)^Q(x)=Re(1+i)^n+Im(1+i)^n. If n even, polar J+I nondegenerate; sign positive for n≡0,2 mod8, negative for 4,6. Hyperbolic splitting of a nonzero singular vector (choose polar partner, adjust partner by vector to make singular) reduces dimension by2 without changing the sign; final two-dimensional anisotropic plane has negative sign, hyperbolic plus. This yields maximal singular dimension n/2 in plus type, n/2-1 in minus. If n odd radical span1 has Q(1)=C(n,2) mod2. At n≡1 mod4 it is singular and quotient sign positive for n≡1 mod8, negative for5; add one radical dimension. At n≡3 mod4 the radical is anisotropic; singular subspaces project injectively onto polar-isotropic quotient subspaces, and every such quotient admits a unique singular lift (adjust by radical using the linear Q discrepancy). Maximum half the quotient dimension. This proves table without using tournament counting.

We can also READ every nullity count without enumerating tournaments. Let S_k count totally singular k-spaces, a_j count labeled tournament matrices of exact kernel dimension j. Counting the above constraints two ways gives
 sum_(j>=k) a_j [j choose k]_2=S_k 2^C(n-k,2).
Descending inversion determines all a_j. For even n=2m with sign epsilon∈{±1}, S_k is ordered basis count / |GL_k(F2)|:
 S_k = product_(i=0..k-1) [2^i (2^(2(m-i)-1)+epsilon 2^(m-i-1)-1)/(2^k-2^i)]
within the admissible maximal dimension, zero outside it. At each step count nonzero singular vectors in the nondegenerate hyperbolic quotient and their 2^i lifts. For odd singular radical use S_k= Sbar_(k-1)+2^k Sbar_k (contains radical or graph of arbitrary functional over singular quotient). For odd anisotropic radical the polar-isotropic count is product_(i<k)(2^(2m-i)-2^i)/(2^k-2^i), by independent orthogonal vector choices and unique singular lift. Take S_0=1. Exact replay with all tournament matrices through n6 matches inversion.

## Literal 64 at n=8

At n8 plus type, maximum kernel dimension4; exactly 270 maximal singular 4-spaces, each has exactly 2^C(4,2)=64 tournaments killing it, so 17,280 labeled adjacency matrices have rank4. EVERY such A has precisely 64 different B in each nonempty left-product fiber. Moreover the fiber is naturally six independent bits (the six pair coordinates of a four-dimensional kernel frame), matching the triangle of a K4 orientation and the size-5 marked tiling bit count in the older atlas. This is a precise 8×8→64 product ambiguity; no unmarked isomorphism of the 64 tiling bank is claimed. For the explicit A row masks
 [90,204,153,0,170,15,60,105],
 K has basis [15,51,85,255], the familiar doubly-even 8-coordinate code, and rank exactly4 by direct elimination (all 16 kernel masks verified). At n9 the singular radical adds one more kernel dimension: maximal left-product fiber jumps to 1024, precisely ten pair bits of a five-dimensional kernel frame. The n8/n9 distinction is driven by the Witt radical, not ad hoc numerology.

Exact labeled histograms and maximal kernel/fiber counts n<=16:
```json
[
 {
  "n": 1,
  "k": 1,
  "maxKernels": "1",
  "maxTournaments": "1",
  "fiber": "1",
  "hist": [
   "0",
   "1"
  ]
 },
 {
  "n": 2,
  "k": 1,
  "maxKernels": "2",
  "maxTournaments": "2",
  "fiber": "1",
  "hist": [
   "0",
   "2"
  ]
 },
 {
  "n": 3,
  "k": 1,
  "maxKernels": "3",
  "maxTournaments": "6",
  "fiber": "1",
  "hist": [
   "2",
   "6"
  ]
 },
 {
  "n": 4,
  "k": 1,
  "maxKernels": "5",
  "maxTournaments": "40",
  "fiber": "1",
  "hist": [
   "24",
   "40"
  ]
 },
 {
  "n": 5,
  "k": 2,
  "maxKernels": "5",
  "maxTournaments": "40",
  "fiber": "2",
  "hist": [
   "400",
   "584",
   "40"
  ]
 },
 {
  "n": 6,
  "k": 2,
  "maxKernels": "45",
  "maxTournaments": "2880",
  "fiber": "2",
  "hist": [
   "10880",
   "19008",
   "2880"
  ]
 },
 {
  "n": 7,
  "k": 3,
  "maxKernels": "135",
  "maxTournaments": "8640",
  "fiber": "8",
  "hist": [
   "608768",
   "1217664",
   "262080",
   "8640"
  ]
 },
 {
  "n": 8,
  "k": 4,
  "maxKernels": "270",
  "maxTournaments": "17280",
  "fiber": "64",
  "hist": [
   "73056256",
   "155243520",
   "38304000",
   "1814400",
   "17280"
  ]
 },
 {
  "n": 9,
  "k": 5,
  "maxKernels": "270",
  "maxTournaments": "17280",
  "fiber": "1024",
  "hist": [
   "18702336000",
   "39669415936",
   "9851397120",
   "490348800",
   "5961600",
   "17280"
  ]
 },
 {
  "n": 10,
  "k": 5,
  "maxKernels": "4590",
  "maxTournaments": "4700160",
  "fiber": "1024",
  "hist": [
   "9856132055040",
   "20328272494592",
   "4782619607040",
   "215157657600",
   "2185574400",
   "4700160"
  ]
 },
 {
  "n": 11,
  "k": 5,
  "maxKernels": "75735",
  "maxTournaments": "2481684480",
  "fiber": "1024",
  "hist": [
   "10408075483676672",
   "20816150969450496",
   "4616776537866240",
   "186227257835520",
   "1564288450560",
   "2481684480"
  ]
 },
 {
  "n": 12,
  "k": 5,
  "maxKernels": "1640925",
  "maxTournaments": "3441269145600",
  "fiber": "1024",
  "hist": [
   "21648797007121219584",
   "42621069107837009920",
   "9165972864761856000",
   "348509561998540800",
   "2624311850434560",
   "3441269145600"
  ]
 },
 {
  "n": 13,
  "k": 6,
  "maxKernels": "1640925",
  "maxTournaments": "3441269145600",
  "fiber": "32768",
  "hist": [
   "88673472541237234892800",
   "174554250268555832459264",
   "37558482893796404101120",
   "1434175178215627161600",
   "11057408781267763200",
   "16609629658152960",
   "3441269145600"
  ]
 },
 {
  "n": 14,
  "k": 6,
  "maxKernels": "211679325",
  "maxTournaments": "56822236132147200",
  "fiber": "32768",
  "hist": [
   "720649311342639474739773440",
   "1430038477195550070247784448",
   "312742721431736856021565440",
   "12347251815597655405363200",
   "102137022410265722880000",
   "179706003991528734720",
   "56822236132147200"
  ]
 },
 {
  "n": 15,
  "k": 7,
  "maxKernels": "635037975",
  "maxTournaments": "170466708396441600",
  "fiber": "2097152",
  "hist": [
   "11714875205185946738419803619328",
   "23429750410371893485635700260864",
   "5205975629648333859503462154240",
   "212333150763638602010323845120",
   "1880952326093852509124689920",
   "3857181508573945669877760",
   "1825755269162021683200",
   "170466708396441600"
  ]
 },
 {
  "n": 16,
  "k": 8,
  "maxKernels": "1270075950",
  "maxTournaments": "340933416792883200",
  "fiber": "268435456",
  "hist": [
   "382373526697269301614079984172793856",
   "767734346571861019645894068315095040",
   "171930132155235115801685495119872000",
   "7124645672757178271590926149222400",
   "65201423315923015099597958676480",
   "143185473151177408726538649600",
   "78993141908412007710720000",
   "11041128702837522432000",
   "340933416792883200"
  ]
 }
]
```
No claim about general integer matrix products, unmarked tournament relabeling or Chan–Pak. Next 005.