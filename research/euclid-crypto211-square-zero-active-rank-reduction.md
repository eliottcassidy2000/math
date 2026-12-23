# 211 follow-up — Exact square-zero quadratic jet reduction by isotropic singleton rank, depths four and five, six-site quartic census

Source [partition versus analytic rank](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank), tree 59500ac2c0a6482db75cc4eaada83b50dc644752. The earlier dedicated 211 session studied a one-parameter Smith-lattice transfer; this rotation revisit is a new result on square-zero Taylor defects. The source's Taylor proposition reparametrizes smooth components by formal inverse, then uses singular defect to control analytic rank of top derivatives; peeling and repeated descent eliminate logarithmic loss. Fermat [solved depth three and the large-r fixed-depth limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797994034811359). We obtain the exact general conditional reduction on the singleton rank, close depths 4 and 5, and compute the six-site quartic layer, which is not the entire six-depth defect. Source relevant TeX inspected; no independent formal build.

Three archive inputs: [branch-jet-tetrahedral-face-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-jet-tetrahedral-face-obstruction.md); [fixed-frame-witt-jet-gram-image-strata.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-frame-witt-jet-gram-image-strata.md); [square-zero-return-and-fixed-address-defect.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-zero-return-and-fixed-address-defect.md). Tetrahedral face obstruction asks whether overlap witnesses glue; Witt fixed-frame jets retain the Gram, square-zero return separates kernel and image. Here the exact active-coordinate reparametrization preserves the whole jet, not just its top form.

## General exact rank-conditioned reduction

Let F_q have characteristic 2, V symplectic dimension 2r, with quadratic Q polarizing to B. Work in R_d=F_q[e_1,...,e_d]/(e_i²). Let z=sum_{nonempty S} e_S u_S with independent uniform u_S in V. A radical quadratic component is irrelevant because squares of all augmentation-ideal elements vanish. At the singular origin the Taylor defect is -log_q Pr(Q(z)=0).

Let k=dim span of the singleton vectors u_i, conditional on their being mutually orthogonal (necessary from degree two). Put Z(j,s)=Pr(Q(z')=0) on R_j with 2s-dimensional symplectic carrier and all singleton coefficients zero (other coefficients uniform). Put A(d)=2^d-1-d-C(d,2), the number of monomials of degree >=3. Then the exact success probability conditional on any one isotropic singleton tuple of rank k is
  q^{-(A(d)-A(d-k))} Z(d-k,r-k).
This holds for every d,r,k, not only at large rank.

Proof: an invertible linear change of the e_i is an automorphism of R_d (char2), so normalize singleton tuple to u_i independent for i<=k, zero otherwise. This preserves the uniform distribution of higher-degree jets. Choose a symplectic hyperbolic basis extending the isotropic span. In that basis z has k hyperbolic pairs (x_i,y_i) and residual w in V' of dimension 2(r-k). Ignoring diagonal squares, Q(z)=sum x_i y_i + Q'(w). The linear part of x_i is e_i; the linear parts of y_i,w vanish. CONDITIONAL on all x_i (which are independent of y_i,w), change generators e_i→x_i for i<=k, keep e_i for i>k. Since all augmentation elements square to zero, and the resulting map is identity on the first associated graded layer, it is a filtered-ring automorphism. Its inverse sends x_i to e_i and preserves the uniform space of order>=2 elements for y_i,w. Thus we have exactly sum e_i y_i + Q'(w). The linear map of the y_i, each order>=2, surjects onto the monomials of degree>=3 meeting {1,...,k}, by selecting i∈S∩[k] and the explicit named coefficient e_(S\{i}) in y_i. Those monomials count A(d)-A(d-k); each has independent uniform read. The remaining constraints come ONLY from restricting all active e_i to zero, namely Q'(w) in the inactive R_(d-k) subring, with independent uniform higher jets. This proves the formula without assuming conditional independence that can fail in the original coordinates.

The probability of an isotropic rank-k singleton tuple is
 W(d,r,k)=q^(-2rd) I(r,k) product_(i<k)(q^d-q^i),
 I(r,k)=product_(i<k)(q^(2r-i)-q^i)/(q^k-q^i).
Count isotropic k-spaces by adjoining independent orthogonal vectors successively and dividing by the number of ordered bases, then count surjective coordinate maps. Total success = sum W times conditional formula. This is an exact reduction for all d; the only primitive singular sector is Z(j,s).

## Closed primitive sectors through five sites

Z(j,s)=1 for j<=3, since two disjoint subsets of size>=2 require support >=4. For j=4 the only quartic is a sum of three independent pairings of complementary size-two jets. For a nontrivial additive character, each pairing has mean q^(-2s), by averaging the second vector first, hence
 Z(4,s)=q^-1+(1-q^-1)q^(-6s).
For j=5 the five quartic conditions are indexed by four-subsets. Every nonzero scalar combination corresponds to a nonzero 4-form on five coordinates, a single GL5 orbit (dual vector under volume). In that orbit the same three pairings appear. Therefore the probability of all quartic coefficients vanishing is
 A5=q^-5 (1+(q^5-1)q^(-6s)).
The quintic coefficient is linear in triple jets conditional on pair jets, with one independent complementary triple for every pair. It vanishes with probability q^-1 unless all pair jets are zero, when it is certain and quartic conditions are automatic. Thus
 Z(5,s)=q^-6(1+(q^5-1)q^(-6s))+(1-q^-1)q^(-20s).
These formulas include s=0. Combining with general W gives complete depth 4 and 5 defects. At q=2, r=1,2,3 depth four defects 6.26868,9.17982,10.36089 (limit11); depth five 13.86556,20.84487,24.02104 (limit26). Top derivative is zero, but hidden constraints have genuine exact charge.

## First splitting of quartic Fourier types at six sites

For j=6 in the no-singleton sector, the quartic constraints are 15 coefficients. A dual 4-form corresponds under volume to an alternating bivector of rank 2m, m=0,1,2,3. Its contraction pairing on the 15 coordinates of Lambda² F_q⁶ has rank 0,6,10,14, respectively. Proof normalize the bivector to m matched pairs in three pairs of coordinates. The three within-pair basis vectors form an alternating 3×3 matrix of rank two for every m>0. Each cross-pair block of four coordinates has a nondegenerate complement pairing exactly when the remaining pair is active. Thus total 2+4m. A symplectic coordinate pair in the actual V' contributes Fourier factor q^(-rank), hence for s hyperbolic pairs factor q^(-s rank). The exact joint quartic-layer probability is
 q^-15 [1+sum_{m=1}^3 A(6,2m) q^(-s(4m+2))],
 A(6,2m)=[6 choose 2m]_q * |GL(2m,q)|/|Sp(2m,q)|.
Count alternating forms by radical and symplectic frame. At q=2 the exact multiplicities are 1,651,18228,13888 summing to32768. Five sites had one nonzero orbit; six has three. This is not merely an average-rank estimate. Quintic and sextic simultaneous constraints in this no-singleton sector remain next step; do not claim full depth6 solved.

Replay: fully enumerate all pair jets for d=4,5 at q=2,s=1: 4,096 and 1,048,576 possibilities, quartic-success counts 2080 and 48640, matching formulas. All 32,768 six-site scalar Fourier masks directly rank-tested with exact Boolean elimination, yielding the given census. Defect table:
```json
[
 {
  "q": 2,
  "r": 1,
  "def3": 2.476438043942987,
  "def4": 6.2686809689749365,
  "def5": 13.865563652184914
 },
 {
  "q": 2,
  "r": 2,
  "def3": 3.4744791909049306,
  "def4": 9.179819479088003,
  "def5": 20.84486554514107
 },
 {
  "q": 2,
  "r": 3,
  "def3": 3.8502131942277718,
  "def4": 10.360885436604901,
  "def5": 24.02103970940399
 },
 {
  "q": 2,
  "r": 4,
  "def3": 3.9610803410871895,
  "def4": 10.81450991523691,
  "def5": 25.300925593091545
 },
 {
  "q": 2,
  "r": 8,
  "def3": 3.9998459117738387,
  "def4": 10.999229713986677,
  "def5": 25.996591601615947
 },
 {
  "q": 4,
  "r": 1,
  "def3": 2.8412936931175654,
  "def4": 6.806504625229422,
  "def5": 14.678663878012497
 },
 {
  "q": 4,
  "r": 2,
  "def3": 3.8412870683115794,
  "def4": 9.798094534101034,
  "def5": 21.752900215928936
 },
 {
  "q": 4,
  "r": 3,
  "def3": 3.9889895131919295,
  "def4": 10.83233266414651,
  "def5": 24.787041586567646
 },
 {
  "q": 4,
  "r": 4,
  "def3": 3.9993068990381437,
  "def4": 10.988306405900886,
  "def5": 25.830076771575165
 },
 {
  "q": 4,
  "r": 8,
  "def3": 3.9999999894190363,
  "def4": 10.999999820123637,
  "def5": 25.99999707915599
 },
 {
  "q": 8,
  "r": 1,
  "def3": 2.9434627057985967,
  "def4": 6.936840783542969,
  "def5": 14.886729892272928
 },
 {
  "q": 8,
  "r": 2,
  "def3": 3.943462683499711,
  "def4": 9.93601961558923,
  "def5": 21.928475358461483
 },
 {
  "q": 8,
  "r": 3,
  "def3": 3.999063492373327,
  "def4": 10.942628536692919,
  "def5": 24.93508287983236
 },
 {
  "q": 8,
  "r": 4,
  "def3": 3.999985353033959,
  "def4": 10.999048873512425,
  "def5": 25.942524166617122
 },
 {
  "q": 8,
  "r": 8,
  "def3": 3.999999999999127,
  "def4": 10.999999999943254,
  "def5": 25.999999996361158
 }
]
```
Next 212.