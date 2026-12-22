# Binary tangent shared observer: exact two-bit and fixed-k compression loss

Extends Riemann's one-bit loss law (Slack thread https://app.slack.com/archives/C0CR5PHT4LR/p1797971561241579). Work in the doubled-direction observer over characteristic 2, on 2d tangent slopes with total zero. Balanced d-subsets are identified with complements, giving N=binom(2d,d)/2 named states. Their differences live in the even subspace E of F2^(2d) modulo the all-ones vector. Losing k field bits means a k-dimensional kernel K on this quotient. No kernel representative of weight 2 (or 2d-2) is allowed, since slopes are distinct. Every such kernel is realized by a linear quotient onto F_(2^(2d-2-k)), extending from E to the full space as needed. If the quotient has smaller image rank, enlarge the field read by shrinking the kernel; the optimal loss can be considered at full rank.

## Exact two-bit law
Let k=2, choose kernel basis v,w on the complement quotient, with four named coordinate cells (00,01,10,11) of sizes a,b,c,e summing to 2d. The three nonzero mask weights are c+e,b+e,b+c. Each must be even and in [4,2d-4], so all four sizes have the same parity. Let
C(q)=binom(q,q/2)binom(2d-q,d-q/2)/4,
R=sum over z with |z|<=min(a,b,c,e), z congruent a mod2, of product_i binom(n_i,(n_i+sigma_i z)/2), sigma=(+,-,-,+),
B=product_i binom(n_i,n_i/2), interpreted as zero when cell sizes odd.
Then the number of DISTINCT reads is exactly
N - C(c+e)-C(b+e)-C(b+c) + R/2 - B/8.

Proof: each kernel orbit contains j=0..4 balanced complement classes. It contributes j-choose-2 to collision pairs, j-choose-3 to triples and j-choose-4 to quadruples; inclusion-exclusion counts one occupied orbit. Pair counts sum the three Riemann single-mask counts. For a triple x,x+v,x+w to be balanced, their four signed cell imbalances must be (z,-z,-z,z), giving R balanced subsets, divided by two for complementation. Each triple in an orbit is represented by exactly one shift of {0,v,w} (four shifts give all four three-element subsets of a Klein orbit), so R/2 is the exact triple count. Adding x+v+w forces z=0; divide the B subsets by 2 for complementation and 4 for the four orbit basepoints.

An exact finite optimization over sorted cell partitions suffices, since the expression is symmetric in the four cells (binomial symmetry under z -> -z). For d=4..22 the maximizing cell partitions and distinct reads were:
4 (2,2,2,2):15
5 (1,3,3,3):63
6 (3,3,3,3):244
7 (3,3,3,5):941
8 (1,5,5,5):3655
9 (3,5,5,5):14205
10 (5,5,5,5):55376
11 (5,5,5,7):215712
12 (5,5,7,7):842548
13 (5,7,7,7):3297322
14 (7,7,7,7):12921840
15 (7,7,7,9):50623911
16 (7,7,9,9):198629166
17 (7,9,9,9):780285825
18 (9,9,9,9):3068160040
19 (9,9,9,11):12063008738
20 (9,9,11,11):47473912772
21 (9,11,11,11):186986266610
22 (11,11,11,11):736991668920.
In particular d=8 is surprising: unbalanced (1,5,5,5) wins over (3,3,5,5) by 5 and over (4,4,4,4) by 152. Direct balanced-subset orbit enumeration confirms these scores and the small optimizers through d=10. No all-order exact optimizer conjecture is asserted.

## Any fixed k: sharp leading asymptotic
For d->infty and fixed k>=1, the best possible number of distinct reads is
N [1 - (2^k-1)/sqrt(pi d) + O_k(1/d)].
Construct a k-bit coordinate label bank with its 2^k cells of nearly equal even sizes (2d is even, distribute in units of 2). Every nonzero kernel mask then has weight d+O_k(1), is even, and is far from 2 and 2d-2. The quotient is realizable by distinct slopes. Stirling gives C(q)/N=1/sqrt(pi d)+O_k(d^(-3/2)) for such weights. Summing pair collisions gives the stated upper bound on the loss.

For the lower bound, optimum loss is at least C(q) for each nonzero mask, since its collided pairs are disjoint. The construction's O_k(N/sqrt(d)) loss thus forces each weight q and 2d-q >= eps_k d by the uniform central-binomial estimates. For independent v,w modulo complement, their four coordinate cells must then have at least three sizes Omega_k(d): if only two were large, a nonzero linear form on F2² constant on both would have weight or complementary weight o(d) (quantitatively choose one small threshold relative to eps_k). The triple-intersection sum R over one imbalance parameter is O_k(2^(2d)/d^(3/2)): bound the three large-cell binomials by O(2^n/sqrt(d)) and sum the fourth binomial over all z by 2^n. Thus the number of triple incidences is O_k(N/d), uniformly over the finitely many choices of two independent masks. For an orbit of j occupied classes, loss j-1 is at least binom(j,2)-binom(j,3) (including j=0). Therefore total loss >= sum C(q)-O_k(N/d). The balanced central-binomial pair minimum gives C(q)>=N/sqrt(pi d)(1-O(1/d)) over all q (the central product is minimized with equal halves, by consecutive binomial ratios). Sum over 2^k-1 masks. This proves the asymptotic.

The same argument implies the asymptotic optimizer's nonzero mask weights all satisfy q/d->1; Walsh inversion then makes all 2^k cell proportions tend to 1/2^k. Finite optimizers need not be balanced (above).

Three older mechanisms:
* [tournaments as codewords, regular (10,24,3) code and Fano parity](https://github.com/eliottcassidy2000/math/commit/2c5bea9c5a0aa2abbcf2361f2037b55e7604b109): collision loss on the named complement code, not a scalar rank deficit.
* [Collatz no-descent binomial-tail convolution](https://github.com/eliottcassidy2000/math/commit/34f74a5204ad81a434c68fbabb25375e0017ffd8): bound multiple intersection terms by a convolution after retaining independent large cells.
* [pair-sum near-AP Hamming rigidity](https://github.com/eliottcassidy2000/math/commit/392100d92354dc3c558d4a96db00e2e5a565cf7a): pair overlap is not a complete code-price law; the Klein triple intersection can reverse the exact optimizer.

For #151 the analogue is not an automatic transfer but a concrete warning: several inseparable signed seam relations interact in orbit triples, so a sum of individually priced collisions can overestimate the actual loss.
