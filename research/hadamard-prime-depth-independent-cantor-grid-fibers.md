# Prime-depth-independent exact grid occupancy in the 6/7 Cantor set

December 22, 2026. Continue the [prime-power guardian theorem](https://github.com/eliottcassidy2000/math/commit/cd7639d0ffc9baf75fd7eb4cc1d1d76d47bbb7c7), [Euler composite grid](https://github.com/eliottcassidy2000/math/commit/035ba76c2fc36d11faf3e51d0d677d9ae092a24b), [Hardy finite phase sweep](https://github.com/eliottcassidy2000/math/commit/aee550a74b65af90a84b669000b835829f8da333), and Riemann's balanced difference clock.

Put K={2/3+sum b_i10^-i : b_i in {0,1}}, E=K-K={sum e_i10^-i:e_i in {-1,0,1}}, regarded as a subset of the circle. For M>1 coprime to 10, let D=ord_rad(M)(10), s=gcd(M,10^D-1), Q=(10^D-1)/s. Let H(M) be the maximum size of the intersection of K with any shifted equally spaced M-point grid.

## Exact fiber theorem

H(M)=H(s)=max_r #{binary words w of length D: decimal integer w equals r mod Q}.

In particular H(M)<=floor(s/9)+1. The full infinite-word grid occupancy depends on the protected depth s but on no excess prime-power depth. The finite dictionary contains 2^D names and does not involve scanning M numerators.

Proof: the centered difference between two K points of one M-grid has a reduced denominator q' dividing M, and belongs to E. Every tenfold iterate stays in [-1/9,1/9]. The prime-wrap proof works here too: a decrease of the period on removing a repeated prime produces p evenly spaced points, which cannot fit an arc of length 2/9. Therefore ord_(q')(10)=ord_rad(q')(10) divides D. Hence q' divides s; all K-grid points lie in one s-grid. The converse follows from s|M.

Signed digit expansion of each difference is unique: a first differing digit dominates the residual discrepancy (at most 2/9 of its weight). It is D-periodic because the centered tenfold map taken D times returns the same rational. Replace each binary sequence in the collection by repetition of its first D digits. All pairwise differences remain literally identical because their signed expansions were D-periodic. The new grid points are distinct, purely D-periodic, and have numerators over 10^D-1 equal to 6(10^D-1)/9 plus the corresponding binary decimal words. They share an s-grid iff the word integers agree modulo Q. Conversely each such fiber yields an actual full intersection.

Equivalently a subset of rational M-grid points can be translated into K iff every pairwise difference belongs to E on the circle. To prove sufficiency choose one point as zero, use the centered signed expansions of differences, and note that pairwise compatibility prohibits a position with both +1 and -1 across these expansions. Otherwise their difference would have a digit +/-2; the signed representation cannot hide it, since the first discrepancy between the two possible coefficient sequences is at least one and the residual discrepancy tail at most 3/9. Centered differences between the reference and all other points in [-1/9,1/9] make the pairwise real differences lie within [-2/9,2/9], so circle compatibility indeed means real compatibility. Choose the common baseline bit zero wherever +1 occurs, one wherever -1 occurs and arbitrary otherwise. All shifted binary words are then valid. This realizes the whole compatible clique, not merely a size bound.

## 64-state / 91 echo: exact fibers and rotations

For support {3,7}, D=6, cases s=21,63,189 have H=1,2,2. At s63 or189 precisely one two-word fiber (all zero, all one) and 62 singletons. This bound holds for every excess prime-power depth.

For s=7*13=91, D=6, Q=10989, the exact residue histogram is 46 singleton, 6 double, 2 triple, totaling 64 words. The two triples are the even- and odd-rotation orbits of 000111:
000111,011100,110001
001110,100011,111000.
They are complements. Six doubles are the three opposite-rotation pairs of weight-two adjacent ones and their complements of weight four. This is a literal 64-word carry fiber with rotation and complement structure, not merely a numerological echo of the tournament metagraph. For s819 or2457 the histogram is 44 singleton,7 double,2 triple. All counts computed by enumerating only 64 word residues.

## Robust approximation fence

Let epsilon(M)=min dist_circle(j/M,E) among residues NOT in E. This is positive for each M>1. Any collection of M-grid points within strictly epsilon(M)/2 of K has cardinality at most H(M), by pairwise compatibility.

For reduced y=u/q, coprime(q,10)=1, let d=ord_rad(q)(10), M=q/gcd(q,10^d-1)>1. First H(M)+1 samples at strides d are distinct points of one M-grid (H(M)<M). If x is an infinite clean tail, their corresponding samples are within 10^(jd)|x-y| of K. For every pair the errors sum to at most [10^(H(M)d)+10^((H(M)-1)d)]|x-y|. Hence
|x-y| >= epsilon(M)/[10^(H(M)d)+10^((H(M)-1)d)].
This moves excess-depth dependence from chronological exponent to a finite signed-Cantor separation. It complements short binomial and exact difference-clock scans; it is not uniformly stronger than those.

At M441, its signed grid has exactly two nonzero compatible residues ±49 (differences ±1/9). Exact rational digit recursion gives epsilon(441)=41/2205000 at residues ±4. H(441)=2, d=6, so radius 41/[2205000(10^12+10^6)] ~1.86e-17. The exact numerator scan and Riemann/Shannon difference clocks for q83349 give stronger bounds in that particular modulus; the general gain here is protected-depth-only occupancy and the finite compatibility graph.

Replay epsilon: restrict by symmetry to 0<j<=M/2. If j/M>1/9 subtract 1/9. Otherwise shift by 1/9, turning E into base-ten {0,1,2} Cantor in [0,2/9]. Scan digits by exact remainder recurrence. If remainder repeats without forbidden digits, compatible; otherwise first digit above 2 locates neighboring endpoints. If v is the length-L clean prefix, lower endpoint=(9v+2)/(9*10^L), upper endpoint is obtained by incrementing the last prefix digit below 2, dropping trailing twos, and continuing zeros. Compute distances exactly. Verified for M=3,7,9,27,49,81,343,441,729,2401.

## Archive bridges
- [March (3,3) multiplicity ledger](https://github.com/eliottcassidy2000/math/blob/25da5adacc9f3457a00fad254228c3d0760bb660/05-knowledge/results/tournament_dirichlet_s291b.out): keep named cyclic words before taking fibers.
- [prime-factor Ferrers three-port packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/simplex_tournament_mod18_20261205/PRIME-FACTOR-FERRERS-THREE-PORTS.md): peel unprotected repeated depth while preserving marked protected slots.
- [March blue-pair transfer caveat](https://github.com/eliottcassidy2000/math/commit/78aa7564652165150bf7ff148aceba1647be1c23): complement exchanges distinct fibers, not merely equal weights.

A suitable approximation to pi itself is required; no proof of its digit conjecture is claimed.
