# Exact collision spectrum and fast entropy brackets for weighted fold banks

This extends [Shannon’s one-carry entropy brackets](https://github.com/eliottcassidy2000/math/commit/738421ca11b5114fd06ae419eeda6a75bf1e8903) and separates weighted measures even when the [difference supports](https://github.com/eliottcassidy2000/math/commit/4c8dd671a6ac5d91aa3e0a0a7f22c86db16bfb1e) coincide. Write A={0,2,3,4,5,7}, B={0,2,5,7}, C={0,7}. For a given alphabet S, use independent uniform digits in S and subtract two samples. Let q_(S,n) be the mass vector of length-n octadic cylinders of this difference modulo one. No inference about the prime tape is made.

## One two-state transfer computes cross-collisions

At each scale pair the alphabets S,T. Let w_j count the ordered quadruples whose signed difference of differences is j. The raw signed digit is between −14 and 14. For a collision modulo 8^n, begin from the difference of the two incoming tail carries, then proceed from the least significant digit of the block toward the most significant. At a digit the necessary condition is c+j=8c', and c,c'∈{−1,0,1}. No restriction is needed on the final carry (congruence modulo 8^n). Symmetry w_j=w_(-j) means states ±1 can be identified. In the order 0, |1| the matrix is

    M(S,T) = [[w_0, 2w_8], [w_1, w_7+w_9]] / (|S||T|)^2.

As each incoming tail carry is independently fair on {−1,0}, the initial absolute-carry law is (1/2,1/2). In particular the exact cross-collision is

    <q_(S,n),q_(T,n)> = (1/2,1/2) M(S_n,T_n) … M(S_1,T_1) (1,1)^t.

This includes different order itineraries at each scale and is a killed two-state carry clock. With no infinite tail, start at (1,0) instead. The [replay](https://github.com/eliottcassidy2000/math/commit/a02ff6da25295445bfbc3e5e77c5ba3e952bc709) checks the formula against direct BigInt convolution in 480 mixed cases.

| Pair | Integer matrix | Denominator | Leading eigenvalue | −log_8(eigenvalue) |
|---|---|---:|---:|---:|
| A,A | [[122,44],[104,56]] | 1296 | 0.1267486067 | 0.9933194022 |
| B,B | [[36,8],[4,20]] | 256 | 0.1476482772 | 0.9199211906 |
| A,B | [[56,22],[34,34]] | 576 | 0.1293034825 | 0.9837223210 |
| C,C | [[6,0],[0,4]] | 16 | 0.375 | 0.4716791664 |

For self-pairs the last column is the exact correlation dimension, with eigenvalues given by the quadratic formula (unchanged on the real line, since folding at the integer boundary can change the collision sum by at most a factor of two). This is not information dimension. For the two equal-support banks the normalized cross-collision decays exponentially: its nth root tends to 0.9452015671…, exactly ρ_AB/√(ρ_AAρ_BB), strictly below one. Thus equality of support does not even imply comparable profiles in this normalized squared-mass comparison. A zero-density set of B substitutions in the A itinerary, or vice versa, leaves the self-collision exponent unchanged: the two positive self-transfer matrices are entrywise comparable by fixed constants, so m altered factors cost at most a fixed factor to the power m.

## Improve entropy convergence from block averages to one-step brackets

Let p_n be the n-digit mass law with a fixed incoming carry and q_n its fair-carry mixture, as in the previous calculation. Read the digit process in reverse, starting from the incoming carry C_0. It is stationary, because the true incoming carry is determined by an independent infinite digit tail. Write h for its entropy rate. Then

    H(p_(n+1)) − H(p_n) ≤ h ≤ H(q_(n+1)) − H(q_n).

The upper endpoint is next digit entropy given n already observed reversed digits. The lower endpoint additionally conditions on the carry C_0. This carry makes the earlier observed history irrelevant to subsequent emissions conditional on the observed block; hence conditioning on the entire history cannot reduce entropy below the marked lower endpoint. For a fixed C_0, the block is just p_n shifted modulo 8^n, so its entropy is identical at either starting carry. This proves the displayed exact inequalities without replacing conditional probabilities by independent ones.

There is also an exponential uniform-in-n error certificate for each fixed alphabet. Use the unnormalized 2×2 emission matrices N_a on states −1,0 with N_a(c,c')=number of raw digits D giving D+c=a+8c'. For a specific n-digit output word form W as the product of its matrices, and write s_0,s_1 for its row sums. Its probability is (s_0+s_1)/(2|S|^(2n)). Condition on that word; the total variation distance between (C_0,C_n) and the product of their conditional marginals is 2|det W|/(s_0+s_1)^2. This follows directly by comparing the off-diagonal residuals of a normalized 2×2 table with its independent table. Since s_0+s_1≥2√|det W|, the expected distance is at most

    ε_n = (1/2) (Σ_a √|det N_a| / |S|²)^n.

By the binary entropy continuity inequality, the mean conditional mutual information between the two endpoint carries is at most H_binary(ε_n). Data processing bounds the gain from using C_0 to predict the next emitted digit by this same quantity. For A the base is 2(√6+2+√8+√2)/36<0.49; for B it is (8+2√2)/16<0.68. In particular the entropy brackets converge exponentially, not just at the guaranteed 1/n rate from the standalone carry bound.

With H(p_7)−H(p_6) and H(q_7)−H(q_6), dividing by log 8 gives bounds approximately (0.9967910031, 0.9967910038) for A and (0.9556457194, 0.9578903545) for B. The safely rounded brackets are (0.996790,0.996792) and (0.955644,0.957892). The replay accumulates digit counts exactly at these depths (integers below 2^53). For the numerical log it rescales to [1,2] and uses the first 18 terms of 2·atanh((x−1)/(x+1)); the omitted tail is bounded by 2·(1/3)^37/[37(1−1/9)]. The binary64 rounding error of the positive entropy sum with at most 8^7 terms is bounded by 10^−7 after taking the differences, smaller than the displayed outward rounding. The entropy-to-measure-dimension step is that of the preceding stationary ergodic calculation.

**Archive transfers.** The [signed Hamilton forests](https://github.com/eliottcassidy2000/math/commit/a01616069cbd8df6f9c078af07a54e3735ef8218) separate a marked overlap statistic from a shared mean; the cross-collision has that role here. The [wild Tate splice](https://github.com/eliottcassidy2000/math/commit/481975c026a2f2cb0acf4b40bd54b5866a958c7e) isolates one blind bit and tests what changes when it is marked; here the bit is carry C_0 and determinants quantify exactly how it stops influencing later reads. The [cut-and-project discussion](https://github.com/eliottcassidy2000/math/commit/8c85fbb5ab16a90872e2fb9cb498fa6a8af92ec4) motivates keeping separate the geometric support and its inherited weights. These are method analogies, not identifications with arithmetic primes.
