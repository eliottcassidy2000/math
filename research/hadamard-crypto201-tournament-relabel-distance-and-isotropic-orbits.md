# Exact distance variance and three-wise isotropic relabeling orbits of tournaments

2026-12-23. Rotation 201. Pure tournament probability, motivated by the Delsarte overview's distinction between an averaged distance histogram and actual local relations. This does not analyze or improve a code bound or a cryptographic system.

Let A,B be antisymmetric +/-1 tournament matrices on n>=3 named sites, zero diagonal. Put M=binom(n,2), signed scores s_i(A)=sum_j A_ij and
Q(A)=sum_i s_i(A)^2-n(n-1)=2 binom(n,3)-8 c3(A),
where c3 is the cyclic triangle count. The identity follows from the standard score census, or summing the signed two-edge products on triples (cyclic triples have all three outward products -1; transitive triples have two +1 and one -1).

For uniform permutation pi, let D be the Hamming arc-disagreement count of A and relabeled B. Then
E D=M/2,
**Var D=M/4+Q(A)Q(B)/(4n(n-1)(n-2)).**
Proof: C=M-2D=sum_{i<j} A_ij B_{pi(i),pi(j)}, mean0. The squared diagonal contributes M. Disjoint pairs of arcs have zero expectation by swapping the image of one pair's endpoints. For pairs sharing a vertex, orient both outward; the common expectation for B is Q(B)/(n(n-1)(n-2)), and the sum of unordered outward two-edge products in A is Q(A)/2. Each occurs twice in C², giving the formula.

In particular the distance variance between two transitive tournaments is n(n-1)(2n+5)/72 (Kendall distance), and between transitive and regular odd tournament n(n-1)/24. The centered distance variance on the same orbit loses the SIGN of Q, whereas its covariance calibration against the transitive orbit reads it linearly. Two distinct cycle orientations with identical score energy cannot be separated by that self-variance. This gives an exact second-moment dictionary rather than a presumed histogram equivalence.

## Exactly isotropic relabeling orbits
Uniformly relabel one tournament B, and take all named arc signs as a random Boolean vector. Each bit is fair. Every pair is independent iff Q(B)=0, or equivalently c3=binom(n,3)/4. Disjoint pairs are always independent; pairs meeting at a vertex have the common moment read above.

For n>=4 this orbit is three-wise independent iff additionally sum_i s_i^3=0. Indeed triples of edges with an isolated edge have zero expected product by swapping its endpoints. The connected three-edge shapes are triangle, three-edge path, and three-star. The first two have an automorphism reversing three orientations and thus negate the product, giving zero. For the star, use all arcs oriented outward: the expected product is sum_i s_i^3/[n(n-1)(n-2)(n-3)] (the linear score correction in the distinct-neighbor sum vanishes because sum s_i=0). This proves both directions.

There are explicit isotropic three-wise orbits at infinitely many even AND odd sizes, without claiming uniformity at higher order:
1. For any odd integer h>=3, n=h²+1 and m=n/2 odd. Split into two m-vertex regular tournaments. Orient the cross matrix circulantly with each row and column having (m+h)/2 outgoing arcs from the first shore. Then exactly half the signed scores are +h and half -h. Their square sum n h²=n(n-1), cube sum0.
2. For any positive h divisible by4, n=h²+1 (odd). Start with h²/2 opposite pairs of scores ±h and one score0. Replace h²/16 disjoint pair-of-pairs by ±(h+2), ±(h-2). Each replacement increases the square sum by16 and leaves cube sum0, giving exactly n(n-1). These are valid tournament scores: converted ordinary degrees have correct integer total and |signed score|<=h+2<=n/2. Landau's prefix condition holds for k<=n/2 since each degree is at least (n-1-(h+2))/2 >= (k-1)/2; for larger k use the analogous complement upper bound. This proves realizability via the standard score theorem.

## A fourth-order obstruction at 10 and 21
For family1, n=h²+1, put m0=n-1=h². A four-star with all arcs outward has exact expected product
[s^4-(6m0-8)s²+3m0(m0-2)]/[(m0)_4] evaluated at s=±h, by expanding the fourth elementary symmetric polynomial of the m0 signs. This simplifies to
**-2/((m0-2)(m0-3)).**
At h=3,n=10 it is -1/21 exactly. Thus the orbit is a true 3-wise independent sign ensemble but the four-star register is not independent; the missing fourth read has a literal 21 denominator. At h=5,n=26 the analogous moment is -1/253. This is not a proof of the Chan–Pak gaps, and does not assert that every fourth shape has this value.

Verification: 250 fixed-seed pairs of tournaments at orders3..7, every relabeling, direct integer covariance identity checked. The construction yields n10 by two cyclic C5 shores, cross-row degree4; every signed score exactly ±3. The moment numerator derives from degree-four Newton identity and requires n>=5.

## Roots
- Archived two-score-moment elliptic dictionary: https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/05-knowledge/results/nim39_fraction_dynamics_20261210/TOURNAMENT-SPECTRUM.md — here the same square/cube score reads exactly decide two/three-wise relabel orbit independence.
- Cyclic triangle flow and regular locus: https://github.com/eliottcassidy2000/math/blob/664dd084ddd4608a97b909cdd06eea990c353c95/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md — the isotropic locus is a separate intermediate level, not the regular one.
- Prior even-path needle stalk: https://github.com/eliottcassidy2000/math/commit/2968267357eaf077183c63896c4620e6fdc2dbd2 — same cycle moment enters another named random extension.
- Shannon exact observer independence register: https://github.com/eliottcassidy2000/math/commit/1d95b7eed55bd4c22f30b0915d6793e10266da16 — this is a different nonlinear conditioning-free ensemble, only 2/3-wise independence.
- Prior complete-graph parity width: https://github.com/eliottcassidy2000/math/commit/86134351b2267b15f5daeb1b9a49f3046d7dda89 — local pair shape distinguishes actual named comparisons from a distance histogram.

Scope: Hamming distances between relabeled tournament boards and low-order sign moments only. No asymptotic extremal coding or Delsarte LP claim.
