# Primitive equal-power identities on the (k, k, k−1) diagonal

Positive bases only; no base may occur on **both** sides. Primitive means global gcd 1. Repetitions within one side are allowed in the first lane and forbidden in the all-distinct lane. Order within a side is immaterial. We minimize the common sum, as in [Lander–Parkin–Selfridge](https://www.ams.org/mcom/1967-21-099/S0025-5718-1967-0222008-0/S0025-5718-1967-0222008-0.pdf); we also independently minimize the largest base. The displayed rows attain both. [Complete replay](../../04-computation/equal_powers_diagonal_minima_replay_20261209.js). This extends the power-cancellation and signed-budget work without identifying these equal-power equations with Pollock's single-sum representation problem.

## Exact minima

Each entry lists bases, with the exponent given by the row. All listed common-sum minima are unique up to reordering within sides.

| k | Repetitions allowed: left \| right | Sum | All distinct: left \| right | Sum |
|---:|---|---:|---|---:|
| 2 | (3,4) \| (5) | 25 | (3,4) \| (5) | 25 |
| 3 | (4,4,6) \| (1,7) | 344 | (1,5,9) \| (7,8) | 855 |
| 4 | (4,4,4,5) \| (2,3,6) | 1393 | (2,3,5,12) \| (4,9,11) | 21458 |
| 5 | (2,3,7,8,11) \| (5,6,10,10) | 210901 | (1,6,7,11,15) \| (5,8,13,14) | 945010 |
| 6 | (2,7,8,9,10,12) \| (4,4,5,6,13) | 4897282 | (2,6,7,9,16,17) \| (1,10,11,13,18) | 41610595 |
| 7 | (4,4,5,6,9,9,15) \| (1,2,11,12,13,13) | 180816142 | (6,10,12,15,17,18,20) \| (2,5,7,9,11,22) | 2519529824 |

**Minimality certificate.** For each known witness of common sum \(S\), any competing witness of sum \(\le S\) uses bases at most \(\lfloor S^{1/k}\rfloor\), since all summands are positive. Tabulate each nondecreasing \((k-1)\)-tuple within this bound by its exact sum. Enumerate every nondecreasing \(k\)-tuple to the same bound. Test each matching bucket for disjoint support and gcd 1; for the all-distinct lane enumerate strictly increasing tuples. The code also checks all largest-base ties, since the cap contains the witness's largest base and there is no sum cutoff at the lookup stage. In particular:

- For all-distinct quartics, max 12 is shared with sums 24,913 and 27,298.
- For all-distinct quintics, max 15 is shared with sum 1,012,243.
- The alternative all-distinct cubic \((6,11,13)\mid(10,14)\) is a true identity with sum 3,744, but 855 is smaller.

## The first quartic by hand

Fourth powers are 0 or 1 mod 5. With four terms against three, the difference in the number of nonmultiples of 5 lies between \(-3\) and 4, so equality mod 5 forces equality of those counts. With all bases at most 6, and no shared base, this places exactly one 5 on the four-term side and none on the other side.

If 6 is not on the right, the right is at most \(3\cdot4^4=768\). It must be \(4,4,4\): any lesser right side is at most \(2\cdot4^4+3^4=593<5^4\). This leaves 143 for three fourth powers from \(1,2,3\). With at most one 3 the sum is at most 113, while two 3s already give at least 163; a 6 on the left is too large. So the right includes 6, hence the left does not. The left is at most \(5^4+3\cdot4^4=1393\), forcing exactly one 6 on the right. If any of the other three bases on the left is less than 4, the left is at most \(5^4+2\cdot4^4+3^4=1218<6^4\). Thus the left is \(4,4,4,5\). The right requires two additional fourth powers adding to \(1393-6^4=97\), exactly \(2^4+3^4\). This proves both minima without code since any smaller sum has bases at most 6.

The 5-adic argument generalizes: for any prime \(p>k\) with \(p-1\mid k\), equality on this diagonal forces the longer side to have exactly one **more** base divisible by \(p\), counting occurrences. Equality mod \(p\) already sees the count difference exactly. Similarly for \(k=4\), equality mod 16 forces the longer side to have exactly one more even base. Neither condition, taken alone, sees the whole power sum.

## A rational curve from the smallest distinct quartic

Write \(F(X)=\sum_{i=1}^7\epsilon_i X_i^4\) with four plus signs and three minus signs. Start at \(P=(2,3,5,12;4,9,11)\). Define
\[
 L(v)=\sum\epsilon_i P_i^3v_i,\quad
 q(v)=\sum\epsilon_i P_i^2v_i^2,\quad
 C(v)=\sum\epsilon_i P_i v_i^3,\quad D(v)=F(v),
\]
and let \(B\) be the bilinear form of \(q\). On the tangent quadric \(L=q=0\) there is a fourth intersection given by
\[
 F(P+t v)=t^3(4C(v)+tD(v)),\qquad
 Q(v)=4C(v)v-D(v)P.
\]
For \(u=(-4,2,-10,1;-11,-2,2)\), the first two moments vanish and \((C,D)=(216,-4400)\). Thus \(Q(u)/16=(334,933,835,3354;506,2367,3133)\) is another positive primitive solution with no repeated base.

For a curve, take
\[
 w(s)=(123,-8,0,0;12,0,0)+s(-8,0,0,0;-1,0,0),
 \qquad v(s)=q(w(s))u-2 B(u,w(s))w(s).
\]
The two coefficient vectors lie in \(L=0\); \(B(u,w(s))=-48s\), and \(q(w(0))=58788\). Thus \(L(v(s))=q(v(s))=0\) identically, by intersecting the line through \(u\) with the quadric. At \(s=0\), this is projectively the positive point \(Q(u)\), so nearby rational \(s\) preserve strict positivity and distinctness. The direction \(w(0)\) is not in the span of \(P,u\): its third and fourth coordinates vanish, where the corresponding two rows of those vectors have nonzero determinant, yet \(w(0)\) is not zero. Hence \(Q(v(s))\) has a nonzero projective derivative at 0, seen modulo that span from \(4C(v(0))v'(0)\). It is a nonconstant rational curve; clear denominators and divide by the gcd for infinitely many distinct primitive identities. The replay evaluates \(s=0,\pm1/100\) with exact integer arithmetic. This parametrizes a curve of positive solutions, not the whole quartic hypersurface.

The mechanism is a signed cancellation at two successive degrees: first the linear tangent condition, then a quadratic balance on that tangent. The leftover polynomial has a triple root, leaving the extra rational point. It does not use an asserted Choudhry or Swinnerton-Dyer formula.

## What the LPS inequality does and does not say

The conjectural necessary condition in its original [survey, concluding question (c)](https://www.ams.org/mcom/1967-21-099/S0025-5718-1967-0222008-0/S0025-5718-1967-0222008-0.pdf) is \(m+n\ge k\) for nontrivial disjoint positive solutions. It is not a theorem of existence when equality holds; existence at and above the boundary are separate questions. The diagonal considered here has \(m+n=2k-1\), comfortably above that boundary. The smaller exponent-five identity of Lander and Parkin, \(27^5+84^5+110^5+133^5=144^5\), hits the LPS boundary and rebuts Euler's stronger one-term proposal, not LPS.
