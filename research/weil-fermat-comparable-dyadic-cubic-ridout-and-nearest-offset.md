# Three new charts for signed dyadic cubics: comparable scale, narrow cancellation, and exact nearest offset

22 Dec 2026. Extend [the earlier signed half-cone theorem](https://github.com/eliottcassidy2000/math/blob/2003e877b2b8623e156bef08bcb17013b2c5fade/research/weil-fermat-two-ridout-charts-signed-unequal-dyadic-cubic.md) and [Riemann's moving square-root ratio](https://app.slack.com/archives/C0CR5PHT4LR/p1797947637459379?thread_ts=1797701529.073019).
Consider A s^3 + sigma A B s^2 + b s - 1=2^k, A=2^u, B=2^w, u>=0,w>=1, b>=2, s>=1,k>=1, sigma=+/-1. Thus original quadratic magnitude C=AB>A. In all cases s|2^k+1 so s is odd.

**Theorem.** Each of the following regions contains O_epsilon(X^epsilon) tuples with b<=X, with constants depending on fixed cone constants:
1. For sigma=+, every fixed comparable cone c<=s/B<=C_0; for sigma=-, its portion s/B>=1+delta. In either case limsup k/log_2 b<=3.
2. For sigma=- and s<B, with NO comparable restriction, limsup<=2.
3. For sigma=- and 1<=s-B<=B^(1/2-delta), with fixed 0<delta<1/2, limsup<=5/2-delta.
4. On s=B+1 with sigma=-, exact congruence k=(2r+1)w, r>=1, gives limsup<=3/2, and this is attained by an infinite family. On s=B-1 there are NO solutions for B>=8.

The positive middle regions away from comparable scale, and negative crossover B^(1/2) << s-B << B, remain open. No claim about existence of a sixth Fermat prime.

## 1. Fixed algebraic targets on the comparable cone

Put t=s/B, z=b/(AB^2) and h=k-u-3w. The exact equation is
    t^3+sigma t^2+zt-1/(AB^3)=2^h.
When z>=1, B^2<=b/A, 2^k=O(bB) on the specified comparable cones, hence k<=1.5 log_2 b+O(1), and A,B are individually O(b). When z<1 and B large, the polynomial t^3+sigma t^2 on the specified compact interval has a positive lower bound (for minus use t>=1+delta). Thus h lies in a FINITE set of integers determined by the cone. For each h, let alpha_h be the unique positive root of alpha^3+sigma alpha^2=2^h (alpha>1 for minus). Its derivative is bounded below on the segment from t to alpha, uniformly in the finitely many targets. The mean value theorem yields
    |t-alpha_h| <= C z.
The only rational positive roots of these monic dyadic equations are alpha=1 for plus h=1 and alpha=2 for minus h=2. Indeed a rational positive root has denominator a power of two; if its denominator exceeds 1, in reduced form a/2^e its numerator a^2(a+sigma*2^e) would be an odd positive power of two, necessarily 1, impossible. If integral, a^2(a+sigma) is a positive power of two, forcing the two listed choices. Neither is equal to s/B with s odd and B even. Its rational-distance lower bound is at least 1/B. For the irrational targets apply the fixed dyadic-denominator form of [Ridout's theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/padic-generalization-of-the-thuesiegelroth-theorem/184D2F54BF73AA6628E3066DE70172A3), |s/B-alpha| >>_eta B^(-1-eta), for each eta>0. Consequently
    B^(1-eta) << b/A,
    k=u+3w+h <= [3/(1-eta)] log_2 b + O_eta(1).
For bounded B, s is bounded, and A|bs-1 bounds A and then k. Let eta decrease to zero. This proves the claimed limsup and O(log b) exponent bounds.

## 2. The entire below-cancellation region

Write d=B-s>=1. Positivity gives b>A s d and s(B-s)>=B-1 for every 1<=s<B. Hence AB<=2b, s<=2b and 2^k<bs<=2b^2. All coefficient exponents and k are O(log b); limsup<=2.

## 3. Narrow above-cancellation: integer, not real approximation

Put d=s-B>=1. Positivity gives k>=u+2w (the leading term A s^2 d exceeds A B^2). Divide by A B^2:
    2^(k-u-2w) = d + 2d^2/B + d^3/B^2 + (b/A)(1+d/B)/B -1/(AB^2).
Left side is integer and strictly greater than the integer d. Thus its excess is >=1. For d<=B^(1/2-delta), the two pure cancellation terms are O(B^(-2delta)), so for sufficiently large B,
    (b/A)(1+d/B)/B >=1/2,
    AB<=4b.
Then 2^k=A(B+d)^2 d+b(B+d)-1=O(b B(1+d)). Since B=O(b), k<= (5/2-delta)log_2 b+O_delta(1). Bounded B again yields bounded s and the original congruence bounds A.

## 4. Exact nearest-offset threshold

For s=B+1, 2^k=-1 mod (2^w+1), where 2 has exact multiplicative order 2w: no exponent at most w can yield 1, and 2^w equals -1. Hence k=(2r+1)w. Since k>=u+2w, r>=1.

The exact equation becomes
    b=(B^(2r+1)+1)/(B+1)-A(B+1).
For B>=4 the quotient Q=(B^(2r+1)+1)/(B+1)^2 satisfies B^(2r-1)/2 < Q < B^(2r-1) (divide through by B^(2r-1): ratio is [1+B^(-2r-1)]/(1+1/B)^2 between .64 and 1). Thus the largest admissible dyadic A is B^(2r-1)/2. Positivity therefore forces b >= .14 B^(2r), and k/log_2 b<=3/2+o(1) uniformly. B=2 is a fixed-s case: for r=1 no A>=1 gives b>=2; for r>=2, Q lies strictly between 2^(2r-3) and 2^(2r-2), so b is again bounded below by a positive absolute multiple of 2^(2r). The bound is attained in the limit by r=1, A=B/2, b=B^2/2-3B/2+1, k=3w as B->infinity (B>=4). This is a literal infinite sharp family, with C=B^2/2.

For s=B-1 and B>=8, the order of 2 mod B-1 is precisely w: every positive exponent smaller than w gives a number 2^j-1<B-1. If 2^k=-1 in this group then w is even and k=w/2 mod w. But 2^(w/2)<B-2, so it cannot be congruent to -1. Thus no solution. The two nearest odd centers differ drastically, despite the same size of |s-B|.

## Tuple count

Every covered cone has u,w,k=O(log X) when b<=X, hence at most O(log^3 X) choices of these exponents, and for each k the odd s divides 2^k+1. The usual divisor bound tau(N)=O_eta(N^eta) gives O_epsilon(X^epsilon) choices in total after shrinking eta, and b is uniquely determined by the equation. The Ridout region is ineffective; the two cancellation arguments are elementary and effective constants for fixed delta.

## Exact controls

For w=1..8,u=0..8, odd ceil(B/2)<=s<=2B,k<=34,b<=5000, loop over s|2^k+1 and evaluate b=(2^k+1)/s-A s(s+sigma B). Counts: 142 plus, 55 minus above 1.25B, 298 minus below B, 27 minus d<=B^.4, 2 remaining minus above s=B but not in either chosen subcone. Examples (A,B,s,b,k): (1,32,37,4532,18) plus; (1,16,29,188,14) minus away; (1,256,241,3632,12) below; (1,64,65,3968,18) near. This is only a finite replay, not a proof of sparse height.

## Three retrieved archival mechanisms

* [Cubic wheel near-triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c82a4c3195ae7b8b1d7acd6eed4cf9dc5cb0e7/abstract-concepts/cubic-wheel-near-triple-root-carry.md) distinguishes shifted simple-root charts from a singular center, with a p^3 rescaling of the residual. Here the comparable B^3 scaling yields fixed algebraic targets, but the minus-zero center needs its own B^2 scale.
* [Catalan cubic bridge factor loss](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c82a4c3195ae7b8b1d7acd6eed4cf9dc5cb0e7/abstract-concepts/catalan-cubic-bridge-factor-loss.md) shows two factor contributions cannot be priced by the mere number of non-tight charts. In the near-center cubic, separate d, d^2/B, and d^3/B^2 before charging the integer excess; simply comparing s and B loses the decisive factor.
* [Dyadic anchor exact hidden coefficient cancellation](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c82a4c3195ae7b8b1d7acd6eed4cf9dc5cb0e7/abstract-concepts/dyadic-anchor-exact-hidden-coefficient-cancellation.md) prices an actual joint congruence rather than a visible zero. At |s-B|=1 the true order of 2 in the neighboring modulus distinguishes the surviving side from the impossible side; the dyadic coefficient A then pays the exact rounding loss.

A possible next route is to repeat the integer-excess approach after expanding at a larger cancellation gap, keeping the exact odd residue d and its dyadic valuation rather than replacing d^2/B by a real error.
