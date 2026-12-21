# Gilbreath: an integral three-shadow trade on actual prime windows

This follows [Euler's unequal shores and five-site defects](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md). Instead of asking whether one marked word has two slopes, ask whether the row, column and marked diagonal histograms of a fixed two-slope board determine a third absolute-difference row.

## All integral trade directions on a rectangular board

Encode a cell array by P(x,y)=Σ m(a,b)x^a y^b with 0≤a<k and 0≤b<l. The shadows are P(x,1), P(1,y), and P(z,z). Two boards have all three shadows equal iff their difference has the form

    (x−1)(y−1)(x−y) Q(x,y), deg_x Q≤k−3, deg_y Q≤l−3.

Indeed specialize along the three lines: the respective monic linear factors divide, are pairwise nonassociate primes, and their product divides over Z. Degrees add in either variable. Consequently the ambiguity lattice has the translated six-cell trades as an integral basis, of rank max(k−2,0)max(l−2,0). In particular two rows or columns are rigid, even for unequal spacing: with two columns at 0,d, diagonal polynomial T, and row polynomial S, the second column is (T−S)/(z^d−1).

Every total-degree-at-most-two moment of a trade vanishes. A cubic mark J=Σ binom(a,2)b sees each unit translated trade with value ±1, including modulo two: for the displayed factor without translating, J=1. It follows by expanding binomial moments or reading the coefficient of (x−1)^2(y−1). It is a detector for a single trade, not a complete decoder for multiple trades.

## Same three shadows, distinct literal binary target

Take i=1,…,5 and column b_i=i−a_i. Two measured windows, with prime offset recovered by p_i=p_1+2[4(i−1)+a_i−a_1], are

    A: a=0,2,2,4,3; b=1,0,1,0,2
       primes 1511,1523,1531,1543,1549; half-gaps 6,4,6,3
    B: a=0,2,3,2,4; b=1,0,0,2,1
       primes 22369,22381,22391,22397,22409; half-gaps 6,5,3,6

The row counts match, the column counts match, and each marked diagonal i=1,…,5 occurs exactly once in both. The two absolute-difference passes on the half-gaps yield 01 and 11, respectively (the third absolute-difference row of the half-offsets). Each window's listed numbers are exactly the prime survivors by trial division up to their square roots of all integers in its interval. Their trade is a monomial translate of the generator, with a sign. This is a five-prime bulk obstruction to any universal completion certificate based only on these three shadows; it is not a statement about the leading wall or about registers retaining additional raw prime residues.

## Exact moment completion, at every width

For a k-by-l board, k,l≥3, retain the (k−2)(l−2) binomial moments

    J[r,s] = Σ binom(a,r+2) binom(b,s+1) m(a,b),
    0≤r≤k−3, 0≤s≤l−3.

Given the three shadows, these suffice over every coefficient ring, including F₂. To see this, subtract two candidates and expand their difference P=X Y (X−Y) Q in X=x−1,Y=y−1. If q[r,s] are the coefficients of Q in X,Y, then J[r,s] is q[r,s]−q[r+1,s−1], with out-of-range entries zero. Increasing s recovers every q by unit triangular substitution. This is optimal among linear exact readings on all integer arrays, by the rank of the ambiguity lattice. The optimal maximum total degree among polynomial moment banks is k+l−3: the trade with Q=X^(k−3)Y^(l−3) annihilates every lower-degree integer-valued polynomial by its vanishing Taylor coefficients. The lower bounds concern arbitrary integer arrays, not the smaller promised binary prime-window family.

## Same starting wheel, using a 3-by-4 board (without a binary promise)

    a=0,1,0,2,1; primes 947539,947561,947579,947603,947621; target 10
    a=0,1,1,0,2; primes 707299,707321,707341,707359,707383; target (0,2)

Set b_i=i−a_i for i=0,…,4, and p_i=p_0+2(10i+a_i). The three shadows still agree. Both starts are congruent modulo 30030; this is a shared **starting** phase, not identical small-prime residues at all positions. The two intervals were trial-divided through their respective square roots.

For a common starting phase and a normalized binary promise, take i=2,…,6, with a=(2,0,0,2,1) versus (2,0,1,0,2) and b=i−a. Use p_i=p_2+2(9(i−2)+3(a_i−a_2)). The prime windows are (986047,986053,986071,986101,986113) and (1371187,1371193,1371217,1371229,1371259), both with starting phase 7 mod 210. Their third rows are (0,3) and (3,3), i.e. normalized 01 versus 11. Both intervals were trial-divided in full.
