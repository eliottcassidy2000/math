# Gilbreath: an integral three-shadow trade on actual prime windows

This follows [Euler's unequal shores and five-site defects](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md). Instead of asking whether one marked word has two slopes, ask whether the row, column and marked diagonal histograms of a fixed two-slope board determine a third absolute-difference row.

## All integral trade directions on a rectangular board

Encode a cell array by P(x,y)=Σ m(a,b)x^a y^b with 0≤a<k and 0≤b<l. The shadows are P(x,1), P(1,y), and P(z,z). Two boards have all three shadows equal iff their difference has the form

    (x−1)(y−1)(x−y) Q(x,y), deg_x Q≤k−3, deg_y Q≤l−3.

Indeed specialize along the three lines: the respective monic linear factors divide, are pairwise nonassociate primes, and their product divides over Z. Degrees add in either variable. Consequently the ambiguity lattice has the translated six-cell trades as an integral basis, of rank max(k−2,0)max(l−2,0). In particular two rows or columns are rigid, even for unequal spacing: with two columns at 0,d, diagonal polynomial T, and row polynomial S, the second column is (T−S)/(z^d−1).

Every total-degree-at-most-two moment of a trade vanishes. A cubic mark J=Σ binom(a,2)b sees each unit translated trade with value ±1, including modulo two: for the displayed factor without translating, J=−1. It follows by expanding binomial moments or reading the coefficient of (x−1)^2(y−1). It is a detector for a single trade, not a complete decoder for multiple trades.

## Same three shadows, distinct literal binary target

Take i=1,…,5 and column b_i=i−a_i. Two measured windows, with prime offset recovered by p_i=p_1+2[4(i−1)+a_i−a_1], are

    A: a=0,2,2,4,3; b=1,0,1,0,2
       primes 1511,1523,1531,1543,1549; half-gaps 6,4,6,3
    B: a=0,2,3,2,4; b=1,0,0,2,1
       primes 22369,22381,22391,22397,22409; half-gaps 6,5,3,6

The row counts match, the column counts match, and each marked diagonal i=1,…,5 occurs exactly once in both. The two absolute-difference passes on the half-gaps yield 01 and 11, respectively (the third absolute-difference row of the half-offsets). Each window's listed numbers are exactly the prime survivors by trial division up to their square roots of all integers in its interval. Their trade is a monomial translate of the generator, with a sign. This is a five-prime bulk obstruction to any universal completion certificate based only on these three shadows; it is not a statement about the leading wall or about registers retaining additional raw prime residues.
