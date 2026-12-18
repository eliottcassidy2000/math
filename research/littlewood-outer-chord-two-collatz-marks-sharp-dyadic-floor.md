# Two legal Collatz reversals first change the seventh binary place

Use the [literal radius-tip chord and matching compiler](./gauss-outer-chord-collatz-two-rail-matching-and-hamilton-compiler.md), not the tilted octant chord. Start with the transitive tournament on 0,…,R. Reverse exactly two distinct marked arcs from the open disk cap x+y>R, x²+y²≤R², where x and y are positive odd and 2^h y=3x+s, h≥3, s=±1. I give a closed two-block path count and prove a sharp dyadic floor for R≥144.

## Pairing matters even with all four endpoints fixed

Write the targets a<b and the sources c<d; all targets lie below all sources. Set i=b−a−1, j=c−b−1, k=d−c−1. In this odd model i,j,k are positive. Let H be the Hamilton-path count. For crossing pairs (a,c),(b,d) and nested pairs (a,d),(b,c), respectively, the exact formulas are

    H_cross = 1 + 2^(i+j+1) + 2^(j+k+1) + 2^(i+k+1)·3^j.
    H_nest  = 1 + 2^(i+j+k+2) + 2^j + 2^(i+k+1)·(3^j−1).

Use the signed two-block compiler. The empty term is one. The two singleton backward terms are 2 raised to span minus one; the singleton forward terms vanish because both endpoints have an intermediate vertex. Two backward blocks can be ordered either way, and in either order an unmatched vertex in the three endpoint intervals has respectively 2,3,2 allowed gaps. Two forward blocks cannot occur because their intervals overlap. With crossing pairs the potentially legal mixed orders leave at least one whole outer interval with no usable slot, so vanish. With nested pairs the only legal mixed orders use the outer block backward and the inner forward. Each gives 2,1,2 choices on the three intervals and comes with a minus sign. Outside the four endpoints every vertex has exactly one gap in any surviving term. In particular H_nest−H_cross = 2^j(2^(i+1)−1)(2^(k+1)−1)−2^(i+k+1)>0: the four-endpoint stencil alone does not determine the unmarked count.

## A sharp common congruence

For every R≥144 and any two legal marked arcs,

    H ≡ 1 (mod 128).

Each source is at least (5R+7)/8 and each target at most (3R+1)/8, so j≥(R−1)/4. Also i+k+2 is the sum of the two source/target separations and is at least 8:

- At equal h, the target separation is at least two; subtract the two Collatz identities to get a source separation at least (2·2^h−2)/3, hence at least six by oddness of the sources.
- If the exponents differ and the smaller is ≥4, the larger power of two times an odd target minus the smaller is a nonzero odd multiple of the smaller power. The source separation is therefore at least (16−2)/3, again at least six.
- If the exponents differ and the smaller is 3, the exponent-3 target is at least (15R+13)/64 and the other target at most (3R+1)/16. Their separation is at least (3R+9)/64, hence at least eight because the targets are odd and R≥144.

The congruence now follows from the two formulas, with the nested correction even divisible by 256 since 3^j−1 is even. At R=144 the crossing arcs 109→41 and 115→43 realize valuation exactly seven (their i,j,k are 1,65,5). At R=1440 the crossing arcs 1053→395 and 1059→397 do the same (1,655,5). They have signs + then − and three halvings each. Such pairs occur for every sufficiently large integer R: take x≡13 mod16 and x+6, which give these exact valuations and targets differing by two; the intersection of their two allowed source intervals has length κR+O(1), with κ=1/√(1+(3/8)²)−1/(1+3/8)>0.

The single-edge terms are already invisible far beyond this scale; the first visible term comes from jointly ordering both backward blocks. This is a restriction on one explicit Chan–Pak subfamily, not on all tournaments, and it does not transfer the Gauss error to Collatz descent.
