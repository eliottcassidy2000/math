# Collision ports force three full decompositions on the hard progression

A direct divisor port can have count one on the phase P≡−1, as in the [exact-count atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4). But it cannot if that port is also occupied by the [companion of another direct divisor port](https://github.com/eliottcassidy2000/math/commit/41420dddbd49be3e805914fbed171dd1daf2f1c2). The obstruction is a sharp count of three, not just the existence of two named templates.

## Unconditional lower bound (including composite ports)

Let P≡1 mod 24 be prime, d≡3 mod 4 positive, r=2d+1, and assume d and r both divide (P+1)/2. Write (P+1)/2=drk since gcd(d,r)=1, and set X=(P+r)/4=dT with T=(rk+1)/2. This makes r a direct port and a companion port simultaneously. Here k is odd and T is even: r≡7 mod 8, so X is even and d odd.

Put N=PX. The exact row count is the number of divisor pairs FG=N² with F≡G≡−N mod r, under swapping. Indeed they give Y=(N+F)/r, Z=(N+G)/r for the residual r/N, and the converse follows by multiplying rY−N and rZ−N. Since r is odd and N a unit modulo r, no pair is fixed.

The three rational ratios

    P, 2d, d/T

are −1 modulo r, and both numerator and denominator (even before reducing) divide N. Thus multiplying N by each ratio and its reciprocal gives an eligible pair. The P-pair is different from the other two, since 2d<P and d,T≤X<P. The latter pairs could agree only if T=2d²: T=1/2 is impossible. But that gives P=8d³−2d−1≡−1 mod 3, excluded by the hard progression. Hence at least three distinct decompositions, with first denominator X the smallest because Y,Z>N/r>X. No assumptions about prime factors of d or r were needed.

## Sharpness, with the neighboring row count one

Take d=131, r=263 and a prime S satisfying S≡26 mod 35, S≡22 mod 263. If P=3144S−263 is prime, then P≡1 mod840, P≡−1 mod 131·263, and X=6·131·S. If U=262S−11 is also prime the d row has denominator (P+d)/4=3U.

For r=263, write the centered exponents on P, 2, 3, d, S as x,u,w,v,z in {−1,0,1}. The ratio modulo r is (−1)^(x+v) · 2^(u−v−2z) · 3^(w−z). In the ranges |a|≤4 and |b|≤2, the only relation 2^a·3^b≡±1 is a=b=0: clear negative powers, then the sum of the two resulting products is at most 145 (if the signs of a,b differ, it is at most 16+9). So w=z and u−v=2z. When z=0 there are four solutions with x+v odd; at each of z=±1 there is one. Divisor inversion pairs these six solutions, yielding exactly three.

For the d row use U≡−1/12 mod 131. The exponents on 3 and U give 2^(−2z)·3^(w−z) up to sign; after clearing powers the same argument works with bound 37, which forces z=w=0. Only the two opposite P exponents remain, so the d row has count one.

One unconditional prime witness for both counts is S=1318441, U=345431531, P=4145178241. Trial division through each square root verifies primality. Exhaustively enumerate 3³ and 3⁵ exponents in {0,1,2}, keep F<N and F+N≡0 mod the corresponding residual, and output ((F+N)/r,(N²/F+N)/r). At d it gives [["32791036635159126","135924691559895464667777366"]] and at r it gives [["16333448936746109","986321622119655421194"],["16395518835726843","4295625934960432866"],["16333178463865884","67703935974786667099030044"]].

**Infinitely many under Dickson.** Impose also S≡1 mod 6; this fixes S and U to units at 2 and 3, and P is already a unit there. The forms S and U are nonzero modulo 5, 7 and 263 in the specified class, as is P. At any other prime, the slopes and intercepts of S, U and P are not both zero in any form: in particular gcd(3144,263)=gcd(262,11)=1. There are at most three forbidden residues and the prime exceeds three. The normalized affine triple on the CRT class is admissible. Dickson therefore gives infinitely many examples with vector (1,3). This is a theorem about a fully counted local collision in [Erdős #242](https://www.erdosproblems.com/242), not about coverage of all inputs.

The atlas's [nongeneric phase card](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) isolates the coordinate that other free ports can vary. Here the hidden dyadic factor adds a third divisor orbit exactly because it cannot be turned off by that phase. The hard progression's mod-3 read separates it from the existing companion orbit even when the divisor boxes overlap.
