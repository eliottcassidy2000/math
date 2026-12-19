# Erdős #935: exact exclusion of the reverse rail for an odd prime twist

This closes the finite reverse-rail branch left by [Littlewood's reduction](https://github.com/eliottcassidy2000/math/blob/4d6ade5477f4645d7d3c0a087651a0fb163e577f/research/littlewood-erdos935-prime-twist-two-pell-rails.md), using the complete small-conductor elliptic curve data in the [LMFDB j=128 table](https://www.lmfdb.org/EllipticCurve/Q/?jinv=128). The only positive candidate from the four fixed quartics is n=48, which has squarefree kernel 6 rather than an odd prime. Thus confinement to the *forward* Pell rail holds for every positive start, not only at large height. It does not rule out forward starts or general composite twists.

## Reduction and exact check

For clarity, if the squarefree kernel of n(n+1)(n+2) is an odd prime p, odd n is impossible: the three terms are pairwise coprime, hence at least two would be distinct positive squares a distance at most two apart. For even n the endpoints are coprime away from 2. The first 2-adic valuation at the endpoints is 1 at one of them, and the other is odd since the entire valuation of 2 must be even. If the sole odd twist p were in the middle, both endpoints would be twice a square, with squares differing by 1. Thus write the reverse case as n=2pz², n+1=y², n+2=2b². The forward case reverses the endpoint squareclasses.

Now (y−1)/2 and (y+1)/2 are coprime positive integers with product p z²/2. Since y is odd, z is even. At least one half has squarefree kernel c∈{1,2}, since only one half can carry the odd prime. Hence y=2c r²+σ for σ=±1 and positive integer r. Using y²+1=2b² gives b²=2c²r⁴+σ 2cr²+1. Put X=2c²r² and Y=2c²rb. Then
$$
Y^2=X^3+\sigma 2c X^2+2c^2 X.
$$
The coordinate changes below are integral translations, so integral points stay integral:

| (c,σ) | Database coordinate x | LMFDB curve | Rational-point or integral-x data |
|---|---|---|---|
| (1,+) | X+1 | [128.c2](https://www.lmfdb.org/EllipticCurve/Q/128/c/2) | rank 0, torsion order 2 |
| (1,−) | X−1 | [128.a2](https://www.lmfdb.org/EllipticCurve/Q/128/a/2) | integral x in {−1,0,1,7} |
| (2,+) | X+1 | [128.b2](https://www.lmfdb.org/EllipticCurve/Q/128/b/2) | rank 0, torsion order 2 |
| (2,−) | X−1 | [128.d2](https://www.lmfdb.org/EllipticCurve/Q/128/d/2) | rank 0, torsion order 2 |

In a rank-zero row the affine rational point must be the single nontrivial 2-torsion point, namely (X,Y)=(0,0), so r>0 cannot occur. In the remaining row X∈{0,1,2,8} and X=2r² leaves r=1,2. They give (y,b)=(1,1),(7,5), respectively. The first has n=0; the second has n=48 and endpoint squareclass 3 rather than 2p. Explicitly 48·49·50=6·140². This excludes every positive reverse start. The exclusions rely on the cited complete curve data (not a scan over r and not a new independent integral-point computation).

On the surviving rail n=2a², n+1=y², n+2=2pz² with y²−2a²=1. Here a is even, so this is precisely n=8u², y²−8u²=1. An independent [adjacent-unit factorization and Ljunggren proof](https://github.com/eliottcassidy2000/math/blob/4b4abb92969c0cb73cfd81ef9373dbb8a00091b4/research/erdos935-complete-single-odd-prime-twist-classification.md) also classifies the forward rail, leaving only n=8 and n=9800. The elliptic-curve calculation here independently verifies the reverse branch and identifies its discarded quartic candidate n=48.

## Archive transfers consulted

- The [June Hurwitz–Markov–Pell carrier](https://github.com/eliottcassidy2000/math/commit/b6f47c89e5b1fc3dd52141b28659a6c0a7fbeeaf) suggested keeping the two Pell directions separate; its wider conjectural design is not used as a theorem.
- The [clock/root obstruction archive](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894) suggested translating into a fixed exact residual test rather than doing a growing scan over the unknown prime.
- The [October two-anchor audit](https://github.com/eliottcassidy2000/math/commit/096df1601dbeb58f09e5453c0204d38eb822a64b) distinguishes a change of coordinates from preserving the intended mark: the r=2 point is genuinely on the quartic, but fails the requested odd-prime squareclass.
