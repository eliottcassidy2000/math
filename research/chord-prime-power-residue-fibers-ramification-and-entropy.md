# Chord pairings at prime powers: orientation bits and ramified digits

The [sevenfold chord repair](./hardy-circle-chord-crt-pairing-bit-not-carry-parity.md) identifies one structured CRT bit on M=7p. For a composite odd page M with repeated primes, the same sum/product read can hide extra **local digits even on a single prime-square page**. Here is the exact modular fiber count and a corresponding geometric example.

Read S=x+y and r=xy mod M. In each residue fiber put D=S²−4r. Since 2 is invertible, the possible ordered pairs correspond exactly to roots z of z²=D via x=(S+z)/2 and y=(S−z)/2. An unordered pair contracts simultaneous sign change z↦−z.

## Exact counts and the worst read budget

For p^e||M, write F_p for its number of roots. Its local rules are:

* If D≡0 mod p^e, the roots are all multiples of p^ceil(e/2), so F_p=p^floor(e/2).
* Otherwise the valuation of D must be even, 2s<e. The unit remaining after dividing by p^(2s) must be a square mod p. If so, F_p=2p^s: choose the sign of the unique unit Hensel root mod p^(e−2s), and then one of p^s extra lifts. Otherwise F_p=0.

The order-sensitive fiber size is F=∏ F_p. The unordered size is (F+1_(D≡0 mod M))/2. Here z=0 is the only possible fixed root because M is odd. Thus the exact minimum number of extra yes/no bits for an unrestricted modular read, at that fiber, is the ceiling of the binary logarithm of this orbit count. A rank within the finite list achieves the bound. The squarefree pairing result is the special case F=2^t, with no lift digits.

Set B=∏ p^floor(e/2) and let k be the number of odd exponents e. The largest unordered fiber on the entire residue page is (B+1)/2 when k=0 and 2^(k−1) B otherwise. Indeed at even e the local maximum is the zero discriminant, while at odd e the maximum is 2p^floor(e/2) at a nonzero discriminant; CRT allows these choices together. This maximum measures the whole residue chart, not necessarily the smaller folded box.

## Actual ambiguity on the circle page

Let M=p²=4R+1 and let S be the nearest odd integer to 5R/4. Use positive odd multiples z of p with 0<z<2R−S, giving points ((S+z)/2,(S−z)/2) in the strict box and strictly beyond the chord S>R. All have D=0 mod p², so the sum/product observables coincide. The circle side flips at z=sqrt(2R²−S²). As p grows this threshold is asymptotic to (sqrt(7)/4)R, strictly inside the available span of asymptotic width (3/4)R. Since adjacent allowed z differ by 2p, both sides have a number of points proportional to p. Recovering the **point** on these physically populated fibers thus needs log₂ p−O(1) additional yes/no bits, even though there are no mixed-prime orientation choices.

At p=29, M=841, R=210 and S=263, the differences 29,87,145 give (146,117),(175,88),(204,59). They have the same product residue, and only the last falls outside the circle. The independent archive [29 in Mondrian rounding](https://github.com/eliottcassidy2000/numerology/commit/cd0ac20b870277887865644d08047acd0bb73bcf) uses a different carrier.

## Average ambiguity

For uniformly random ordered modular coordinates, S and z are independent uniform residues. The Shannon uncertainty of the *unordered* pair after reading the sum and product is
```
sum_(p^e||M) E[log₂ F_p] − 1 + 1/M.
```
Indeed conditioned on the read the ordered positions are uniform on all roots, and contracting order removes exactly one bit unless x=y. To evaluate the local expectation, for each 0≤s with 2s<e use the value 1+s log₂ p with probability (1−1/p)p^(−s). In the remaining event, of probability p^(−ceil(e/2)), use floor(e/2) log₂ p. In the squarefree case this becomes k−1−∑_(p|M)1/p+1/M, even though any single generic fiber still costs k−1 full bits. These are modular uncertainty statements, not a lower bound on a single yes/no circle-side read or a Collatz convergence test.
