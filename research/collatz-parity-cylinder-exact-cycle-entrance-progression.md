# Same-prefix Collatz witnesses with exact cycle-entry times

The [TT-inspired completion lemma](https://github.com/eliottcassidy2000/math/blob/d967862bae6fc0e1d903db1dd699084337b5fef5/research/littlewood-tt-rigidity-collatz-baire-transfer-obstruction.md) shows that every finite prefix has starts reaching both 1 and −1. The [first-hit construction for the positive basin](https://github.com/eliottcassidy2000/math/blob/f9a1a3abba3f4494ffb7eb7f8faa56d1c4223243/research/fermat-tt-rigidity-collatz-named-prefix-versus-first-hit.md) shows that those hits can be arbitrarily late. Here the stronger mark is the exact **first entry point into an entire cycle**, and the first-entry times are eventually one full arithmetic progression in a specified family. An example makes first-entry time agree across two different cycles.

Use the signed shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. Fix a word w of length m with s odd steps. Let r be the unique start residue mod 2^m, let b=T^m(r), and put

    L=1 if s=0, and L=2·3^(s−1) otherwise.

For any nonzero integer cycle C choose a prescribed point z in C whose cycle predecessor is odd. (Every nonzero cycle must have an odd step.) Then in the family

    x_j = r + 2^m (2^j z − b)/3^s

the integer parameters j≥0 are exactly one class modulo L. For every sufficiently large j in that class, x_j has the prescribed word and its first entry into C is **exactly at time m+j and at the point z**.

## Proof and counting

For any integer v, T^m(r+2^m v)=b+3^s v. If s>0, b is a unit mod 3 because the last odd step lands in a unit and subsequent halvings preserve that. The same applies to z by choice of predecessor. The powers of 2 generate the units mod 3^s, with order L, so the displayed integrality condition chooses exactly one phase.

For large j, every intermediate prefix value tends in absolute value to infinity: on its prefix residue it is an affine function of x_j with fixed positive slope, while |x_j| tends to infinity. Thus none belongs to the fixed finite cycle. After the prefix the trajectory is the halving chain from 2^j z down to z. No earlier member 2^h z, h≥1, belongs to C. Otherwise its last point before z, namely 2z, would be the even predecessor of z on the same cycle, contradicting the choice of z. This proves the exact first-hit claim, rather than just a visit some time later.

The starts with |x_j|≤X in this certified family number `(log_2 X)/L + O(1)`, with constants depending on the prefix and target. This counts just the exhibited family, not the whole basin. Every integer orbit component containing a nonzero integer meets every parity cylinder in arbitrarily large starts of its sign: an orbit has a future point coprime to 3 (halve to an odd number if needed, then take one odd step), and the same formula reaches that point without needing a cycle.

## Same time, different cycle

For word 110, r=3 and b=4. The positive entrance point z=2 and negative entrance point z=−7 have the same residue modulo 9. Both choose j≡1 mod 6, so the two first-entry times agree for every sufficiently large j in this class. At j=7 the starts are 227 and −797; both first enter their respective cycles at step 10. For the positive start the cycle is {1,2}; for the negative start it is {−5,−7,−10}. The prefix and even the exact time therefore do not identify the destination.

This uses the same finite-cylinder perturbation philosophy as [the TT comparison bank](https://github.com/eliottcassidy2000/math/blob/f32b47fbc7e4fc53d81e66d60f6f40d1c82f8a75/research/tt-rigidity-generic-boolean-banks-and-nonextension.md), but no generic statement substitutes for arithmetic descent. It neither asserts a second positive cycle nor excludes escape on the positive rail.
