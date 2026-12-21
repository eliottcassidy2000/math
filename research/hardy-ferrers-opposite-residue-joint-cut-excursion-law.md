# Simultaneously preserving Ferrers determinant cuts: the opposite-residue law

[Littlewood's prefix-gcd criterion](https://github.com/eliottcassidy2000/math/blob/2bf8b67e09399d83a85c95f57e7f5d6e54242f64/research/littlewood-ferrers-determinant-optimal-multiplicity-order.md) optimizes the best single cut of an ordering. Here require as many cuts as possible to retain their full available depth with **one common ordering**. Assume an odd prime p, every internal gap width at least two, and all positive multiplicities congruent to 0 or ±u modulo p for a single unit u. Let A,B,Z be the respective numbers of +u,−u,0 multiplicities, and n=A+B+Z>0. The minimum number of deficient internal cuts is
```
n−1                                      if A+B=0,
max(0, floor((|A−B|−1)/p))                otherwise.
```
A deficient cut loses at least one of its available central digits, not necessarily its entire read. If every gap has width two, the formula counts exactly the cuts where the determinant read of the principal scalar vanishes. The final cut is independent of the permutation and can be counted separately.

## Path proof and a common witness

Scale the residues by u⁻¹ and lift them to literal steps +1,−1,0 on the integer line, beginning at zero. A cut is deficient precisely when its walk position is divisible by p: at gap width g the best available exponent is g−1 and the actual exponent is (g−1−v_p(prefix sum))₊. Reverse all signs if necessary so that D=A−B≥0. Any walk ending at D has to hit every positive multiple of p strictly below D, and those hits occur at internal cuts. This proves the lower bound, including cases in which the *final* partial sum is divisible by p.

For D>0 start with a + step, insert all zero steps at position 1, use all B opposite pairs by looping from 1 to 2 and back, then finish monotonically from 1 to D. Since p is odd both loop sites are nonzero residues. For D=0 with nonzero steps, start with +, insert all zeros and all but one pair via the same loop, then finish with −. Only the endpoint is zero in this case. Exchange signs to undo the initial normalization. This constructs a common optimal ordering in linear time. A dynamic program over the residual counts (charge an internal state exactly when its current displacement is zero mod p) checked all 2,876 nonempty triples 0≤A,B≤11, 0≤Z≤4 at p=3,5,7,11.

## Local passes that cannot be made simultaneous

At p=5 take seven multiplicities 1 and one multiplicity 4, with gap width two throughout. Every internal cut i passes in some ordering: excluding or including the unique 4 gives sums i or i+3, which cannot both be zero mod 5. The final sum 11 is also a unit. Nevertheless every ordering loses at least one internal cut because the lifted walk joins 0 to 6 and must cross 5. The same family at any odd prime uses p+2 copies of 1 and one copy of p−1. Thus the single-cut criterion cannot be iterated as if its witnesses were independently selectable.

This is an exact bounded-step boundary test for one marked affine determinant problem. It gives the first-hit distinction familiar from the Gilbreath staircase in a case where the walk is fully controlled, not a statement about prime gaps or an ordinary mixed tower's first complete rung.
