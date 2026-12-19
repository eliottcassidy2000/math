# The prime wheel's S₆ outer chart and Zsigmondy's exponent six

This extends the [marked wheel syntheme](https://github.com/eliottcassidy2000/math/blob/636db8d6ae89231e1ed4b6eed75d27837efcbe87/research/littlewood-prime-wheel-marked-syntheme-and-outer-six.md). The analogy is exact at the level of period versus an individual carrier of that period.

Label the holes 1 through 6 in increasing order, by pairs 12,34,56. Rotate these three pairs in order and flip the two sites in each pair. The permutation is g=(1 4 5 2 3 6), a single orbit of length six; g³ is the three within-pair swaps. With the lexicographic pentad numbering from the previous replay, g instead acts as (1 3)(4 5 6), fixing 2. This can also be read without enumeration: the outer action sends the cube (a triple transposition) to a single transposition, and the order-six cycle type with that cube is 3+2+1. The two pentads containing the wheel syntheme are the 2-cycle. This is an auxiliary permutation on hole labels, not a translation of primes or a Gilbreath step.

The primitive-six eigenvalues detect the difference. For the two permutation matrices the characteristic polynomials over Q are respectively

    X⁶−1 = Φ₁ Φ₂ Φ₃ Φ₆,
    (X−1)(X²−1)(X³−1) = Φ₁³ Φ₂ Φ₃.

Both still have operator order six. Moreover the join of the outer 2-cycle and 3-cycle, using their Cartesian product rather than disjoint union, gives one six-cycle again. The global period is therefore preserved even when the named primitive carrier is gone.

## Arithmetic counterpart

In Zsigmondy's theorem for 2ⁿ−1, exponent 6 is the unique exception for n≥2. Here Φ₆(2)=3, an inherited prime with ord₃(2)=2. Also ord₇(2)=3, so the CRT product mod 21 has order six: its unit action has two six-cycles, with no prime of order six. The full modulus 63 has the distinct lifting mechanism ord₉(2)=6. Thus the order-six witness can be assembled either from the old mod-3 and mod-7 clocks together or by increasing the depth of the old mod-3 clock without introducing a new prime. These are not interchangeable descriptions of the same local carrier.

The polynomial computation locates the inherited modes in the two ramified characteristics:

* Mod 3, Φ₆(X)=(X+1)². The single 6-cycle has a length-three Jordan block at −1, but the outer chart has only a simple −1 from its 2-cycle. The block lengths follow from the cycle matrices being cyclic over their respective orbits. This mirrors the arithmetic lift from order 2 mod 3 to order 6 mod 9; it is not a claim that a Jordan block is a prime power.
* Mod 2, Φ₆(X)=Φ₃(X). The original minimal polynomial has (X²+X+1)², whereas the outer one has only X²+X+1 to power one.

This comparison does not imply Zsigmondy's theorem from the outer automorphism or vice versa, and is not an equivalence with Collatz. It supplies a precise invariant to keep in a combined proof model: record whether a period has a primitive carrier, whether it is assembled by taking a least common multiple, and whether it arises only at deeper residue precision.
