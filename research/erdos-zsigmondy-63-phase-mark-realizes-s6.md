# A phase mark at the Zsigmondy exception gives an actual S₆ action

The [63-clock archive](../05-knowledge/results/zsigmondy_two_way_clock_marked_63_paths_20261208.md) distinguishes a fresh prime, an exact-period orbit, and a marked path. The [unpaid wheel and S₆ comparison](erdos-gilbreath-wheel-two-unpaid-steps-and-s6-tower-mark.md) distinguishes a constant apex from a fixed marked state. There is also a concrete bridge between the two appearances of six: the **unit part** of the modulus-63 doubling clock, with its mod-9 phase retained, has an exact natural S₆ of equivariant relabelings. The outer automorphism of this S₆ cannot be induced by relabeling the underlying clock states.

## The six labels and their stabilizers

At the [Zsigmondy exception for the base-two sequence](https://zenodo.org/records/2131326), 2^6−1=63=3²·7 has no primitive prime: 2 has orders 2 and 3 modulo 3 and 7. Yet its order modulo 9 is six, and its order modulo 21 is six by combining the periods 2 and 3. The old nine-necklace split is one lift-only orbit (reduced modulus 9), two CRT-only orbits (reduced modulus 21), and six unit orbits retaining both coordinates (reduced modulus 63).

On the 36 units modulo 63 choose coordinates i in Z/6 and b in (Z/7)× by
```
x = 2^i       (mod 9),
x = 2^i b     (mod 7).
```
These coordinates exist and are unique: 2 generates the units modulo 9, and CRT determines x. Doubling sends (i,b) to (i+1,b). Each of the six unit orbits thus has one canonical representative x≡1 mod 9, whose residue b is its name. Every equivariant permutation of the 36 states has the form
```
(i,b) -> (i+a_b, sigma(b)),  a_b in Z/6, sigma in S_6.
```
Marking x mod 9 pointwise forces every a_b=0, leaving exactly the natural diagonal S₆, acting by the same permutation of the six names on each of the six phases.

A **different** mark, x mod 21 pointwise, forces a_b even and 2^a_b sigma(b)=b modulo 7. Thus sigma must preserve the two cosets of <2>={1,2,4} in (Z/7)×. Each such sigma uniquely determines the even phase shift on each b, and the allowed group is S₃×S₃. Marking both projections leaves only the identity, since lcm(9,21)=63. The stabilizer distinction is about the two actual projections, not multiplying or comparing counts detached from the states.

## Which automorphism lifts?

On the six names, the outer automorphism of S₆ exchanges the transposition class with the triple-transposition class. In the 36-state action a transposition exchanges six pairs of states and fixes 24; a triple transposition exchanges 18 pairs and fixes none. Consequently **no** ambient permutation of the 36 states can conjugate the natural diagonal S₆ by an outer automorphism: cycle type is unchanged by conjugation. Inner automorphisms do lift, via the marked S₆ action itself. Thus the abstract automorphism tower gains an outer coset at six, while the physical phase-marked clock does not realize it. This matches the wheel's lesson at a structural level: retaining only the apex or only prime support can hide actual changes, and a more informative mark can distinguish the states without manufacturing a dynamical equivalence.

This does not identify the actual prime block with these 36 states, prove a Collatz/tower equivalence, or turn Zsigmondy’s theorem into a rule for Gilbreath payments.
