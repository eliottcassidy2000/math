# Six with no new prime is not six with no new orbit

This joins the [marked six-hole Gilbreath witness](https://github.com/eliottcassidy2000/math/blob/6a09fc1d1dd86062cff884af0fb3d4e92c5c3f20/research/riemann-gilbreath-six-hole-s6-marked-obstruction.md) to the archive's [63 and marked clocks](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/zsigmondy_two_way_clock_marked_63_paths_20261208.md) and [Zsigmondy's exception](https://zenodo.org/records/2131326). It does not identify the prime wheel with a field or turn the fold into an automorphism.

At exponent six the Mersenne value is 63=3²·7. The primes 3 and 7 first occur at exponents two and three, so six has no primitive **prime** divisor. But 9 is a new prime-power mark: the first e>0 with 9 dividing 2^e−1 is e=6. Also 21 has order-six doubling, combining the old phases of lengths two and three. Thus the two ways of retaining extra information already differ: a new power of an old prime, and a simultaneous phase of two old primes.

## Use the very same marked involutions

Relative to 18,540,463 the matching pairs of wheel holes are (4,6),(10,12),(22,24). Let σ be the six-cycle (4,10,22,6,12,24). Its cube is the simultaneous three-swap μ, and the retained old pair is the one-swap τ=(22,24). The outer S6 map can be chosen to send μ to τ as in the preceding note. The image ρ of σ has order six and cube a transposition; its cycle type must therefore be (3)(2)(1).

Now label a normal basis of F_64 over F_2 in the order of σ. On the six binary coordinates, σ is genuine Frobenius. Apply the outer relabeling to the *permutation of basis labels*, not to field multiplication. For any label permutation g, a binary vector fixed by g is constant on each label cycle, so its nonzero fixed count is 2^(number of cycles of g)−1. The exact table is

| clock | fixed by step 1 | fixed by step 2 | fixed by step 3 | fixed by step 6 |
|---|---:|---:|---:|---:|
| σ, genuine Frobenius | 1 | 3 | 7 | 63 |
| ρ, outer-twisted coordinate permutation | 7 | 15 | 31 | 63 |

Subtracting proper periods and dividing by orbit size gives respectively (1,1,2,9) and (7,4,8,4) orbits of lengths (1,2,3,6). Both have order six on the same 63 nonzero vectors; they differ even on how many full-period orbits exist.

The change from 7 to 31 fixed nonzero vectors at step three is a multiplication obstruction, not just a different choice of field basis. The twisted cube cannot preserve **any** group operation on these 63 nonzero states: its 31 fixed states would form a subgroup, but 31 does not divide 63. In particular it cannot be a field automorphism. Its action on the underlying binary vector space remains perfectly valid.

## The 7,21,63 split inside the genuine clock

The proper subfield multiplicative groups have sizes 3 and 7 and generate the order-21 subgroup of the cyclic group of order 63. Of its 21 elements, precisely 12 lie outside those two subgroups (their union has size 9); these give two of the genuine six-orbits. The other 42 elements, in the other two cosets of the order-21 subgroup, give seven more six-orbits. Frobenius swaps those two cosets since doubling on a quotient of order three is inversion. Equivalently the full-period elements have multiplicative orders 9,21,63, contributing 6+12+36=54 elements.

So the exact analogy is a distinction between a coarse invariant and the marked structure it forgets. A prime-support read forgets new six-orbits; a same-size same-order read forgets the fixed counts; the wheel hole count forgets adjacency and does not force payment. There is no implication between absence of a primitive prime and existence of the outer automorphism.
