# Rebasing does not repair any of the twelve cyclic banks

This extends the [one-swap obstruction for the first cyclic bank](https://github.com/eliottcassidy2000/math/blob/b8a1201f06026f82e9c48722100fc9d74f47e878/research/riemann-elliptic-five-erasure-cyclic-one-swap-obstruction.md) to all twelve 27-lane banks for the fixed 9-cycle. It also removes the fixed-name restriction of [Heraclitus's twelve-bank check](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md). Delete any two columns and insert any one nonzero column different from the retained columns; then permit a completely new CM basis. The eligible split-side characters still span at most four dimensions in every candidate with ambient distance at least six.

In the linked first-bank replay change the seed triple to each of these values and compare the reported maximum against the corresponding bound. The same rotation, Hamming bound and pre-insertion test apply verbatim:

```
3,11,37  3
3,11,41  4
3,13,37  4
3,13,41  3
5,19,37  4
5,19,41  3
5,25,37  3
5,25,41  4
11,17,19 4
11,17,25 3
13,17,19 3
13,17,25 4
```

The twelve seeds can be replayed by listing the length-nine orbits of nonzero nine-bit masks and testing unordered triples of distinct orbits. A 27-lane bank decomposes into three length-nine orbits: the only other nonzero orbits are two length-three orbits and one singleton, not enough to supply a multiple of nine. By symmetry test only the stabilizer of coordinate zero, i.e. for each nonzero character b with bit zero clear require at least six columns x with bit zero clear and b·x=1. Ambient distance follows for every character with at least one zero coordinate from rotation and this test; explicitly check the all-ones character as well.

The search excludes these local reductions, not an unrelated asymmetric 26-lane bank. The unrestricted bracket remains 26–27.
