# An eleven-symbol checksum corrects one wrong phase

For the six-read projection of the [1440-phase witness](https://github.com/eliottcassidy2000/math/blob/dd9a12762ec2a4ed8bc322b6787a7698b3f5a73b/research/gilbreath-cap43-phase-menu-1440-certificate.md), [Euler's independence bound](https://github.com/eliottcassidy2000/math/blob/f8239faca5d1c26d8a872fd880d6f094f8d2a708/research/gilbreath-1440-wrong-phase-trusted-alphabet-10-12.md) rules out nine symbols for a trusted checksum. The following explicit eleven-coloring tightens the optimum to **10 or 11**. The [four-bit XOR construction](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/research/gilbreath-1440-four-bit-checksum-one-wrong-phase.md) remains the simpler encoder.

In decimal switch-word order 0..127, take the following checksum values (eight per row).
```
0 1 3 2 10 2 5 8
8 3 9 10 7 9 6 4
9 4 0 7 8 6 1 10
5 0 4 1 2 10 3 2
3 5 2 6 8 4 5 3
1 7 9 4 2 6 0 1
2 10 1 8 3 0 10 9
6 9 7 2 1 8 4 5
5 7 1 4 3 8 10 3
2 6 0 7 1 4 2 1
10 2 9 8 1 5 4 0
8 1 10 3 7 3 8 5
4 9 1 0 6 1 9 10
10 8 3 5 5 0 8 7
0 6 5 3 9 7 2 4
3 4 9 10 10 2 0 6
```

Verification: reconstruct the 152 successful six-coordinate tapes as in the four-bit replay, preserving their switch-word labels. For each pair with distinct words and phase Hamming distance at most two, the above labels differ. The class sizes in label order are (11,14,13,13,12,11,9,9,12,11,13). This is a static lookup table, not a linear checksum over eleven symbols. A single error in the separately trusted checksum is outside the model.
