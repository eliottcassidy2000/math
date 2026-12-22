# The natural 24-class checksum cannot be relabeled into five noisy bits

The [six-bit XOR-linear solution](https://github.com/eliottcassidy2000/math/blob/fe1c38ca0af0d15353d0b1f7155c9ae67a97aaf0/research/gilbreath-1440-six-bit-linear-checksum-joint-mixed-faults.md) corrects one wrong coordinate plus one announced erasure across phases and check bits. A nonlinear five-bit solution, if it exists, cannot simply relabel the [symmetric 24-class trusted checksum](https://github.com/eliottcassidy2000/math/blob/7dcbd3c32121eee0e9ba50848897246e2d131f00/research/gilbreath-1440-exact-24-symbols-one-error-one-erasure.md).

Indeed that partition contains the following six classes, listed in its seed-major ordering with XOR shifts (0,4,8,12,64,68,72,76):

```
index  class
 0     0,28,101,123
 2     8,20,109,115
12     65,70,108,122,11,53
14     73,78,100,114,3,61
20     81,86,106,27,39,60
22     89,94,98,19,47,52
```

Every pair has at least one pair of words at minimum phase distance one. In upper-triangular pair order, these witnesses are:
```
(0,8) (123,122) (101,100) (28,60) (123,89)
      (109,108) (115,114) (115,81) (20,52)
                (65,73)   (65,81)  (53,52)
                          (61,60)  (73,89)
                                   (81,89)
```
They can be checked using the successful phase tapes in the [four-bit certificate](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/research/gilbreath-1440-four-bit-checksum-one-wrong-phase.md), taking minimum Hamming distance between all tapes for the named two words. For a pair of words with phase distance one the check labels must differ in at least three bit positions, because the combined required distance is four. So these six class labels would be six words in the binary five-cube, with disjoint radius-one balls. Each such ball has six vertices and 6*6>32. This rules out every five-bit labeling of this partition without a search over its bit labels.

The obstruction is conditional on retaining the 24 trusted classes. A general nonlinear five-bit encoder can split or rearrange them. The distinction is between finding a good checksum partition and finding a partition whose nearby classes admit a binary metric. No claim is made about prime occurrence.
