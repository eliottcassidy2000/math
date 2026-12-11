# A surplus symmetry group can see a higher-order palette dependency

At the [minimum signed-group size 2^k](https://github.com/eliottcassidy2000/math/commit/91823ac2068b40ccb2585da3c94bfa0a3a4eae81), only equality of two destination reads matters. Just above this saturation regime, it can matter whether the distinct reads have a higher-order relation. The smallest example has three positions and a group of order twelve: the three pairwise distinct reads on the even-parity plane give universal control, while the three pairwise distinct reads on the full cube do not.

## The cyclic model

Use k≥3 positions on Z/k. The signed group consists of all rotations together with arbitrary **even** sign flips, and has order k·2^(k−1). Start with any sign word x of parity b. For each source j a color supplies a request vector u^(j), so the desired sign at destination i for that color is u_i^(j). Rotation by t can succeed iff the parity of the required sign flips is zero, namely iff
```
Z_t = b + sum_j u_(j+t)^(j) = 0  in F₂.
```
When it succeeds, the even flip is unique. The k cyclic diagonals partition the k² read entries. Consequently
```
sum_t Z_t = kb + sum_j parity(u^(j)).
```
If every palette word has parity b, the right side is zero. For odd k this rules out all Z_t=1, so an admissible rotation always exists. Conversely a palette containing a word of the other parity cannot be universal, since taking that word at every source blocks every rotation.

For the full affine hyperplane U={u: parity(u)=b}, independent uniform source requests make the vector Z exactly uniform on the even-parity subspace. Each independent column contributes a permuted affine parity word; a single column makes the sum uniform in the appropriate coset, and the displayed relation identifies that coset. Thus the number of successful rotations has the law of the number of zero coordinates in a uniform even word. The failure probability is zero for odd k and 2^(−(k−1)) for even k. For unrestricted cube requests Z is uniform on the entire cube instead, so the failure probability is 2^(−k). These calculations concern independent source words, not arbitrary correlations between the choices.

## The smallest higher-order contrast

At k=3 the three distinct nonzero destination reads on U have one relation, their sum is zero on the direction space, whereas the full cube has no relation. Both have exactly the same equality pattern of individual reads. The plane makes the number of successful moves one with probability 3/4 and three with probability 1/4; the cube has failure probability 1/8. Thus the difference is visible to global repair and multiplicity, not to a pair-equality check. Fewer than three distinct nonzero binary forms cannot have a relation other than equality. For k=3 the signed permutation group has order 48, and its smallest allowed subgroup order strictly above 2^3 is twelve, which this model realizes.

The signed group can also be interpreted with any finite regular permutation group in place of the rotations: summing over its k elements still uses each source/destination entry once, and the same parity proof and exact random law apply. No claim is made that these abstract signed actions extend to universal pinned tournament templates.

## Archive draws

- [Integral cyclic palette diagonals](https://github.com/eliottcassidy2000/math/commit/a7b09ee91281a83856dde0fc03f4e80ddfe844e3): partition the destination table by rotations rather than testing the columns separately.
- [Even/odd tournament count partition](https://github.com/eliottcassidy2000/math/commit/213cb7cab8e187f5b9bc7615ec962cca1a65b21e): track the relation that survives after all rotation demands are summed.
- [Petersen's second linear guard](https://github.com/eliottcassidy2000/math/commit/e01da10425d22578f72fa3d6e7c1456082152948): compare distinct linear reads with genuinely independent collections.
