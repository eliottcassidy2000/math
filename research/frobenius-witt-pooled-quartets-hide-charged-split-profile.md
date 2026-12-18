# Pooling quartet lengths can hide the split-Witt exponent

The [logarithmic residual law](https://github.com/eliottcassidy2000/math/blob/898b330fe8e9e2c25872016456baca883aa5d27b/research/frobenius-witt-residual-properness-stable-depth-height.md) reads the exact leading loss from the charged split lengths. In the six-node model, even **all 45 named quartet-separation totals** do not recover that loss once the local tree index has been pooled away. This observation is about pooled profiles, not a failure of quartet reconstruction for a single tree.

For a split of six named leaves into shores S and S^c, its contribution to the coordinate ab|cd, for four distinct names, is its length if a,b lie on one shore and c,d on the other, and zero otherwise. Compare two banks of single-edge trees, each edge of length one:

* One tree for every 2|4 split: 15 trees.
* One tree for every 3|3 split: 10 trees (unordered shores).

In the first bank, each named coordinate ab|cd receives exactly two units, from the two possible small shores {a,b} and {c,d}. In the second bank, each also receives two units, according to which of the remaining two labels is assigned to the shore containing a,b. Therefore the entire pooled quartet arrays agree, not just their sums or multisets.

But the split-Witt charges are γ(2)=1/5 and γ(3)=3/5 for g=6. The two pools therefore have charges 3 and 6. In particular no rule, even a nonlinear one, can recover the charge from just the pooled array for arbitrary banks. More generally a permutation-invariant linear combination of the named coordinates can only price a split in proportion to binom(|S|,2)·binom(|S^c|,2), the number of separated quartets; this is not the local charge. Keeping the partition into places before summing avoids the loss.

## Arithmetic version with a finite bank of places

The example is not confined to real length vectors. Choose 25 distinct rational primes ≥7, one for each of the above trees. For a parameter R→∞ choose depth l_p=⌊R/log p⌋ at the designated split. At a designated p, require that names on the smaller shore (either shore if tied) have distinct residues of the form p^l_p times 0,1,2, as needed, modulo p^(l_p+1); place the other names at distinct nonzero residues modulo p. At primes assigned to the other pool require all six names to be separated. Do this independently for two sextuples by CRT. The prescribed local reduced trees then have one internal edge of the required length, with no others. In either sextuple all points are distinct because they are already residue-separated at some designated prime.

Use the same finite union of 25 places to read both sextuples. Each named log-weighted quartet coordinate is 2R+O(1) on both, yet the leading log-loss is 3R+O(1) versus 6R+O(log R) on that bank, by the local comparison. The larger error allows the linear forest factor of a triple clade. Thus even bounded errors in every pooled quartet coordinate can coexist with a loss difference of order R. Nothing here matches the contributions from **unspecified** primes; nor are two exact arithmetic products with the same prime factorizations claimed indistinguishable.

This is the same type of obstruction as the [marked tournament protected fringe](https://github.com/eliottcassidy2000/math/commit/ff3f60e9c9fbfa778a7656dc423888a67bdb961b): the retained named tests can all agree after pooling, while their shared carrier encodes a different join. It is a finite split-model obstruction, not a general shtuka comparison.
