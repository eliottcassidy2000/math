# Minimum local Gram rows can force linear global height

The [square-root construction with spare rows](https://github.com/eliottcassidy2000/abstract-structures/blob/169fcd00dc32c0dff8f697fce86b1f30a2177af8/two-layer-gram-repair/square-root-height-extra-rows.md) asks whether the minimum local row budget can always attain square-root height. No: take the fixed original matrix L=[1], any prime p≡1 mod 4 (e.g. 5), and M=p^k. Its minimum local row count is one at every depth. With just that row, however:

1. The minimum integer height is at least M/(2p) at infinitely many depths.
2. For each fixed A≥0 the inequality height≤k^A sqrt(M) holds at only O_(p,A)((log N)^2) depths k≤N (O_p(log N) when A=0). In particular even an arbitrary fixed polynomial allowance in the digit depth fails on a density-one set of depths.
3. Three rows suffice for height <sqrt(2M) at *every* depth. No claim about the optimum two-row case is needed.

These conclusions hold with the same marked p-adic branch throughout; switching to the other branch cannot improve the absolute height.

## The centered lift proves the lower bounds

Fix either root of −1 modulo p and Hensel-lift it compatibly. Let x_k be the integer representative centered in [−p^k/2,p^k/2]. All roots modulo p^k are x_k and −x_k in this interval, so the exact one-row height is |x_k|. Compatibility is x_l≡x_k mod p^k for l≥k.

When the lift changes at the next digit, |x_(k+1)−x_k|≥p^k and |x_k|≤p^k/2, hence |x_(k+1)|≥p^k/2=M_new/(2p). There must be infinitely many changes, because an eventually constant integer would have square equal to −1. This argument is not a distributional prediction about p-adic digits.

For the count, consider accepted k in [K,2K], and set C=(2K)^A. For two accepted k<l with *different* representatives,
```
p^k ≤ |x_l−x_k| ≤ 2C p^(l/2),   hence l ≥ 2k−2 log_p(2C).
```
For sufficiently large K the distinct accepted representative groups are therefore separated by at least K/2 when one takes an accepted index in each group, so there are at most three groups in that dyadic block. For a fixed representative x used at accepted k≤l, the positive integer x²+1 is divisible by p^l and bounded above by C²p^k+1, so l−k≤log_p(C²+1). Each group has O_p(1+A log K) depths. Sum over dyadic blocks to obtain the claimed bounds. The representative need not change with any specified frequency; the proof handles long constant stretches exactly.

A slightly different aggregate bound holds for a fixed exponent β between 1/2 and 1. The upper density of depths k with |x_k|≤p^(βk) is at most 2−1/β. To see this, partition depths into constant-representative runs. A run starting at s after a change has p^s/(2p)≤|x_s|≤p^s/2, and can end no later than 2s+O_p(1) because p^k divides x_s²+1. Accepted depths start no earlier than s/β−O_p(1). In any prefix of that run, the accepted fraction is maximized at its longest possible end, giving at most (2−1/β) times the prefix length plus O_(p,β)(1). To sum error even if there are linearly many short runs, charge it only to runs with an accepted depth: those runs, except a finite initial segment, have length at least c_β s through their first accepted depth, so their starting indices increase by a factor bounded away from one. The total error is O_(p,β)(log N).

## Three-row upper bound

Since p≡1 mod 4, 2M−1≡1 mod 8. It is not of the form 4^a(8b+7), so Legendre's three-square theorem writes 2M−1 as a sum of three squares. These are three repair coordinates of size <sqrt(2M), making the total Gram exactly 2M. If permitted four rows, the four-square theorem gives height ≤sqrt(M−1) by aiming at Gram M itself.

The gap is between the representative height in one marked branch and a short vector after opening new coordinates. It is not a new failure of CRT consistency, or an obstruction to all comparisons. Archive bridges: [a Witt digit fiber with a hidden extra bit](https://github.com/eliottcassidy2000/math/commit/cf137a55b70ab0d6cf0af4ef2238db6400b68c97), [the fixed-twist gap between height shells](https://github.com/eliottcassidy2000/math/commit/275b1978e4ac726307db8b3adb0c5c3af52d1441), and [the Fermat noisy residue trie](https://github.com/eliottcassidy2000/math/commit/5571e34075fb0f699ee41b48b517c9552289a7bc).
