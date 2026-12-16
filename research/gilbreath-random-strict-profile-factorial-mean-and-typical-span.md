# A typical strict full profile has factorial minimum span

For exactly d+1 increasing integer labels, choose uniformly a strict signed comparison profile with the order-one sign positive. Equivalently, in the [backwards integration](https://github.com/eliottcassidy2000/math/blob/d3fa549322ea4b5c3dd8aaffdc9ea78e1ea7cab3/research/gilbreath-worst-shortest-orientation-word-boustrophedon.md) make independent fair ascending/descending choices. Let S_d be the span of the shortest catalogue realizing that profile. Then
```
E S_d = d! 2^(1−d) Σ_(j=0)^(d−1) 2^j/j!
      ~ 2 exp(2) d! / 2^d.
```
This factorial scale is **not** just a few expensive profiles dominating the mean. In the natural coupling by a single infinite stream of integration choices,
```
log S_d = log(d!) − O(d) almost surely.
```
The distribution is uniform on direction words, not on catalogues, primes, or sieve choices.

## Exact mean

Suppose the sorted input x of length m has total S. For each new index i, its ascending and descending prefix sums together equal S plus the extra contribution from overlap, or S minus the missing middle if the prefixes are short. Pair output index i with complementary index m−i. Across both choices their total is 4+2S. Thus the expected next span conditional on the entire row is (m+1)(1+S/2). Starting at S_1=1 gives the displayed mean. Equivalently its EGF is x exp(x)/(1−x/2).

## Almost sure lower bound by renewal blocks

Decompose the integrations into a finite initial segment and blocks consisting of one descending integration followed by ℓ ascending integrations. Start beyond length eight, at a descending step. The run lengths ℓ have independent geometric law P(ℓ=j)=2^(−j−1). Handle the final incomplete block by truncating its run length.

Suppose such a block starts with length m≥8 and total S. After the descending step the sorted row y satisfies y_i≥i S/m for 0≤i≤m, because its first i inputs were the largest i of the preceding row. Take the indices between ceil(m/4) and floor(m/2), at least m/8 of them. Each y_i there is at least S/4. After ℓ ascending steps, the coefficient of y_i in the final sum is binom(m+ℓ−i,ℓ), from iterated strict prefix sums. These indices therefore give the lower bound
```
S_after ≥ S · [product_(j=1)^(ℓ+1)(m+j)] / [32·2^ℓ·ℓ!·(ℓ+2)].
```
For the first ℓ factors use m−i+j≥(m+j)/2, and absorb the last factor using (m+ℓ+1)/m≤ℓ+2. Across blocks the numerator products telescope to a factorial ratio. The negative log denominator has finite expectation under the geometric law, so its total is O(d) almost surely by the strong law; a truncated last block contributes no more than the corresponding full block. The fixed initial segment affects only a finite random constant. The upper bound follows from S_(m+1)≤(m+1)(1+S_m), which gives S_d=O(d!) deterministically. The exact mean and the summable Markov tail also give limsup d^−1 log(S_d/d!)≤−log 2 almost surely.

Archive analogies: one-hot erasure charts distinguish local and joint cost; marked affine prime blockers distinguish model addresses from their support; twin-sandwich cyclotomic records separate local geometry from a shared operator. Here the mean uses a two-way symmetry, and the typical theorem keeps whole random blocks so a large mean cannot stand in for a typical estimate.
