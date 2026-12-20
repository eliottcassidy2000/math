# Every finite Smith layer of ordinary translations splits into periodic degree blocks

The [corrected binary second layer and exact third layer](https://github.com/eliottcassidy2000/math/blob/558ceef223e1959e5a259a15e4ee4e8f1e010a25/research/project11-binary-second-and-third-smith-layer-correction.md) exhibit periodic cutoff counts. This kind of period is forced at **every** finite precision, for arbitrary ordinary integral translations, not just the first mixed layer. It also gives an exact block formula with total-degree cutoffs in several variables.

Let p be prime and B=p^k. Work in the monic falling factorial basis, in one variable or a tensor product of d variables. Let A be any fixed finite integral linear combination of integer translation operators (in particular any product of translation differences, and any sums of such products). Under a total-degree cutoff <N, its reduction modulo p^k is a direct sum of identical marked box blocks and their truncated copies. There is no interaction between different boxes of exponent vectors with side length B.

## Why every cross-box coefficient vanishes

Write f_e(x)=∏_i (x_i)_(e_i). Under translation by t the coefficient at f_(e−j) is
```
∏_i binom(t_i,j_i) (e_i)_(j_i),   0≤j_i≤e_i.
```
The binomial factors are integers even for negative shifts. Within one box, replacing e_i by e_i+B leaves each coefficient unchanged modulo p^k because the falling factorial is an integral polynomial. If the output exponent in some coordinate crosses a box boundary, then the numerator of (e_i)_(j_i) contains the crossed multiple of B, so the entry vanishes modulo p^k. These two statements are both true in the same marked falling-factorial basis. They survive sums and products, since every integral combination of translations is in the same translation algebra. The degree cutoff only selects the subset of available coordinates in the last boxes; it does not require changing the basis separately at different p.

## Exact count at any layer

For a fixed k let C_k(n) be the number of Smith factors with exponent <k in the reference box 0≤e_i<B, restricted to |e|<n. The matrix is regarded over Z/p^k, so factors of exponent ≥k and zero factors are both invisible and are not counted. For degree <N in d variables the cumulative count is exactly
```
Σ_(j≥0) binom(j+d−1,d−1) · C_k(N−Bj).
```
Indeed a box indexed by b∈N^d has local cutoff N−B|b|; there are binom(j+d−1,d−1) such boxes at |b|=j. The sum is finite with C_k(n)=0 for n≤0 and C_k(n) constant for n≥d(B−1)+1. This yields eventual quasipolynomial cutoff counts on residue classes modulo B. An individual valuation v can be computed directly in blocks of side p^(v+1) by counting the p^v factors of each reduced block, not by comparing unrelated lattices constructed for two different moduli.

In one variable the count at a fixed valuation v is particularly simple:
```
count_v(N) = floor(N/B)·count_v(B) + count_v(N mod B),   B=p^(v+1).
```
Thus an increase by B adds the same full-block multiplicity at every cutoff. The formula asserts a period for the increment, not that the least period must be B.

For example, with one odd and one twice-unit step the **fourth** binary layer (valuation 4) has B=32, five factors per full block, and remainder counts at N=0,…,31 equal to
```
0,0,0,0,0,0,1,1,1,2,1,1,1,1,2,2,
2,2,3,3,3,3,4,4,4,5,4,4,4,4,5,5.
```
This finite table is computed by [Shannon's exact bidiagonal matching rule](https://github.com/eliottcassidy2000/math/blob/b87a6f21c1a9da96f6efcfc29ddf8bfd4c1fbb15/research/shannon-project11-mixed-binary-translation-smith.md), using weight v₂((e)_2)+1 on the diagonal and v₂((e)_3) on the superdiagonal. The block identity makes the finite table exact at all larger cutoffs. The same extension applies to [the two-even-step run formula](https://github.com/eliottcassidy2000/math/blob/2987cb08fe6ea67d5b1d27c215cc8ca18df4e1f6/research/project11-two-even-steps-full-mixed-smith.md).

[Hadamard's mixed first-layer block](https://github.com/eliottcassidy2000/math/blob/a2c0539359e19103b18a3454d93c4f238d438a5b/research/hadamard-project11-mixed-first-layer-all-multiplicities.md) and [Shannon's partial cutoff count](https://github.com/eliottcassidy2000/math/blob/2bee7f7715ee6ea42c4483b154c1dde12255ebce/research/shannon-project11-mixed-first-smith-all-depths.md) compute finer internal multiplicities for the first forced layer. The present theorem is about a universal finite-precision block decomposition of the unnormalized ordinary operator. [Residue-tree Smith precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) likewise requires a common integral order, and the [marked height comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) is a reminder that finite local blocks alone do not supply a global height inequality. This is ordinary polynomial translation, not higher Witt gluing.
