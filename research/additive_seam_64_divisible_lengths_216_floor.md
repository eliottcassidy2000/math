# The unrestricted 64-row additive seam has at least 216 bad pairs

This combines the [32-row gap excluding 50 and 64-row cross-cost dichotomy](https://github.com/eliottcassidy2000/abstract-structures/blob/02e52e4eb6e6da11ae7ffd57b355b9860eb4a150/matrix-tournament/additive-repair-gap-at-thirty-two-rows.md) with [Euler's divisible-code treatment of the previous 206 case](https://github.com/eliottcassidy2000/translations/commit/47e722fe931c94fc66ec16410135d0bf0782183d). The new unrestricted bracket is **216–224**. The argument below uses no code classification.

Put the rows at x∈F₂^6 with arbitrary row covectors L_x. For a nonzero direction d let m_d count bad unordered pairs {x,x+d}. The bad bit on such a pair is 1+(L_x+L_(x+d))(d). Write M=Σ_d m_d.

If any 32-row affine hyperplane is optimal, the known cross-cost bound already forces M≥224. Otherwise, by the gap result, each 32-row half has at least 52 errors: its error count is even since every nonzero direction in it occurs once at each vertex, and the constant bit has even total. The same even parity holds on all 64 rows.

## Compress hyperplane excess to an effective-length code

For each nonzero linear functional h define a_h by
```
Σ_(h(d)=0,d≠0) m_d = 104 + 2a_h,   a_h≥0 an integer.
```
The left side sums the counts in the two affine halves. Every d lies in 31 nonzero kernels, so
```
A=Σ_h a_h=(31M−6552)/2.
```
The Walsh transform of m at h≠0 is 208−M+4a_h. At d≠0 invert and use Σ_(h≠0)(−1)^h(d)=−1, to obtain
```
m_d = M−208−A_d/8,   A_d=Σ_(h(d)=1) a_h.
```
Thus A_d is divisible by eight. More strongly, summing the bad bit over its 32 distinct pairs gives m_d ≡ ℓ(d) mod 2, where ℓ=Σ_x L_x; every row contributes once and the 32 constants cancel. Since M−208 is even, A_d≡8ℓ(d) mod16. Form a generator matrix with a_h copies of the nonzero column h, and if ℓ≠0 add eight copies of ℓ. All resulting word weights are divisible by 16, and it has no zero column. The effective length is A or A+8. This is a useful concrete instance of [divisible-code length obstructions](https://arxiv.org/abs/1707.00650); the four small lengths needed here can be excluded directly.

## Exclude the remaining two candidates

The hyperplane averaging inequality implies M≥212 and M is even. If M=212 the possible effective lengths are 10 and 18. If M=214 they are 41 and 49. None is possible for a 16-divisible binary code with no zero columns.

For the short proof, in any nonzero effective-length column multiset the average evaluation weight over all linear functionals is half its length. If all weights are Δ-divisible, restriction to the zero half of a word of weight w leaves a (Δ/2)-divisible multiset of length n−w. Indeed the restricted weight of any word v is [wt(v)+wt(v+w_word)−wt(w_word)]/2. The surviving columns are still nonzero in the smaller row space (the supporting vectors already lie in that hyperplane).

* Length 10 is below the minimum positive weight. Length 18 has a word of weight 16, leaving a forbidden positive length 2 at divisor 8.
* Length 41 has average 20.5 and maximum possible weight 32. A word of weight 32 leaves length 9 at divisor 8. A weight-eight word there would leave length 1 at divisor 4.
* Length 49 has a word of weight at least 32. Weight 48 leaves length 1 at divisor 8 immediately; if there is no such word, weight 32 leaves length 17 at divisor 8, where weight 16 leaves length 1 at divisor 4.

Hence M≥216. Averaging over affine six-flats transfers the density floor to every rank at least six:
```
bad pairs / all pairs ≥ 216 / binom(64,2) = 3/28.
```
The pullback upper bound stays 224 at 64 rows. The inequalities do not assert existence at 216, or any prime cancellation. The new ingredient is that a nonnegative Fourier excess is not merely divisible term by term: the compatible direction parities force it to be a full effective-length code.
