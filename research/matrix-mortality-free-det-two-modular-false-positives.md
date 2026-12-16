# All modular tests fail to characterize mortality even in a free determinant-two bank

Strengthen the [directed modular false-positive example](https://github.com/eliottcassidy2000/math/blob/c1f4a9fc3b47b35d75d909f42719b31a1da000c8/research/matrix-mortality-three-generators-projective-seam-and-false-local-positives.md). Consider three integral 2×2 matrices
```
A=[[2,0],[0,1]],   B=[[2,1],[0,1]],   R=[[1,0],[1,0]].
```
The two nonsingular generators have determinant 2, cannot be projectively normalized to rational determinant ±1, and generate a **free monoid**. Still the bank is immortal over Z and mortal modulo every N≥2. In fact the modular minimum word lengths can be computed exactly.

A word W of length k in A,B has the uniquely encoded form [[2^k,d],[0,1]] for 0≤d<2^k. Its slope distinguishes lengths and its offset is the binary word, proving freeness. The rank-one seam reads
```
R W R = (2^k+d) R .
```
All these integers are positive. A word with at least one R has a nonzero rank-one product after stripping its invertible outer factors, and words with no R are invertible over Q. Thus mortality over Z is impossible. But choosing the binary word for N after its leading digit gives RWR=NR. This is one physical word modulo N, not a different witness for every prime factor of N.

**Exact modular word length.** For an N with an odd prime factor it is floor(log₂ N)+2. A word with no R cannot vanish (its bottom-right entry is one); with just one R the bottom-left entry is a power of 2, again impossible. A word of length L with s≥2 separators has bottom-left entry
```
2^b · product over its s−1 interior blocks of (2^k+d),
```
where b is the trailing A/B block length. Each positive scalar in the product is strictly less than 2^(k+1). Thus the bottom-left entry is strictly less than 2^(L−1), even allowing an initial block. For divisibility by N this forces L≥floor(log₂ N)+2, attained by the binary witness. If N=2^j then RA^j vanishes modulo N in length j+1; the same bottom-left bound, weakly for a word with one R, proves minimality.

The sharp failure is already inside the two-invertible, one-rank-one case left after the elementary small-cell reductions. The uniform modular witnesses come from binary digit coding, while the obstruction is the additive orientation of the persistent positive projective orbit. This uses none of the unattached local choices that the common CRT checks eliminate in the Collatz certificates.
