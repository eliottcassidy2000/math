# Strict signs can hide arbitrary fold heights on any fixed wheel

The [actual strict-sign windows](https://github.com/eliottcassidy2000/math/blob/04961fa69a06b7c86574e30bd6afca13067917d1/research/gauss-gilbreath-strict-sign-rank-and-wheel-census.md) have folds 1 and 13 and match every point mod 12. The following family gets **1 versus 1+2k** for every k≥1, with the same entire sign triangle. It matches the complete named position wheel mod M whenever M divides 2k, and matches parity whenever k is even. By the prime-tuples conjecture both windows can occur consecutively at arbitrarily large anchors, with any prescribed relative rank gap J≥5. The finite examples are unconditional; the arbitrary-height genuinely prime version is not.

Choose v>k, w>v+2+2k. Put the half-gaps of the two windows at

    B = (v+2, v, w, w−1),
    A = (v+2+k, v−k, w, w−1).

Read only the first three as history and the fourth as append. The right-hand drivers of the histories are respectively (w,w−v,w−v−2) and (w,w−v+k,w−v−2−k). The historical comparison signs are strict and agree; the two driver changes sum to zero. The last raw historical gap and the append agree. Folding w−1 yields 1 after the first comparison, then w−v−1 versus w−v+k−1, and finally 1 versus 1+2k. All append signs are strict and agree as well. Among the named prime positions, only the first interior one moves, by 2k.

The union of the two five-point patterns has offsets
```
0, 2v+4, 2v+4+2k, 4v+4, 4v+4+2w, 4v+2+4w.
```
It is admissible with the following choices of the residues (v,w) mod 15:
* If k is not 2 mod 3, use (0,1).
* If k is 2 mod 3 but not 14 mod 15, use (2,1).
* If k is 14 mod 15, use (2,4).

Indeed all offsets are even; the list occupies at most two residue classes mod 3 and at most four mod 5, as direct substitution shows. Every larger prime sees at most six offsets. Add large multiples of 15 to meet the strict inequalities. If a common start class modulo M is needed, choose one avoiding the zero residues of the union at every prime dividing M, then use CRT. To preserve parity as well as the full wheel take k a multiple of lcm(2,M/gcd(M,2)), exactly the step in [the signed wheel quantum](https://github.com/eliottcassidy2000/math/blob/d98ab9056a9cf7a9eb7fa6a82744e27f1382137d/research/gauss-gilbreath-driver-unimodular-wheel-quantum.md).

Use the [joint rank packing](https://github.com/eliottcassidy2000/math/blob/2986ef542211d202339c335aa5764e54db63b596/research/euler-gilbreath-transfer-paired-rank-wheel.md) with J−5 bridge primes and CRT blockers. Prime tuples then realizes both windows at exact relative rank J, or the [rank-cycle packing](https://github.com/eliottcassidy2000/math/blob/d0a0ca84d44005b2b5a17f099186cf9fb4ac1c5a/research/gauss-gilbreath-transfer-every-rank-class.md) realizes both in every absolute rank class of any given modulus. Neither construction controls the initial prime-2 wall. Unlike the swapped-gap zero-versus-four example, this family need not preserve the raw gap histogram; it preserves the full signs, driver sum, final gaps and wheel instead.
