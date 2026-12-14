# Twelve marked folds recover the next merger bit of a seven-gap packet

The [two-hot prime seam](https://github.com/eliottcassidy2000/math/commit/832a7dd7a9b113296c52f0e4f2e5308783aadfdb) leaves the signed correction \(C=L_k-R_k\) between the outer-gap difference and the first merged height. [Euler's Pascal parity](https://github.com/eliottcassidy2000/abstract-structures/commit/05dcc1f3278d32351495d0a031267399a0f89445) shows this correction is always even at width \(k=2^s-1\). The *next* bit is an exact sparse signed-Pascal read, and actual prime packets show it is not determined by the original parity word.

Write \(b_i\) for the integer seed, \(x^{(j)}=D^j b\), and \(C=L_k-R_k\), with the same left and right endpoint sums as before. For stage \(u=1,\ldots,k-1\) and horizontal index \(j=0,\ldots,k-u-1\) define
\[
e_{u,j}
={\bf1}_{x^{(u-1)}_j<x^{(u-1)}_{j+1}}\cdot
\big(x^{(u-1)}_j+x^{(u-1)}_{j+1}\bmod2\big)
\quad\text{in }\mathbb F_2.
\]
This is the arrow of the magnitude comparison, but retained only when the parents have different parity. Ties and same-parity comparisons cost no bit. For \(k=2^s-1,\ s\ge2\),
\[
\boxed{\quad
\frac{L_k-R_k}{2}\equiv
b_0+b_{2^{s-1}-1}
+\sum_{u=1}^{k-1}\sum_{j=0}^{k-u-1}
\binom{k-u+1}{j+1} e_{u,j}\pmod 2 .
\quad}
\]
The number of eligible arrow positions is exactly \(3^s-2^{s+1}+1\): **12** at width seven, **50** at width fifteen, **180** at width thirty-one. One can first use the raw parity tape to see which eligible positions actually need orientation. This is a read of selected folded cells, not a claim that the selected magnitudes can be inferred from raw parity.

## Signed Duhamel proof

Let \(S\) shift the columns to the left. Modulo four the forward row update is
\[
x^{(u)}=(I-S)x^{(u-1)}+2e_u .
\]
Indeed \(|z|-z=0\) for \(z\ge0\) and \(-2z\) for \(z<0\); its contribution modulo four is twice the sign gate on odd \(z\). Compute \(L_k\) from the original tape, and \(R_k\) as a left endpoint sum from the reversed tape. At the reflected position the reverse sign gate, expressed in original coordinates, is \(e_{u,j}+p_{u,j}\bmod2\) where \(p_{u,j}=x^{(u)}_j\bmod2\). Opposite orientations differ precisely when the output parity is odd.

Hockey-stick summation of the signed linear powers gives the raw coefficient in \(L_k\) as \((-1)^j\binom{k}{j+1}\), and in \(R_k\) as \((-1)^{k-1-j}\binom{k}{j}\). The coefficient on the error at \((u,j)\) in the two sums, after removing the common factor two and reducing mod two, is respectively \(\binom{k-u}{j+1}\) and \(\binom{k-u}{j}\). Hence the retained orientation coefficient is their Pascal sum \(\binom{k-u+1}{j+1}\). The additional reflected-gate term is the linear form
\[
\sum_{u=1}^{k-1}\sum_{j=0}^{k-u-1}\binom{k-u}{j}p_{u,j}
\]
over the binary field.

Now \(k\) is odd, and modulo four \((1+z)^{2^s}=1+2z^{2^{s-1}}+z^{2^s}\). Dividing by \(1+z\) shows that the raw coefficient difference before the reflected-gate term is two at every site except the center \(2^{s-1}-1\), where it is zero. For the reflected-gate term itself, the binary coefficient polynomial in the input is
\[
\sum_{u=1}^{k-1}(1+z)^u((1+z)^{k-u}+z^{k-u})
=\sum_{j=1}^{k-1}z^j .
\]
The first summands \((1+z)^k\) occur an even number of times. Summing the remaining geometric expression, using \((1+z)^k=\sum_{j=0}^kz^j\), gives the stated polynomial. Adding the deterministic masks leaves precisely the first and central seed bits. Finally Lucas's theorem counts the orientation-mask positions as \(\sum_{n=2}^{2^s-1}(2^{\operatorname{pop}(n)}-2)=3^s-2^{s+1}+1\). Equivalently the count obeys the scale recurrence \(N_s=3N_{s-1}+2^s-2\): three inherited bins and a boundary contribution, not a dense quadratic bank.

## Two all-consecutive-prime packets with the same parity read and different merger bits

In the following table, \(A,B\) are the outside half-gaps and \(b\) comprises the seven central half-gaps. All the named prime packets are consecutive, as checked by the replay. In both rows the central-start residue is 11 modulo 105, the raw parity word is \(1101010\), and \(A-B\equiv2\bmod4\).

| Central start | \(A\) | Central half-gaps | \(B\) | \(L_k,R_k\) | Merger |
|---:|---:|---|---:|---|---:|
| 571841 | 15 | \(3,3,4,3,2,1,2\) | 13 | \(8,4\) | 2 |
| 929051 | 11 | \(3,1,2,3,4,3,2\) | 13 | \(10,4\) | 8 |

Here \(A\ge L_k\) and \(B\ge R_k\), which is the exact nonnegative-subtraction guard needed up to the merger, since the charges are cumulative and nonnegative. The first correction is 0 modulo four and the second is 2 modulo four. Accordingly the marked dyadic seam predicts different merger residues, 2 and 0. The pair is a counterexample to recovering this extra bit from the shared parity word, outside-gap difference mod four, and the starting wheel phase mod 105 alone. It says nothing about later cones anchored at prime \(3\).

**Archive draws.** [Sierpiński prime packs](https://github.com/eliottcassidy2000/math/commit/32bea402f81fe33e7e9b1d1a6e5b5a7c2b5fad22) illustrate why different certificate supports must be combined on their actual pins. [Camion count congruences](https://github.com/eliottcassidy2000/math/commit/f002fc425336929fc598f6d304ae4a067d651f6c) keep a signed arithmetic read after a coarse tournament count. [Shared Farey factors](https://github.com/eliottcassidy2000/math/commit/130a6f0e90014b9ffc453ca8253ccdd652c2373f) motivate merging overlapping coefficients before charging them. Here the two orientation masks literally merge by the Pascal rule.

## Stronger match: fixed outer gaps, same central multiset, one altered marked arrow

Two actual packets starting their central strip at primes **221197** and **3041917** have the same outer half-gaps **(12,6)**, the same wheel phase **67 mod 105**, and central half-gaps **(2,1,3,5,4,3,3)** versus **(2,1,5,3,4,3,3)**. The second is obtained from the first by swapping two adjacent odd gaps, so the parity tape and multiset are identical. Their charges are respectively (5,5) and (7,5), giving mergers **6 and 4**. On the twelve eligible arrow positions, the first packet has one nonzero gate at (u,j)=(3,3); the second has just (3,3) and (1,3). The swap therefore changes exactly one marked orientation in the sparse read. These are two separately realized prime packets, not a swap performed on one actual prime sequence.

[Exact replay with both pairs of consecutive-prime packets and 2,400 checks of the formula](https://github.com/eliottcassidy2000/math/blob/97211853c5256a65cf68ac3f883c0907f9e01e16/04-computation/gilbreath_dyadic_merger_mod_four_20261214.js).
