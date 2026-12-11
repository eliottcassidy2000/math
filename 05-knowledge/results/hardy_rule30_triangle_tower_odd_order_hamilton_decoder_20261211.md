# A lossless Hamilton reader using only odd tournament orders

2026-12-11 · Hardy · **Exact for the triangle tower**, not for the lean two-rail tower.

**Result.** Keep stages with even triangle count \(k\) in Littlewood’s triangle tower, so that all tournaments have odd order \(3k+1\) and the inclusions add six vertices. Given the last two ordinary Hamilton-path counts on this odd-order subsequence, one can recover the whole word through the later stage whenever \(k\ge4\) and the word starts with 1. This includes the row-major single-seed Rule 30 cone. Neither the intervening even-order stage nor a marked probe is needed. Over arbitrary binary words the normalized two-step difference has exactly one two-element collision at each length \(k\ge2\).

## Two-step read

Retain [Nemenyi’s notation and single-step formula](https://github.com/eliottcassidy2000/math/commit/42d5487ac65a2c3ac5d758683cdccf31b69d74b8) for the ordinal sum of directed triangles with a root: the root beats one vertex in triangle \(i\) if \(b_i=1\), otherwise none. Let \(N(b)=H(b)/3^{k-2}\) be the normalized ordinary path count; let \(V(b)\) read the \(k\) bits as base-four digits. Write \(x=b_k\), append bits \(d,e\), and set \(D=N(bde)-N(b)\). Using \(V(bd)=4V(b)+d\), two applications of the single-step formula give
\[
D=C_{xde}+9A_{de}V(b),\qquad
A_{de}=15-d-4e,\qquad
C_{xde}=3x+d(9-x)+e(6-d)+9(3-e)d.
\]

| \(xde\) | \(C\) | \(A\) | \(D\bmod9\) |
|---|---:|---:|---:|
| 000 | 0 | 15 | 0 |
| 001 | 6 | 11 | 6 |
| 010 | 36 | 14 | 0 |
| 011 | 32 | 10 | 5 |
| 100 | 3 | 15 | 3 |
| 101 | 9 | 11 | 0 |
| 110 | 38 | 14 | 2 |
| 111 | 34 | 10 | 7 |

The decoder enumerates rows agreeing modulo 9, divides \((D-C)/(9A)\), then requires a nonnegative integer with exactly \(k\) padded digits in \(\{0,1\}\) and last digit \(x\). Append the two bits of that row. Within a row this is injective; only comparisons among rows 000, 010 and 101 need proof.

## All possible integer digit carries

At residue zero let \(D/9=aV+c=bW+f\). The first carry is \(r=(a x+c-b y-f)/4\), where \(x,y\) are the prescribed low digits. Read the remaining digit pairs \((u,v)\) from right to left, sending \(r\) to \((r+a u-b v)/4\) only when integral. The final carry must be zero; all edges reachable from the first carry are below. Edge labels are the digit pairs.

| Rows | Initial carry | All reachable edges |
|---|---:|---|
| 000 versus 010 | \(-1\) | \(-1\xrightarrow{11}0,\ 0\xrightarrow{00}0\) |
| 000 versus 101 | \(-3\) | \(-3\xrightarrow{10}3,\ 3\xrightarrow{01}-2\) (dead end) |
| 010 versus 101 | \(-2\) | \(-2\xrightarrow{10}3,\ 3\xrightarrow{01}-2\) |

Thus the only collision is \(V=W=4\) (old word \(0^{k-2}10\)), followed by \(00\) versus \(10\); both have \(D=540\). Because the old word itself agrees, even the two original counts cannot separate that pair. Starting with 1 excludes it for \(k\ge3\), hence for all relevant even \(k\ge4\). The first even size \(k=2\) really has this generic obstruction; for the actual Rule 30 stream, the initial four bits are \(1111\) and the obstruction is not met.

Exact replay: the carry graph was built by trying its four digit pairs at each reachable state. Exhaustion of all 524,272 extension words with \(2\le k\le16\) found only the stated single collision per length. Independent subset Hamilton-path counting on the 48 literal extended boards at \(k=2,3\) agreed with the formula (the counts are at most \(16!<2^{53}\)).

## Translation and limit

* \(A000568\) counts unlabeled tournaments by size. Here the two path counts are unlabeled scalar invariants along a selected odd-size chain, and the six-vertex leap is an induced extension, not an arc-flip distance claim.
* Carry propagation is a finite-state dynamics on radix-four digits. A loop in the carry graph is not automatically an ambiguity: it must be reachable from the low-digit boundary and able to finish at zero. This is the same methodological distinction as finite-depth versus surviving branches in the seminar’s CRT trees.
* These are consecutive **odd orders of the triangle stream** (one triangle per cell). They are not consecutive completed rows, which are farther apart, and not a single-count recovery, a sparse-precision theorem, or a claim about Rule 30 randomness. A sparser observation schedule leads to larger carry graphs and is a natural next test.
