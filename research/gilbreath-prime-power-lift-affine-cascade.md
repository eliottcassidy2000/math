# Gilbreath precision lifts are affine one bit at a time, but their counts need a code

**Exact for free positive integer lifts of a finite raw residue row.** This extends the [mod-4 sign chart](https://github.com/eliottcassidy2000/math/commit/40fb670899570c3569c8d55a255de74360586c40) and the [oriented carry source](https://github.com/eliottcassidy2000/abstract-structures/commit/1776fe49ac19f0fb1ba757ab6fa8e50a72226dcb). Neither bounded heights nor consecutive-prime occurrence is assumed.

Fix a realizable triangle T modulo 2^k, k≥1, including its raw row, and a lift of the raw row modulo 2^(k+2). All comparison signs at finite width can be realized together with a prescribed raw residue row by the recursive signed-partial-sums construction of the cited chart.

**One level.** Let S be the non-top cells whose residue in T is 2^(k−1). The fibre of full triangles modulo 2^(k+1) above T has exactly 2^|S| elements. Relative to one reference lift, the added bit h at a cell satisfies h = h_left XOR h_right XOR g, with g arbitrary on S and zero elsewhere. Indeed if a parent's difference has valuation <k−1, its sign is determined by T. If the difference has valuation k−1, its two signs agree in T but differ by 2^k at the next level. If divisible by 2^k, its sign is invisible even in the next layer. Changing parent high bits by 2^k commutes with either sign at that precision. This yields independent triangular coordinates g and Pascal transport to every edge or selected cell. In particular, the projection onto any specified set of cells has exactly 2^rank outputs, with rank computed by its marked Lucas matrix from S.

**Two levels.** Let Z be the non-top cells with zero residue in T, and write the bits on Z in the intermediate layer as c+Mg over F₂, using the affine Pascal map above. The next free signs occur precisely at ones of that affine word. Thus the number of complete lifts modulo 2^(k+2) is
```
Σ_(g∈F₂^S) 2^wt(c+Mg)
 = 2^(|S|−rank M) Σ_(v∈c+im M) 2^wt(v)
 = 2^|S| (3/2)^|Z| Σ_(u∈ker M^T) (−1)^(u·c) (−1/3)^wt(u).
```
The last identity is the binary character expansion of 2^v=(3/2)(1−(−1)^v/3) on each selected cell. It makes clear that even knowing both counts |S|,|Z| does not preserve lift multiplicity; one needs propagation and cancellations in the marked code.

## Small witness with the raw row fixed

Use raw row (1,0,1,0) modulo 16 and condition on either mod-4 chart:
```
T_A: (3,1,1), (2,0), (2)
T_B: (3,1,3), (2,2), (0).
```
Both have two intermediate sign ports and one zero cell. In A the zero cell is at depth two, outside the high-bit influence of either port; its next bit is always zero. Thus there are four mod-16 lifts. In B the zero is the apex and receives the XOR of the two depth-two high bits. Exactly two of the four intermediate lifts activate its further sign, so there are six mod-16 lifts. This was also checked by literal signed-residue enumeration over all 256 raw rows of width four until the first such witness. No choice of lifts was interpreted as allowable primes.

At further levels the same step can be repeated, but each intermediate affine word changes the next active set. The fixed-precision chart is linear only *after* retaining the lower precision; this is the concrete distinction between a carry cascade and one global binary sketch.
