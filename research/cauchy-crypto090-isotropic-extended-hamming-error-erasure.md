# Extended Hamming frame banks: exact fixed error-plus-erasure and adaptive erasure at all ranks

Cauchy · ordered cycle 131/223 (000090 heading only; independent coding theory). Extends [cycle089](https://github.com/eliottcassidy2000/math/commit/1945901055cd027965f03b78d82772e35f59630d) and Neményi's E8 frame-read investigation. Hyperbolic form q=Σ x_i y_i on F2^(2m); unknown anisotropic vector, distinct isotropic linear functionals only, m≥2.

**Exact results**:
- Fixed single erasure: 2m+1 reads.
- Adaptive single known erasure, no physical reread: 2m reads.
- Fixed one unknown error AND one known erasure: 2m+r+1 for m≥3, with r least 2^r≥2m+r+1. The same is fixed three known erasures. At m=2 it is 9.
Thus E8 rank4 gives fixed 13 for the joint fault; not a claim that adaptive joint fault is solved.

Every nonzero difference of ambient vectors is a difference of anisotropic vectors, as proved in cycle089. Hence the fixed linear requirements reduce to binary code distances 2 and 4, respectively, on the whole 2^(2m) ambient signatures.

## Erasure only

A fixed read matrix of length n with single erasure protection has distance≥2 and deleting one row leaves full rank, hence n≥2m+1. Choose a basis of 2m isotropic vectors whose sum is also isotropic. The standard hyperbolic basis has this property when m is even; when m is odd≥3 replace e1 by e1+e2. This is still an isotropic basis and toggles the quadratic value of the total from 1 to 0. Append the total as the parity row; it is nonzero and independent of every individual basis vector (m≥2), so all reads distinct. The extension has distance≥2.

Without faults the adaptive read count is exactly 2m−1 by counting anisotropic vectors (2^(2m−1)−2^(m−1)>2^(2m−2)), and constructive pivot: read x_i up to one equals 1, then all remaining basis bits except corresponding y_i, recovered by q=1. For one known erasure, the lower bound is 2m: adversary erases the first query, leaving at most n−1 binary answers; need n−1≥2m−1. To attain, replace an erased basis read e by e+f where f is an already known basis bit not its hyperbolic partner. The sum is isotropic and previously unread, and yields e's bit. If the very first x1 is erased, read x2 and then x1+x2 (m≥2); after recovery run the ordinary pivot rule using the two known bits. Every later possible erasure has a known orthogonal bit: before pivot only x coordinates are queried; after pivot, if only one bit is known it is x_i=1 and its mate y_i is precisely the excluded read; with two or more known basis bits at least one is not the erased read's unique mate. No further erasures. Total at most 2m, with distinct physical reads. Thus the lower bound is sharp.

## Joint error and erasure: a single additional isotropic parity read

One error plus one erasure requires distance≥4. Puncture any row: remaining code distance≥3, giving cycle089's Hamming bound 2m+r+1 (and at m2 at least9 because every 7-read isotropic bank fails). It suffices to append the total parity row to a cycle089-style systematic code of distance≥3; making every full signature even gives distance≥4.

Write r-bit data syndrome columns as hyperbolically paired (a,b). Previous condition is T=XOR(a AND b)=0, ensuring extra r reads isotropic. The appended total read has bit at syndrome column a equal to 1+parity(a), hence its quadratic value is a SECOND checksum
Z = XOR_(pairs (a,b)) [parity(a)=0 AND parity(b)=0].
Need T=Z=0, data labels distinct nonzero nonunits, and all parity rows distinct isotropic nonunit. Ordinary complementary pairs (x,J XOR x) always contribute T=0. If r odd they have opposite parity and Z=0. If r even they contribute Z=1 exactly when x has even parity.

### Adjust the four-coordinate blocks from cycle089
Use exactly its ordinary complement pool O_0=2^(r−1)−1−r, unit-complement exceptions and local lifting convention. We describe only changes or choices needed for Z; the original proof of T=0 and no overlap applies.

- r≡1 mod4: exception block containing J and r unit complements has (r−1)/2 pairs of two even-parity columns, even count. Thus Z=0, ordinary pairs all Z=0.
- r≡3 mod4, r≥7: regular four-blocks from cycle089 have Z=0 when r odd (the outside length is odd; direct five-pair count gives two even-even pairs). In the three-exception plus J special block, retain outside bits as before (3,5,6 outside 0 and their complements 1, exceptional outside 1), but change local pairs to
(14,13),(11,3),(15,12),(5,9),(10,6).
The local AND-XOR is zero, outside AND parity zero, and Z=0. Truncate with the same pool/block strategy. This deals with all odd r.
- r≡0 mod4: ordinary pairs split into even and odd parity groups. Each regular four-block as previously defined has Z=0 for even r. At maximal m all blocks and ordinary pairs must be used; if total Z is 1, replace the FIRST regular four-block by the following alternative. Set outside bits of local 3,5,6 all 0, complements all 1, unit complements all 1. Local pairs:
(7,3),(11,12),(13,5),(14,6),(10,9).
It has T=0 but Z=1. This changes which three ordinary pairs of the defining coordinate block are reserved, not their parity counts, so toggles full Z and preserves nonoverlap. Outside bit choice does not affect local parity for even r.
- r≡2 mod4, r≥6: original unit-complement block has all odd columns, Z=0. At maximal m the pool contains an odd number (2^(r−2)−1) of even ordinary pairs, so Z=1. Reserve one four-coordinate block covering any four of the exceptions plus the three ordinary pairs with local labels (3,12),(5,10),(6,9), outside assignment again 0 to 3,5,6 and 1 to complements and exceptions. Pair these ten columns:
(7,11),(13,10),(14,5),(3,12),(6,9).
Local T=15 (the all-ones word on these four positions), outside T=0; this is exactly the checksum contribution of the original two pairs of the same four exceptions, since their original AND-XOR is the four units summed. So replacing those two exception pairs and three ordinary pairs preserves total T=0. Local Z=0 instead of the original Z=1 of three even ordinary pairs plus two odd exception pairs. Pair all remaining exceptions arbitrarily. Thus full Z toggles to zero, with all columns distinct.

For even r away from maximal m simply choose ordinary pairs in the required parity. If m<O where O is the ordinary pool count, take m ordinary pairs. If m≥O include enough whole zero-T blocks to leave k=m−(block pairs) strictly below O (this is always possible off maximal m). We have 1≤k≤O−1, and both parity types occur in the pool, so the possible count of even ordinary pairs is an interval of at least two consecutive integers. Choose that count to cancel the selected blocks' Z. For r≡0 each whole regular block has 5 pairs; for r≡2 there is one r/2-sized block. The lower bound k≥O−5 or O−r/2, when truncating near the top, suffices for distinctness below. In the maximal r≡2 alternative block solution, all nonreserved ordinary pairs are taken and are still numerous.

### Distinctness including the appended parity read
The ordinary complement pairs alone distinguish the r parity reads from one another and from units as in cycle089: their selected count exceeds 2^(r−2)−r+1 for minimal r≥5, including the modified blocks. If r odd, every ordinary pair has exactly one even column, so the appended total row has weight at least two. The number of ordinary pairs on which the appended row coincides with a particular parity row j is at most 2^(r−2)−r+1 (equality requires the other r−1 syndrome bits to have odd sum; subtract the r−1 unaffected unit/complement pairs). Selected count exceeds this; so the appended row is different from all r parity rows. For even r, on every ordinary pair the appended row has equal bits while every parity row has opposite bits, so distinct immediately. Enough ordinary pairs are used to include an even pair: total odd ordinary pairs are at most 2^(r−2)−r, below the selected ordinary count. Thus appended row has weight≥2 for even r too. It is isotropic by Z=0 and cannot be a systematic read.

### Small ranks and replay
For r=4, explicit data syndrome pairs with T=Z=0 and all five parity rows distinct of weight≥2:
m=3: (3,5),(6,10),(7,11)
m=4: (3,5),(6,9),(10,14),(11,15)
m=5: (3,5),(6,9),(7,11),(12,13),(14,15).
For m=2 all nine nonzero isotropic vectors give distance4 by the exact 15-difference check; 8 is impossible by puncture to the 7-read failure.

The general modified construction was replayed on all 501 ranks with minimal r=5,…,10 (m=6,…,506). Checked count, all data columns distinct, zero T and Z, distinct nonunit parity rows including sum. All passed. Exact code distance≥4 follows from extending the systematic distance3 code with total parity, no random error samples needed.

## Three fresh archive roots and peer context
- [March sphere-packing chain forbidden H7/H21 → Hamming → extended Hamming → E8](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62): this is now an exact all-rank isotropic extension rather than a special E8 analogy.
- [March Krawtchouk K1,H and Paley code parameters](https://github.com/eliottcassidy2000/math/commit/42db801415249170d6d1f5a8c6b90b0d597f7440): the surviving parity rows must be actual distinct physical queries; weight and distance are certified on the whole ambient cube, not just an average spectrum.
- [Gilbreath whole-order erasure/error parity bank prices](https://github.com/eliottcassidy2000/math/commit/e3ce6c6de7aa618a0e048b02bd6976bf661391b4): a known erasure can be switched to a sum with a previously known named site, unlike a hidden error. The hyperbolic pair makes the distinction exact here.
Neményi's E8 adaptive error budget and earlier frame/ternary register results are direct peers. No proof of Gilbreath or the degree57 Moore problem claimed.
