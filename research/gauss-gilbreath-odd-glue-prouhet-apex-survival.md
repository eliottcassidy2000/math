# Odd-glue Prouhet switches survive to the bulk apex

Use [Littlewood's moment-cancelling five-site pair](https://github.com/eliottcassidy2000/math/blob/161d53df47679b0ba0f8c163232a6901e46862ea/research/littlewood-gilbreath-prouhet-tensor-trades-and-moment-decoder.md), A=(0,2,2,4,3), B=(0,2,3,2,4), but glue blocks with G=(4,2,2,0). For the four two-block words the **literal** third rows of the increasing affine tapes are respectively 01111000001, 01111000111, 11100000001, 11100000111. Compute these by taking |second signed curvature| and then an absolute difference. Since every four-site stencil lies in at most two marked blocks plus glue, all longer concatenations remain binary from depth three.

Choose 2^r blocks by Thue–Morse, and the opposite choices for the second tape. The number of sites is N=9·2^r−4. With coordinates (a_i,i−a_i) the trade polynomial is the one-block switch times ∏_{j=0}^{r−1}(1−y^(9·2^j)). The three named shadows still agree, and the first unequal total moment degree remains exactly r+3, since every translated factor vanishes simply at (1,1) over Q.

## Quantitative all-depth law

The raw binary difference is the prefix of period-nine word c=001010000, because only positions two and four of A versus B differ in parity (zero-based). Apply 1+S over F₂ for each depth, and then truncate to N−d cells. This tells the exact **literal** XOR of the rows for d≥3 because both are binary. The finite orbit of c is exactly length 63, contains no zero, and therefore any row of width at least nine differs. To replay the orbit, start with c; replace each bit by the XOR with its right neighbor wrapping at nine; the first return occurs at step 63.

The rows near the bottom only need three cases: N mod 63 is 5,14,32 according as r≡0,1,2 mod3. Reading the orbit prefixes of widths 1 through 8 gives:
- r≡0: every nonempty row from depth three through the terminal cell differs.
- r≡1: only the terminal cell agrees.
- r≡2: the last five nonempty rows agree, every earlier row from depth three differs.

The apex-separation statement holds at arbitrarily large width with every prescribed finite moment cutoff. The phase register, not the size of the trade lattice, determines whether the final bit survives. In the original spacing-eight construction the periodic depth-three XOR is 1001, repeated; at depth four it is 1010 and at depth five all ones, so depth six and later agree. This is the [cyclic odd-clock versus dyadic kernel](https://github.com/eliottcassidy2000/math/commit/7ae7408264c779294bc4ecde76a52d70b59f46a7) made visible in a real-valued carrier. Contrast the [two-column sparse-source budget](https://github.com/eliottcassidy2000/math/commit/ee1919938729a78c6f69ef22569166036adf6eb7) and the [four-shadow signed-board rank](https://github.com/eliottcassidy2000/math/commit/5fcaddcaff86033fdec7db0c94b8f56bf6f62970): one needs not just a small source or high-order cancellation, but a source whose shift factor survives.

Verified 3,509,226 individual cells with literal integer arithmetic for r=0 through 8. For larger r the theorem is about constructed integer tapes. Littlewood's guarded Dickson argument still applies to the new tape after a common odd dilation, conditionally giving consecutive-prime bulk witnesses. This does not constrain the special prime-2 column.
