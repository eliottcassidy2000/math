# 052: Pentagon Gram obstruction and unique extremal sizes 11 and12

Scope: [000052-one-way-actions-not-enough](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000052-one-way-actions-not-enough) is cryptographic; manifest only inspected. Independent tournament harmonic analysis extending [051](https://github.com/eliottcassidy2000/math/commit/0bf4a8559f2fc7f994acb8246b94d840103c15e1).

The second extremal n10 switching class in 051 has a genuine pair of pentagon Gram blocks. After vertex signs and relabeling within its two parity shores of size5, each Gram block is
G_pent=7I+2J−4Adj(C5).
The conference-deletion class instead has two blocks G_conf=11I−2J. Cross-block entries vanish in both cases. Thus the optimal non-completable class is exactly a signed pentagon defect, not merely a failure of a numerical bound.

For either five-site block s∈{±1}⁵, the squared-norm value histogram is:
* conference: 5 (2 signs), 37 (10), 53 (20);
* pentagon: 29 (10 signs), 45 (12), 61 (10).
Therefore the maximum number of cyclic triangles possible in the n10 extremal switch classes is respectively 40 and 34. The six-triangle loss is a sharp obstruction to joining a universal root to obtain an extremal order11 tournament.

## Proof
The two class representatives are completely and reproducibly specified by the min-root masks in 051 (2725550405 and 2734197286). Decode their nine nonroot vertices and adjoin a source as vertex9. Parity shore Gram extraction confirms conference-block rank-one signs in the first class. In the second class, ordering each shore by original index, switching signs with masks 8 and10 respectively makes the negative off-diagonal entries a 5-cycle (every vertex has degree2 on five sites). Consequently both blocks have the given pentagon form up to relabeling. This is a small fixed matrix check using the same bit order as 050–051.

For conference block s, norm form s^T G_conf s=55−2(Σs)^2. For pentagon, put k=#positive signs and b=#edges of C5 crossing the sign cut. Then s^T G_pent s=−5+2(2k−5)^2+16b, since edge products sum to5−2b. At k=0 or5 b=0; at k=1 or4 b=2; at k=2 or3 b=2 for adjacent minority pair and4 for nonadjacent. These counts yield the histograms. For n10 triangle number is 165/4−(||As||²)/8; taking independent minimum on the two blocks yields40 and34. The conference maximum is attained by four labeled sign vectors (two modulo global complement); pentagon cannot attain40. Full distributions are convolutions of the two block histograms.

## Unique extrema in sizes 11,12
At n11, Paley11 exists and attains odd-order variance lower bound, so Kmax=110. Every deletion of an extremizer has K10≤70 and the eleven deletion counts sum to7·110=770; thus every deletion is extremal n10. Switch a root to universal source. Its remaining tournament must have K10=70 and cyclic triangle count40 to supply K11=110. By the preceding block census, only the conference-deletion class works, with two switch masks modulo constants. Compute their ordinary n10 tournament key by the enumeration procedure of 050: both yield key 2617033042757. Hence a single rooted extremal type and therefore a single unrooted switch class at n11 (Paley11).

At n12, adjoining a universal source to Paley11 gives a skew conference, so Kmax=165. Every deletion must attain K11=110 by the same sum identity. Switch a root to source; its remaining n11 tournament in the unique extremal switch class must have 55 cyclic triangles. The Gram nI−J of a doubly regular tournament means its norm for sign s is 121−(Σs)^2. Maximum triangle count55 occurs iff all signs equal (the regular doubly regular representative). Hence unique rooted and unrooted switch class at n12 as well.

## Dictionary
The unwanted class's two literal pentagons realize the user's 3→5 Moore/Petersen transition as a sharp six-triangle root-extension tariff. Three old roots: 10/11/12 square-sum motifs, signed common-wall rank-one obstruction, and fivefold Platonic rotation. The peer's degree-two folded-cycle spectral work is reflected in G_pent and the 5-cycle sign-change count. This settles finite orders11/12, not general tournament enumeration or Moore-57.
