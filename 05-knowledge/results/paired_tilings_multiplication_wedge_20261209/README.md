# Paired tournament tilings, the signed eighth wedge, and hidden Collatz translation

2026-12-09. Extends the [adaptive eighth wedge](../adaptive_eighth_wedge_blue_persistence_20261130/README.md), [cubic Collatz wedge coordinate](../micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md), [tiling-profile census](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e), and [transition rank and debt](../collatz_tensor_rank_budget_20261209/README.md). No claim that the fixed-slope construction produces an infinite positive orbit.

## 1. The two triangular copies and the independent seam

An n×n binary square splits into the strict upper triangle, the transposed strict lower triangle, and the n diagonal bits. In each triangle index a cell i<j by the chord (i−1,j) on the Hamilton spine 0→1→…→n. These are exactly the nonspine comparisons. Thus without losses the square stores two tournaments on n+1 vertices with *specified* labelled Hamilton spines, and n independent seam bits. This statement is about marked presentations; forgetting the marks and passing to isomorphism classes is not a bijection. Likewise the diagonal bits are not n tournament self-arcs.

Taking out the first two and last two square coordinates leaves the central (n−4)×(n−4) board (n≥5). The induced spines have n−3 vertices. The lost boundary is exactly 8n−16 bits: four spine-seam tags and 4n−10 free comparisons on each side. Hence n+1 and n−3 coexist as the full chart and its trimmed chart, not rival encodings of the same amount of unrestricted information. Filling the discarded comparisons is genuinely extra unless a special continuation rule determines them.

## 2. Two binary channels on the same arithmetic wedge

Let M=2h+1 be odd. For 1≤a,b≤h write ab=M q+r with −h≤r≤h the centered residue. Keep G=[r<0] on one tile, C=q mod 2 on the other. The prior tile coordinate (a,b), a≤b, is the chord (a−1,b+1): place G at square entry (a,b+1), and C at its transpose in the (h+1)×(h+1) board. In particular the *arithmetic* diagonal a=b is the first off-diagonal of the square. It is not the n-bit reflexive seam. The table wedge has h(h+1)/2 sites; each off its arithmetic diagonal represents eight signed/transpose cells, each on it four. The zero row and column are separate. The two binary channels are attributes of the full residue, not a claim to recover its magnitude from two bits.

These channels really have different jobs:
* Input reflection a↦M−a changes (q,r) to (b−q,−r), always, including zeros. Thus the sign flips only on nonzero cells; the carry parity flips iff b is odd. A composite modulus needs the zero mask; from addresses it is given by M|ab.
* C≡ab−|r| mod2 since M is odd. So carry is a magnitude-parity read, not a second copy of the sign.
* Here are exact row checks, including nonunits. For fixed a put d=gcd(a,M), N=M/d, w=(N−1)/2, and T_j=j(j+1)/2. The folded magnitudes in the row are 0 with multiplicity (d−1)/2 and dt, t=1,…,w, each with multiplicity d. Hence
\[
 \sum_{b=1}^h C_{a,b}\equiv aT_h-dT_w\pmod2.
\]
For the sign row,
\[
 (-1)^{\sum_{b=1}^h G_{a,b}}
 =(-1)^{(d-1)w/2}\left(\frac{a/d}{N}\right),
\]
with the Jacobi symbol. Indeed b ranges over (d−1)/2 complete periods mod N plus the canonical half, each complete period contributing w negatives and one zero. On the unit half, multiplication permutes opposite pairs; the sign within each flipped pair multiplies to the sign of multiplication as a full permutation. This permutation sign is the Jacobi symbol: at a prime check a generator, at a prime power lift one layer at a time (each odd-sized fibre has an affine permutation with the same prime sign), and use CRT across odd-sized factors.

For a unit a the carry row is (a−1)T_h; in particular it vanishes for odd a. Since floor(ab/M)=q−G, the uncentered floor parity then agrees in the row with the Gauss sign. This is where the ordered carry layer meets the reciprocity-style sign check. The nonunit rows retain their smaller-modulus signature rather than producing a literal Jacobi zero in a product of ±1 values.

## 3. What the commutative slope table cannot reconstruct

On an odd modulus M, let E(x)=x/2 and O(x)=(3x+1)/2 as conditional branches; actual branch selection depends on parity, which the odd modulus does not decide. Read words forward, so OE applies O then E. The two packets have identical slope a=3/4 and intercept respectively 1/4 and 1/2. Therefore r independently switchable packets produce intercepts
\[
 \frac14\sum_{j=0}^{r-1}a^j+\frac14\sum_{j=0}^{r-1}b_j a^j,\quad b_j\in\{0,1\}.
\]
Index j backwards from the last packet. Every word has exactly r odd and r even steps, so the multiplication table sees precisely the same slope for all choices. The ordered placements are the extra information.

Write M=3^s u, gcd(3,u)=1. For r≥s+u−1 the number of different intercepts is **exactly 2^s u**:
* Mod 3^s, only the last s switches matter. Their 2^s joint values are distinct: at the first differing power j the difference has exact 3-adic valuation j. The coefficients 4^(-j) are units; this is a twisted digit set rather than an assumption of carry-free standard ternary.
* Hold those s choices fixed. Modulo u every later power a^j is a unit. For a nonempty proper subset S⊂Z/u and a unit w, S∪(S+w) strictly grows, since w generates the additive cyclic group. Thus the remaining u−1 switches reach all u residues.
* CRT combines these two reads with no compatibility loss. The case u=1 or s=0 is included, with the corresponding factor equal to one.

By binary parity coding every finite switched word is realized on one residue class modulo 2^(2r); CRT with M lets every word be realized starting in any fixed odd-modulus residue. Moreover to test slope-surviving prefixes, prepend L odd steps with (3/2)^L(3/4)^r≥2. Then each of the switched words has all prefix slopes ≥1: at packet boundaries the slope is at least 2 and at the middle it drops by at most a factor 2. The same terminal slope and identical shifts relative to each other are retained. Thus local modular endpoint freedom is not eliminated just by the coefficient wall from the prior Collatz argument. This theorem does not make the same positive integer realize different words; the compatible seeds or their binary addresses change. That missing stabilized-seed constraint is exactly the global question.

Replay checks 2,850 arithmetic rows, 143,450 cells, and all 75 fixed-slope modular profiles through M=151.
