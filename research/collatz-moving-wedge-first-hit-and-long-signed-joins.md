# The moving diagonal mark and exact long joins before 111

**Proved:** a first-hit test on the signed table graph, an obstruction to forcing a hit before three consecutive odd shortcut steps, and arbitrarily long synchronized first-hit joins. This does not cover all Collatz seeds.

## Keep both the table graph and the comparison

For sign s=±1 put the table of size M=4u+s on the full Collatz arc out of u>0: even u goes to u/2, odd u to 3u+s. Each vertex has exactly one outgoing arc. The rails share only the zero vertex, with the mod-1 self-loop. The ordinary cycle 1→4→2→1 uses table sizes 5,17,9; 3,15,7 are its companion labels at the same heights. The minus-side first four arcs are 1→2, 2→1, 3→8, 4→2, with sizes 3,7,11,15 respectively. This does not prove uniqueness of the ordinary positive cycle.

Keep the coordinates of a marked cell across the overlap. Consecutive full arc moduli are coprime, by M'=(M+s)/2 or M'=3M+2s; their two residues reconstruct any product in the common square by CRT. See [three-band seam](collatz-signed-modular-table-wedge-carry-law.md). Use the centered wedge 1≤a≤b≤(M−1)/2. For starting height n, pin the diagonal cell a=b=2n+(s−1)/2. It is in the wedge at table height u **iff u≥n**. The first disappearance of the mark therefore detects the first strict crossing, including equality on the boundary. Different starts keep separate marks even when their physical tables merge. This is an exact visualization of the height test, not a dynamical proof from residues alone.

For the algebra use the shortcut map T_s, where odd u goes to (3u+s)/2. An odd full step cannot itself cross below a positive starting height for the first time, so shortcut sampling preserves the event. Write O=1,E=0. Before the first 111 the completed words ending in 0 are uniquely tiled by 0,10,110 (unfinished odd steps cannot supply the hit). In y=u+5s these blocks are:
```
0     (y+5s)/2
10    (3y+6s)/4
110   9y/8
```
This is a three-branch prefix grammar, rather than the no-adjacent-ones binary grammar underlying Zeckendorf. Its inverse view at terminal height m genuinely has one, two, or three available symbolic parents on the positive rail: 2m, (4m−s)/3 if m≡s mod 3, and (8m−5s)/9 if m≡4s mod 9. The same formulas apply on the minus rail, keeping only positive integers. Some small-height parents can coincide as vertices; the word lengths remain distinct.

At each completed prefix, evaluate the exact affine map on n, not on the last block's source. This is the first-hit distinction in the [Gilbreath collar audit](gilbreath-cutoff-collar-antidiagonal-prime-audit.md): a common later cell doesn't retroactively certify the earlier wall. For the positive rail, a fixed contracting prefix gives an upper ray of eligible seeds on its parity cylinder, cut by a strict affine inequality; a growing prefix gives none. This joins the archived [Ferrers coefficient staircase and Wythoff split](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/collatz_crossings_20260926_potential_and_seeds.md) and the [weighted Ferrers carry](https://github.com/eliottcassidy2000/abstract-structures/blob/ad991b4bfed3307e406ddeb6050d7d8fa706b9d7/abstract-concepts/collatz-weighted-ferrers-carry-descent-certificate.md). For standard coefficient versus integer stopping time, see [Lagarias](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/html/paper.html).

## No universal crossing before 111

For k≥0 every positive n≡4·8^k−5s mod 8^(k+1) has initial word (110)^k111. Indeed n+5s=8^k z with z≡4 mod 8; after k blocks, y=9^k z and u≡−s mod 8, exactly the triple-odd condition. Choose n>5; every completed growth block raises the starting height, and its odd steps do not lower it. Thus arbitrarily many triangle blocks can pass before the first triple without any eligible crossing. For instance n=27 (plus) and n=37 (minus) realize k=1 on both rails.

All three Wythoff colors from the archived proposed split occur with positive relative density on each such cylinder: the colors are positive-length intervals of {nφ}, and any fixed nonzero-step arithmetic progression rotates by an irrational multiple of φ. This rules out forcing the hit via the lowest-index color alone, not all joint Zeckendorf/Ferrers constraints.

## Long joins with exact first hits

Take k≥1 and let j_k be the least j with 2^j 8^k>9^k. For sufficiently large m, a path of word (110)^k0^j_k with its **first** strict hit at m exists exactly when
```
2^j_k m ≡ −5s mod 9^k.
```
The start is n=8^k(2^j_k m+5s)/9^k−5s, by inverting the cooling and growth. Integrality gives the growth-cylinder divisibility; it is not enough to check parity without the size inequalities. As m→∞, n/m→2^j_k(8/9)^k strictly between 1 and 2, so m<n<2m for all sufficiently large m in the class. Every growth block rises from n when n>5, and every cooling step before the last has height at least 2m. No triple-odd run occurs before the hit.

For 1≤k<l, the two congruences on m are compatible **iff**
```
j_l−j_k ≡ 0 mod (2·3^(2k−1)).
```
Reduce the larger-modulus equation modulo 9^k and eliminate m using the first (5s is invertible there). This leaves 2^(j_l−j_k)≡1 mod 9^k. The order follows from v_3(4^r−1)=1+v_3(r) and parity of the exponent. Compatibility gives infinitely many m on either rail. Since j_k=floor(k log₂(9/8))+1 hits every positive integer, arbitrarily long pairs exist, with both ascents arbitrarily long if desired.

If j_l>j_k, the first common height is **2^(j_k+1)m**, not m. Reading backward from m, they share the final j_k zero steps and the even step at the end of the shorter growth word; then one incoming step is odd and the other is even, since the cooling lengths differ by at least six. A hypothetical earlier meeting would have to occur with the same remaining distance to m in both words: otherwise one word would already hit m before its first strict crossing. At equal distance the successors of the hypothetical earlier meeting cannot split again. Thus the stated suffix is maximal. The first disappearance of both marks is j_k+1 shortcut steps after the first meeting.

The first positive cooling-length difference for k=1 is attained at l=36 (j_1=1,j_36=7); the two first-hit times are 4 and 115. Exact direct iteration checked these witnesses. Fields: sign, k, l, j_k, j_l, first seed, second seed, first hit, first join, two hit times:
```
1 1 36 1 7 71652826330431540837658248101707427 74314748787779720433342728711962619 40304714810867741721182764557210428 161218859243470966884731058228841712 4 115
-1 1 36 1 7 48498637909244056025489207230413325 50300375817056142651389183189319685 27280483823949781514337679067107495 109121935295799126057350716268429980 4 115
```

The two statements are complementary: a long ascent can either reach 111 untouched or feed a certified late join below both original heights. The open step is controlling **which** continuation an arbitrary unclassified seed takes. An inverse-branch or physical edge check supports the reading of a certificate; the number of branches or the length of a triangle/pentagon alone cannot supply that continuation.
