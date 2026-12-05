# Absolute-height gaps of the Mahler-style tournament selector

This concerns the actual Hamiltonian path totals of the boards in [the response selector](README.md), with either of the two designated prefix contact rows. It does not bound the spectrum of all tournaments.

## A prime obstruction that survives every choice in the bank

Let \(q_r(Q)\) count ordered covers of a nonempty block \(Q\) by \(r\) directed paths, empty paths allowed. The seven-vertex bank has \((q_1,q_2,q_3)=(15,432,4293)\). With \(k\ge1\) blocks from this bank, either designated endpoint has
\[
3^{k-1}\mid H.
\]
In particular no depth \(k\ge2\) realizes a prime \(p>3\) or \(7p\) for \(p>3\), even if the response constraint is discarded. The one-block maximum for the two rows is 110,002,239.

To see the factor, use the markers \(a,b,v\), where both \(a,b\) beat the apex \(v\). The order of those markers on a Hamilton path is one of \(abv,avb,bav,vba\). In the first two cases there are two ordered monotone pieces containing ordinary block vertices; in the last two there are three. The only oriented contact constraints are on the last ordinary vertex before \(v\) and the first after \(v\), when those pieces are nonempty and adjacent to \(v\). Mark the blocks providing these two contacts. Also fix the location of the first nonempty block of the \(a\)-to-\(b\) piece in \(abv\), if needed, or simply count the nonempty condition by subtraction; the latter introduces no additional contact marker. Every unmarked tail block has some set of available pieces determined by the marked locations and empty-piece requirements, and contributes \(q_1,q_2,q_3\) (or contributes zero if no piece is available). Thus at least \(k-2\) factors of 3 divide each sum. If two distinct tail blocks are marked, the prefix is before the first vertex of the outgoing \(v\)-piece and before the last vertex of the incoming \(v\)-piece, so it contributes \(q_1(P)=375\) in the two-piece case and \(q_2(P)=5904\) in the three-piece case. This gives the extra factor. If fewer than two tail blocks are marked, \(k-1\) tail factors already suffice.

Consequently at depth \(k\) distinct totals are at distance at least \(2\cdot3^{k-1}\) by Rédei parity. Even if other kinds of tail blocks are added, any one-apex layout of this form with at least three of these old blocks still has a factor 3: at most two of those blocks can be marked. In particular inserting a bounded number of new blocks into an arbitrarily long old tail does not fix the problem.

### Can the same radix be kept?

The replay canonically adjoins one vertex at a time through all 456 seven-vertex isomorphism classes. Exactly seven have \((q_2,q_3)=(432,4293)\), and all seven have \(q_1=15\). There is no unseen seven-vertex same-radix type that escapes the proof. This forces a change of radices, block size, or the way that the apex contacts the tail. The singleton \((1,2,3)\) does escape this particular divisibility argument and retains the four-flip identity, but does not supply the absolute-height selector.

## All depths combined still leave polynomial-size holes

For a block, keep two tables for assignments into two or three ordered pieces. The first index records whether the last vertex of the incoming piece is absent, allowed or forbidden; the second index records the same for the *first* vertex of the outgoing piece. Concatenating tables keeps the rightmost nonempty incoming state and the leftmost nonempty outgoing state. If \(N,M\) are the final two- and three-piece matrices in the order absent/allowed/forbidden, set
\[
H=N_{10}+2N_{11}+N_{20}+N_{21}+N_{01}+M_{00}+2M_{01}+M_{10}+2M_{11}.
\]
The two-piece terms count the marker orders \(abv\) (nonempty unconstrained middle and optional allowed outgoing) and \(avb\) (optional allowed incoming and required allowed outgoing). The three-piece terms count \(bav\) (optional allowed incoming and outgoing) and \(vba\) (outgoing required). For either prefix choice the same laws hold. This factorization also handles rows with no win or no loss. Exact enumeration gives 672 distinct local pairs of tables over the full bank and one common table pair when the apex beats the whole block.

If \(j\ge1\) is the last block in which some vertex beats \(v\), and there are \(s\) blocks after it, there are at least \(4293^{j-1}432^{s}\) paths. Indeed use marker order \(bav\), put a fixed vertex of \(P\) that loses to \(v\) first in the outgoing piece, and have a fixed vertex in block \(j\) that beats \(v\) end the incoming piece. Assign all remaining vertices of those two blocks to the free piece. The intermediate blocks independently choose three pieces; the later blocks choose two. If there is no such block \(j\), use the old core bound \(H\ge432^k\) (insert the apex deterministically into each Hamilton path of the core). A contact table in a trailing all-win block is always the same. The number of distinct totals \(\le X\), allowing all depths, both prefix rows and all responses, is therefore \(O(X^\alpha)\), where
\[
\alpha=\frac{\log672}{\log4293}=0.77829765\ldots .
\]
For each \(s\) the sum of \(672^j\) up to the cutoff \(4293^{j-1}\le X/432^s\) is at most a constant times \((X/432^s)^\alpha\); sum in \(s\) geometrically. The all-win case adds only \(O(\log X)\). Thus every large dyadic interval \([X,2X]\) contains a gap of length \(\Omega(X^{1-\alpha})\), even before locking the response. Restricting to one response cannot fill those holes.

## What a shared-bit exchange *can* bound from above

Write \(q=4293,c=432\). If a shared apex bit in block \(j\) changes, the response is unchanged. A Hamilton path whose presence changes must use that comparison. If it is the incoming contact, its piece must be empty in blocks after \(j\). If outgoing, its piece must be empty in blocks before \(j\). Count the relevant three-piece assignments, dropping the other contact condition to upper-bound them, and add the two-piece terms. A uniform bound on the height jump is
\[
U_j=2q_2(P)c^k+2q_3(P)\big(q^{j}c^{k-j}+c^{j-1}q^{k-j+1}\big),\qquad q_3(P)=46359.
\]
For shared bits in a middle band \(|j-(k+1)/2|\le d\) with \(d\) fixed this is \(O_d((qc)^{k/2})\). With all other bits fixed, the shared-bit cube is connected; its attained heights between its minimum and maximum have gaps at most \(\max U_j\), by taking a path from a minimum to a maximum and crossing each gap. This is an **inside-component** bound, not a guarantee that another component starts near its endpoint. Such cubes can be made nonconstant: choose shared bits in two different interior blocks, use the earlier contact as the outgoing endpoint and the later as incoming, and put all other vertices in the free piece in marker order \(bav\). The resulting nonzero mixed coefficient of the Hamiltonian count implies their four heights cannot all agree.

## Exact gap measurements

\(R\) is the normalized signed response. This table holds \(R\) fixed, uses the heights for its first contact row and the associated four-flip endpoint, and, at depth two, keeps terminal normalized digits in \([-81,81]\). Every possible first digit here has magnitude at most 723 by \(16d_1+159d_2=R\). Swapping the two input rows changes \(R\) to \(-R\); those counts are tabulated separately by the replay.

| Depth | \(R\) | Distinct totals | Smallest gap | Largest internal gap |
|---:|---:|---:|---:|---:|
|1|0|1,344|160|4,977,630|
|1|1|52|7,584|6,594,558|
|2|0|903,161|6|4,246,564,662|
|2|1|14,890|1,110|26,559,851,454|
|2|-1|14,890|12|10,752,291,144|

For \(k=2,R=1\) the maximum gap is between 480,289,734,765 and 506,849,586,219. The single-case minimum gap falling from thousands to 1,110 does not imply the large holes have healed.

Run [height-gaps.mjs](height-gaps.mjs) with Node to reproduce the tables and the seven-vertex census. The marked-state composition gives the same results as the original full subset-DP benchmarks.
