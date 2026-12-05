# Six hidden contacts as a four-vertex tournament atom

This is an exact recoding of the 64 contact receipts in [the 367,510,446,912 chart](367510446912.md). An auxiliary four-vertex tournament represents the six bits; its arcs are **not** edges of an induced four-vertex subtournament of the large construction.

## Two ways to split six bits into three plus three

Order the edges \(12,23,34,13,24,14\). Assign the six original shared contact bits in that order, with a bit of 1 reversing the forward arc. This identifies the 64 settings with all labelled tournaments on \(\{1,2,3,4\}\).

Let \(s=(s_1,s_2,s_3)\) be the three spine bits \(12,23,34\), and \(b=(b_{13},b_{24},b_{14})\) the three chord bits. Each fixed \(s\) is a three-cube. Only the all-forward row already has the distinguished path \(1\to2\to3\to4\); the all-backward row has its reversal. More generally, each column of the following chart is a cut-switching orbit, with representative in the all-forward row:
\[
t=b\oplus(s_1\oplus s_2,\ s_2\oplus s_3,\ s_1\oplus s_2\oplus s_3).
\]
Indeed a cut switch reverses an arc \(ij\) by the XOR of the endpoint labels; choose labels \(0,s_1,s_1\oplus s_2,s_1\oplus s_2\oplus s_3\) to straighten the spine. The kernel of vertex labels is the all-ones word. Thus a row fixes the spine and varies the switch orbit; a column fixes the orbit and varies the spine. A row with a bent spine is a copy of the standard tiling cube *via switching*, not a set of genuine fixed-directed-path presentations.

If the four face bits are the XORs of their three edge bits, then in the order \(123,234,124,134\) they are
\[
(t_{13},\,t_{24},\,t_{24}\oplus t_{14},\,t_{13}\oplus t_{14}).
\]
The fourth is forced. These are **face-parity** bits relative to the chosen forward orientation, not indicators of cyclic triangles. More generally any spanning tree in \(K_4\) can replace the spine in the algebraic \(3+3\) splitting; a spanning Hamilton path is special because fixing its orientation gives the tournament tiling model.

## The fixed Hamiltonian path recovers exactly the 1+2+5 atom

Take \(s=0\) and encode \(t\) by \(t_{13}+2t_{24}+4t_{14}\). The path totals on masks 0 through 7 are
\[
1,\ 3,\ 3,\ 5,\ 5,\ 5,\ 5,\ 5.
\]
There is a transitive tile (0), a triangle-with-sink tile (1), its triangle-with-source converse (2), and five tiles in the strong class. That is four ordinary isomorphism classes and exactly three nodes after merging converses. In this row the reflection \(\tau\) swaps bits \(t_{13},t_{24}\), and the chord complement \(\phi\) sends mask \(j\) to \(7-j\). Thus the blue pairs are \(\{0,7\},\{3,4\}\), and the black pairs \(\{1,6\},\{2,5\}\) are exchanged by \(\tau\). Blue is a condition on the pair of chord bits, not a seventh bit.

All 24 ordered Hamilton path perspectives give eight tilings apiece and overlap across the 64 labelled tournaments. They are not the eight disjoint spine-word rows: the path-marked count is \(24\cdot8=192\), so the mean path count is 3.

## The physical probe detects a blue line without reading all bits

Let \(Z=(13\,443\,692\,936-G_x)/120\) be the original normalized gain on the large chart. On the standard tiling row the chord weights modulo 106 are \(80,12,91\). Therefore
\[
Z(t)-Z(\tau t)\equiv68(t_{13}-t_{24})\pmod{106},
\qquad
Z(t)+Z(\phi t)\equiv77\pmod{106}.
\]
The first difference detects blue by vanishing; on black lines its two signs record the two reflected choices. The second equation keeps the center of each complement pair fixed. Parity of \(Z\) reads the fixed long chord. In a nonzero spine row subtract the known spine contribution and undo the XOR shifts before interpreting reflection in \(t\).

Completing the general classification on a fixed spine, each triple of raw chord weights defines eight subset sums up to translation. For the natural choice above their smallest separating modulus is 13 (the three residues are \(11,4,5\) and have distinct subset sums). If the correspondence between contacts and edges is allowed to change, the best is **10**: choose original contacts 1, 2, 6 as chords, whose residues are \(8,4,5\); their subset sums are \(0,8,4,2,5,3,9,7\). Exhausting the twenty choices of three weights excludes every triple at moduli 8 and 9; smaller moduli are excluded by counting. This restriction still leaves the other three bits to be specified. The unrestricted 64-setting optimum remains 106 for the original single probe.

## First and second moments on the two axes

The cut-orbit means are all 3, as exactly one cut switch makes a prescribed ordered spanning path work. The second moments separate the orbits:
* At \(t=1,2\), all eight values are 3, variance zero.
* At the other six tiling addresses, four values are 1 and four are 5, variance 4.

There is a finer explanation of the four choices. Let \(x_{ij}=(-1)^{b_{ij}}\) on chord edges and \(x_{ij}=(-1)^{s_i}\) on the consecutive edges; write \(q_{ijk}=x_{ij}x_{jk}x_{ik}\). A triangle is cyclic exactly when its indicator
\[
\frac{1+q_{ijk}(x_{ik}-x_{ij}-x_{jk})}{4}
\]
is 1. On four vertices there are zero, one or two cyclic triangles, and \(H=1+2\#\{\text{cyclic triangles}\}\), by the four-class list. In a cut orbit \(q_{ijk}\) is fixed, and the six raw signs are each a fixed sign times a character of \(s\). Hence \(H-3\) has only those same six characters that the gain reads; the seventh Walsh character, indexed by \(s_1\oplus s_3\), is absent.

In each of the six nonflat columns exactly four characters survive with coefficients \(\pm1\); the product of the **signed** four characters is identically \(-1\). Any three of their unsigned characters are independent. Thus the four active signs are a literal three-plus-one system: an odd number are negative, forcing their sum to \(+2\) or \(-2\), with four cases each. The two flat columns cancel all six characters. This supplies a small exact example of a principle for the larger proof attempts: a protected or mean readout can remain constant even when the allowed switch orbit is highly structured; a signed probe can separate the hidden branches. It does not force that structure at a prescribed larger height.

For reproduction, loop over the eight values each of \(s,t\), form \(b\) by the displayed XOR, and count the 24 vertex orders with all three arrows forward in their respective order. The full path table, indexed by little-endian integer masks on each side, is:

    1 3 3 5 5 5 5 5
    1 3 3 5 1 1 5 5
    1 3 3 5 1 1 1 1
    5 3 3 1 5 1 5 1
    1 3 3 5 1 5 1 5
    5 3 3 1 1 1 1 1
    5 3 3 1 5 5 1 1
    5 3 3 1 5 5 5 5
