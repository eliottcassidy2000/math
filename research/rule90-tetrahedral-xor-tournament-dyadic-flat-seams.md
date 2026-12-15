# Rule 90 as tetrahedral XOR, with exactly the dyadic flat seams

The [dyadic two-tap identity](https://github.com/eliottcassidy2000/math/blob/bb7fa20b928e907b8300a2f26e3ebea4fe7ec96b/research/gilbreath-common-dyadic-two-tap-cooling-from-old-tape.md) has a tournament realization. The eight labeled states below are switching classes of reversal data, not the four unlabeled tournaments on four vertices, and not the archive's separate [1,1,1,5 tiling fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/ee404caaa977558f20eddf6c1a7199802fadbf12/abstract-concepts/marked-sign-packet-sieve-and-four-tile-gluing.md).

## Four vertices: six edge bits, three independent face bits

Fix a labeled reference tournament. XOR on edge bits means composition of arc reversals relative to the reference. Switching at selected vertices reverses exactly the edges crossing the selected cut, or adds s_i+s_j to edge ij. A triangle's three reversal bits have a switching-invariant XOR. On four vertices the four triangle XORs sum to zero, since each edge occurs twice. Conversely any even-weight face word occurs: switch to zero on the three edges of a chosen root, and the three faces through that root are the unrestricted remaining edge bits. The fourth face is their XOR. Thus 64 labeled reversal boards split into eight switching classes of size eight. In particular if the base face is zero, the other three satisfy the literal Rule 90 gate, left XOR right equals output.

## One coherent board for all overlapping rows

Use a common root * and ordered integer sites. For a binary tape x let S be forward shift and D=1+S over F_2. Write zero on the root edges and the reversal bit
    E(i,j) = (D^(j−i−1) x)_i     for i<j.
Equivalently E(i,j) is the switching-invariant XOR of the rooted face (*,i,j), independent of how the representative is switched. The consecutive length-(t+1) faces are precisely the staggered Rule 90 row at depth t: D^t is the usual left-XOR-right rule after recentering.

For two neighboring intervals of lengths a and b, their common-root tetrahedron gives the seam bit
    H(i;a,b) = E(i,i+a) + E(i+a,i+a+b) + E(i,i+a+b).
It is the base face XOR, and vanishes identically for every tape **iff a=b is a power of two**. To prove this, write z=D and hence S=1+z. The seam polynomial is
    z^(a−1) + (1+z)^a z^(b−1) + z^(a+b−1).
If a≠b, its least term is z^(min(a,b)−1), which cannot cancel. If a=b=d, factor z^(d−1); the remaining factor is 1+(1+z)^d+z^d. By Lucas, it vanishes exactly when d is a power of two. Otherwise its first nonzero term is z^(2^v₂(d)), so the first defect degree of the full seam is exactly d−1+2^v₂(d). The nonzero seam polynomial can be witnessed by a finite binary tape, since the shifts of a coordinate are independent input positions. Two nearby unequal lengths therefore do not obey the dyadic gluing law even though each rooted face is a legitimate Rule 90 read.

The flat case is the actual overlap formula
    E(i,i+2d) = E(i,i+d)+E(i+d,i+2d)
for d a power of two. It is precisely the doubling behind the two overlapping Sierpiński triangles: the upper face mark is the XOR of the two lower marks, with cancellation where their bit supports coincide.

## What an unrooted four-site window remembers

Take four consecutive sites of a stride-d arithmetic progression, d dyadic, and let y=(D^(d−1)x) along those sites. On its three short edges the bits are y_0,y_1,y_2; on the two double edges they are y_0+y_1 and y_1+y_2. On the long edge the bit is y_0+y_2, because on stride d it is the square of the first-difference operator. Thus the two consecutive triangle faces are flat and the other two both equal y_1. The unrooted window sees exactly **one** switching-invariant bit from these three inputs; the common root preserves all three as marked face XORs. This is a concrete obstruction to replacing the marked Rule 90 chart by an unrooted four-tournament classification.

All identities are binary tape identities and do not assert that a specific prime tape or an integer absolute-difference row has these switching properties beyond its parity reduction.
