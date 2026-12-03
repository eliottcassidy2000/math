# The first prime septuple with a dihedral symmetry

**PROVED with a finite folded census.** The least prime \(p\) for which a tournament with \(7p\) directed Hamiltonian paths admits a sevenfold rotation and an arc-reversing reflection inverting that rotation is **8069**. It is realized at order eleven, with full group of automorphisms and anti-automorphisms exactly dihedral of order fourteen. Without the reflection requirement the first primes are 593 and 827. [Substitution profiles and rotation-only thresholds](TOURNAMENTS.md)

## The marked eleven-site board

Inflate vertex zero of the rooted tournament with outmasks \((20,1,10,3,14)\) by the carousel on \(\mathbf F_7\) with winning differences 1, 2, 3. The quotient involution \((1\ 4)(2\ 3)\) fixes the root and interchanges every arc with a converse arc. Extend it by \(x\mapsto -x\) on the module. This gives the reflection; the translation gives the rotation. The first three run coefficients at the root are \(11,17,4\), with all others zero. The sevenfold quotient of its path count is
\[
 25\cdot11+234\cdot17+954\cdot4=8069.
\]
The paths as ordered vertex sequences carry a free automorphism action, so the automorphism-group order divides \(7\cdot8069\). The prime 8069 exceeds the number of vertices, hence cannot divide the automorphism group. That group is therefore \(C_7\). The exhibited anti-involution doubles it to \(D_{14}\) and acts on the seven addresses by multiplier −1.

## A lower bound when two orbits move

We may assume \(H\le 7\cdot8069=56483\). Three nontrivial rotation orbits already give \(H\ge175^3\) by the [cyclic orbit-profile theorem](../../../01-canon/theorems/THM-5094-cyclic-orbit-profile-cost-and-sharp-sevenfold-path-floor.md). If exactly two seven-orbits move, label them \(A_i,B_i\) so the rotation adds one to both subscripts. The cross edges satisfy \(A_i\to B_j\) exactly when \(j-i\in S\) for a fixed subset \(S\) of \(\mathbf F_7\). If \(S\) is empty or full, the two rotations act independently as automorphisms, since every remaining vertex is fixed and has uniform incidences with each orbit. Thus \(49\mid H\); the only prime quotient it could allow is 7, already excluded by the size floor. Otherwise the subtournament on these fourteen vertices alone has at least
\[
  175^2+2\cdot1638\cdot18=89593
\]
paths. Here is the counting argument.

Write \(h_A,h_B\) for the internal counts. The paths visiting both blocks contiguously number \(h_Ah_B\): each possible last vertex or first vertex supports exactly one seventh of its block's paths, and the fractions \(|S|/7\) and \(1-|S|/7\) apply in the two orders. For the run order \(A,B,A\), fix one of the 1638 ordered two-path covers of \(A\). Let its first run end at \(a\) and its last run start at \(b\). A Hamilton path of \(B\) starting at zero ends at some displacement \(d\). Its translation to start at \(x\) fits when \(x-a\in S\) and \(x+d-b\notin S\). For \(d\ne b-a\) at least one such \(x\) exists, because a nonempty proper subset of \(\mathbf F_7\) cannot have a nonzero period. A carousel has 25 path starts at zero, with endpoint multiplicities \((3,3,2,5,7,5)\); Paley has 27, with multiplicities \((1,1,8,1,8,8)\). The eight circulant presentations permute these entries. Excluding any one displacement still leaves at least 18 choices. The order \(B,A,B\) supplies the same lower bound. Paths of the three run types are distinct, and insertion of additional vertices cannot reduce an induced tournament's count. This bound uses just the internal paths and one break at a mixed seam.

## The finite classification with one moving orbit

Only a carousel module can occur, because Paley's context content is 63. Its strong component must account for the full \(7p\), as in the [rotation-only proof](TOURNAMENTS.md). An anti-automorphism normalizing the rotation preserves its moving orbit, hence preserves this component and induces an anti-automorphism fixing the contracted root. The group of ordinary automorphisms has odd order (an involution would reverse the arc between a transposed pair). Thus some odd power of the induced anti-automorphism is an anti-involution. It fixes the root and can fix no second vertex. The rooted quotient therefore has odd order \(2m+1\).

Write the other vertices in transposed pairs \((x_i,y_i)\), with the root pointing to each \(x_i\) and receiving an arc from each \(y_i\). To prescribe the whole tournament it suffices to orient the tournament on the \(x_i\) and give the symmetric binary matrix \(M_{ij}=\mathbf1_{x_i\to y_j}\) including its diagonal. The involution determines everything else. For \(m=5\), relabeling pairs lets the first tournament run through just the twelve five-site isomorphism classes; the matrix remains unrestricted.

In the table a pair of these records is discarded as soon as a paired-vertex deletion has normalized height greater than 8069. Every such deletion leaves the root and its full carousel intact, so induced-tournament monotonicity proves the discard. Deletions need not be strong; all low records, including disconnected-by-strong-components records, are kept for this pruning. At the displayed level we report the strong values. The singleton gives 25.

| Rooted quotient order | Records after hereditary pruning | All strong normalized counts at most 8069 |
|---:|---:|---|
| 3 | 2 | 309 |
| 5 | 16 | 1161, 4473, 4573, 4857, 5325, 8069 |
| 7 | 512 | 2781, 4569 |
| 9 | 440 | 7725 |
| 11 | 35 | none |

For larger odd orders the strong quotient itself has at least 625 paths by the [Busch order cutoff in THM-4744](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md). The inflated normalized count is at least 25 times that. In the table the sole prime is 8069; the only potentially deceptive smaller entry is \(4573=17\cdot269\). This proves least prime and least order. The restriction here is a reflection of the same sevenfold action. The unrestricted Chan–Pak spectrum is a different quantifier.

Run `python3 -B symmetry_check.py` here to reconstruct both the marked board and all the folded records, including the two-orbit endpoint calculation.
