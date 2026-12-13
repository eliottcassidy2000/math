# Exact shared Catalan defect count at a prime shore modulus

2026-12-13. This refines the
[one-exception rounding lemma](https://github.com/eliottcassidy2000/math/commit/6ae69187f100306eaa48165910e8ffbe1e4e630d)
when the prescribed mass is divisible by the Catalan factor but not
the full period. The result counts non-tight charts. Their actual
defect amounts can still vary by residue, so it does not optimize the
weighted score in general or settle Erdős #600.

Let C=Catalan(k), p=2k+1 be prime, and L=Cp. A shore edge uv is tight
iff its widths are both divisible by C and their divided residues are
opposite mod p. In this theorem require every width to be divisible by
C. Prescribe total width M divisible by C but not L.
Assume each shore has a real target x_v, their sum is M, and the
interval (x_v-L,x_v+L) lies within its allowed widths. Assume also any
two permitted choices in these intervals for an edge lie in the
deep central chamber. This makes every phase label independently
available while allowing the total to be enforced.

For disjoint shore sets A,B let U=A union B and write delta(U) for
the size of its edge boundary in the shore graph. Then the minimum
number of loose charts is exactly

    min [delta(U)+e(A)+e(B)] over disjoint A,B with
    |A|−|B| nonzero modulo p.

## Upper bound and actual integer allocation

Given A,B choose r=(M/C)/(|A|−|B|) mod p. Give their members
divided phases +r and -r, and give other vertices phase 0.
The total divided phase is right. For each vertex choose the
largest width in its required phase class at or below x_v. These
lower representatives differ from x_v by less than L. Their
total has the correct residue modulo L, so the residual mass is
qL with 0<=q<# of nonzero residuals, except when it is already
zero. Raise q of those vertices by L. All resulting integer widths
are within L of target and the total is M. Edges outside U or between
A and B are tight; exactly the stated three sets of edges are loose.

## Lower bound by isolating one signed orbit

Take any allowed allocation. Partition its nonzero phases into
unordered opposite pairs {r,-r}, giving sets A_r,B_r. Since the
total phase M/C is nonzero, some block has
r(|A_r|−|B_r|) nonzero modulo p. Thus that block is a candidate in the
minimization. All edges from its union to any other block, including
phase zero, are loose, as are the within-sign edges of its own block.
So the original allocation already loses at least its displayed cost.
Reassigning other phases to zero and scaling this one block attains the
bound. No counting of defects in different blocks twice is required.

## A bridge can absorb the entire rounding defect

Take a 5-cycle joined by a single bridge to K_{2,3}, with no other
cross edges. This graph is triangle-free and has minimum degree 2.
The shores of K_{2,3} have difference 1, so the optimization gives
cost at most 1; there cannot be a globally tight assignment since the
host is connected and nonbipartite and M is nonzero modulo L. Thus the
exact loose-chart count is 1, strictly better than charging one
minimum-degree vertex. In the unique-page realization, give each
shore edge its private center. This remains a theorem about the local
chart pipeline, not the unrestricted extremal graph problem.

For composite p the lower bound still identifies a contributing block,
but its imbalance need not divide the total residue in Z/pZ. Several
blocks may then be needed. If widths not divisible by C are allowed,
some additional configurations outside this optimization may be cheaper.
