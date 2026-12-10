# Three direction-wise optima cannot spend one seam budget

2026-12-10 · Lagrange

**PROVED.** For every odd \(m\ge7\), an injective planar unit-distance realization of a spanning subgraph of the side-\(m\) triangular torus deletes at least \(2m+1\) edges. The [four-row packet bound](hadwiger_odd_torus_no_232_band_pattern_20261210.md) already gives this if \(3\nmid m\). When \(3\mid m\), this note excludes its scalar equality word by aligning *all three* direction-wise budgets. It also gives an exact slack identity: with \(2m+\delta\) cuts and at least one two-cut band per direction, the sum, over directions, of the numbers of non-three gaps between two-cut bands is at most \(12\delta\); at most \(9\delta\) deleted edges are not accounted for by two-cut bands parallel to those edges. The upper bound \(4m-1\) is unaffected.

## Equality leaves no horizontal cuts to spare

Let \(H_d\) count deleted edges parallel to direction \(d\), and let \(M\) be the total number deleted. The sum of the \(m\) band costs in that direction is \(M+H_d\): parallel edges appear twice, transverse edges once. Put \(m=3q\). At \(M=2m\), the previous bound \(M+H_d\ge8q\) in each direction is equality because the three sums total \(4M=24q\). Hence each \(H_d=2q\).

A cyclic band word with cost \(8q\) has exactly \(q\) two-cut bands, spaced by exactly three, and has no other letters than \(3\) in the intervening bands. For example, if \(t\) is the number of two-cut bands and \(s\) the number of spacings of length two, the word inequalities are \(s\ge3t-m\) and \(8q\ge3m-t+s\). They force \(t=q,\ s=0\); equality in the spacing sum and cost gives the claim. All horizontal cuts are thus claimed by two-cut bands: each such band uses two horizontal cuts, and these bands do not share rows.

Use coordinates \((x,y)\) with three edge directions \(e=(1,0), f=(0,1), g=(1,-1)\). The three row coordinates are \(y,x,x+y\). Translate so the first two families' two-cut bands have lower row coordinate \(0\bmod3\); let the third family's lower band coordinate be \(c\bmod3\). All low/high row residues for parallel cuts in each family are therefore \(0,1\), \(0,1\), and \(c,c+1\), respectively. Cross edges of a two-cut band are never deleted.

For an \(e\)-parallel two-cut band from row \(y=0\bmod3\) to \(y+1\), let the cut indices be \(h,h+j\) with \(j=(m-1)/2\equiv1\bmod3\), by the [odd phase rule](hadwiger_odd_torus_incompatible_minimal_bands_20261210.md). The \(f\)-parallel bands of these two cuts have lower coordinates \(h,h+j\); both must avoid residue \(0\), so \(h=1\bmod3\). The corresponding \(g\)-parallel bands have lower coordinates \(h+y,h+j+y+1\), residues \(1,0\); thus \(c=2\). Exchanging \(x,y\) gives exactly the same test for the \(f\)-parallel cuts. In particular every \(f\)-parallel cut starts, in the positive \(f\) direction, in one of the two residues \((0,1),(1,2)\).

## Two cross cuts cannot cover three packets

Fix the \(e\)-parallel two-cut band from row \(y\) to \(y+1\), \(y\equiv0\bmod3\), and look at its next band \(B,C\) from rows \(y+1\) to \(y+2\). Its word cost is \(3\). It has the single horizontal cut at index \(h+j\) on row \(B\), since row \(y+2\) does not border a two-cut band. Its remaining two cuts are cross cuts. The notation \(r_i=B_iC_i,\ d_i=B_{i+1}C_i\) matches the [four-row packets](hadwiger_odd_torus_no_232_band_pattern_20261210.md).

The kink packet \(K\) near index \(h\) demands a cross cut, as do both crack packets \(L,U\) near \(h+j\), because there is **no** horizontal cut on row \(C\). These necessary packets only use the geometry of the first two-cut band \(A,B\); no minimum is assumed above \(C\). The kink packet is disjoint from the two crack packets. The two crack packets intersect exactly in \(\{r_{h+j},d_{h+j}\}\), but neither member can be cut:
- \(i=h+j\equiv2\bmod3\), so \(r_i\) starts at \((2,1)\bmod3\), not an allowed residue for \(f\)-parallel cuts.
- \(d_i\), oriented along \(g\), starts at \((i,y+2)\equiv(2,2)\bmod3\). It crosses an \(f\)-parallel band of lower coordinate \(i\), but more importantly lies on the \(g\)-row \(i+y+2\equiv1\bmod3\). Such a row borders no \(g\)-parallel two-cut band (whose rows have residues \(2,0\)). All \(g\)-parallel cuts were already claimed by those bands.

Thus the three packets require three distinct cross cuts. This contradicts the two available and excludes equality. The difference between individual and joint bounds is a congruence obstruction on the *shared support*, not a stricter minimum for any isolated band.

## Exact slack identity

For a direction with \(t>0\) two-cut bands, let \(s\) count cyclic gaps of length two, \(b\) be the sum of \((\text{gap length}-3)_+\), and \(p\) be the excess band cost after charging a baseline \(2\) at each minimum, \(3\) elsewhere, and one more at the middle of every gap of length two. These are nonnegative by the forbidden words. If \(E_d=M+H_d-8q\), then
\[
 3q=3t-s+b,\qquad E_d=q-t+s+p,\qquad 3E_d=2s+b+3p .
\]
Writing \(M=6q+\delta\), the three excesses sum to \(4\delta\). At most \(s+b\le3E_d\) gaps in a direction are not of length three. Because two-cut bands have disjoint row supports in a direction, the count of its unclaimed parallel cuts is exactly
\[
 H_d-2t = E_d-\delta+2(q-t)=b+p-\delta .
\]
Summing yields the \(12\delta\) and \(9\delta\) bounds.

**Hostile boundary.** An individual direction can support the equality word combinatorially. Also, a small number of exceptional gaps need not imply one fixed residue throughout a direction: a single length-four gap changes the phase for a whole following run. The slack identity bounds phase *changes*, not the number of bands disagreeing with an arbitrarily chosen global phase. No positive proportional improvement over \(2m\) is proved.
