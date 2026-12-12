# Frankl 161: one empty tight bank forces the other in the matching case

**Conditional exclusion.** Retain the stabilized, no-triple, antichain-normalized, split-witness setting of the [two-empty-bank matching proof](nemenyi_frankl161_matching_clean_banks_degree_shadow_20261212.md). There are exactly three tight points x,y,z, two projected witnesses u,v, seven x-edge bases, both y,z vary on those bases, and the exterior witness graph is a two-edge matching. If either tight basis family has only the empty inactive trace, then so does the other. Thus all surviving matching branches have at least two inactive traces in each of the two basis families. This does not decide those branches or raise the proposed 161 bound.

As before, H is the x-deleted x-bearing family, L the x-free family, |H|=80 and |L|=81. The three tagged rows of H∩L have witness tags u,v,uv and contain both y,z. The four witness-free rows of H∩L have tight traces either 00,10,01,11 or 10,01,11,11 by the [split absorbers](frankl161_split_witness_absorbers_erdos_20261211.md). The active matching edges are e and f, with union T. The three masks e,f,T with each of the three nonempty witness tags are paid H rows in tight trace 00 with empty inactive trace. The shell consists of the full set and all co-singletons on the projected ground.

## Use the degree equality on the clean side

Suppose every y-basis has empty inactive trace. All y-bases omit x,z,u,v. Their original rank is at least four, so each contains at least three active points, hence contains one of the two edges. Every L row bearing y contains such a basis. If it bears a witness, it must therefore be one of the three tagged H∩L exceptions: it lies above the same witness-tagged edge in H, and H is an upper ideal.

Write l=deg_L(y). Each of the other l−3 rows A is witness-free and forces the three H rows A+u, A+v, A+u+v, by joining to the corresponding tags on any matching edge in A. These three shadows are injective across all source rows. At least two of the four witness-free H∩L bases also contain y, and cannot overlap the shadows. Consequently
\[
80-l=\deg_H(y)\ge 3(l-3)+2,\qquad l\le21.
\]
The complementary count |H\setminus y| is exactly l, since |H|=deg(y)=80, not just at most the same scalar bound.

## Spend that budget on the opposite side

The H rows omitting y include the shell co-singleton missing y, the nine 00 packets, and at least one witness-free H∩L row. These are eleven distinct rows. So there are at most ten further H rows omitting y.

For each z-basis B, adjoin either matching edge or T; retain the active mask and the inactive trace, and give each result all three nonempty witness tags in tight trace 01. Let K count the distinct physical masks before multiplying by three, and let g be the number of different inactive traces among z-bases. Every trace contributes the mask T. At least two additional active masks are forced: choose a basis omitting one fixed endpoint of f and adjoin e; choose another basis omitting one fixed endpoint of e and adjoin f. Such bases exist because the z-basis intersection is exactly {z}. These masks are proper and different, one containing e and not f, the other containing f and not e. Thus K≥g+2.

The resulting 3K rows can overlap the eleven paid rows only in the single shell co-singleton missing y. Therefore 3K−1≤10, so K≤3 and g≤1. All z-bases then have the same inactive trace, which must be empty by their intersection property. That is the [already excluded case](nemenyi_frankl161_matching_clean_banks_degree_shadow_20261212.md). By symmetry, we may start on either side. No enumeration is required.

## Quantitative form for the remaining banks

Let d_y count y-containing L rows whose active mask contains neither full matching edge, and g_z count the distinct inactive traces of z-bases. Without the clean assumption, at most three of the remaining l−d_y edge-containing L rows can be tagged. Charging the injective triple shadows of the rest gives
\[
80-l\ge 3(l-d_y-3)+2,\qquad 4l\le87+3d_y .
\]
The opposite-side argument still gives \(l\ge11+3(g_z+2)-1=16+3g_z\). Consequently
\[
d_y\ge 4g_z-7 .
\]
The symmetric inequality holds with y and z exchanged. In particular when both sides have at least two banks, each side needs an edge-free basis: an edge-free row contains a basis of its tight mark, and that subset remains edge-free. A bank supporting such a basis is nonempty in inactive coordinates because the basis needs at least three exterior points. Three opposite banks already force five edge-free rows. This refinement directly distinguishes merely adding a bank from adding genuinely new admissible active masks.
