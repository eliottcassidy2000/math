# 000126 — universal cubic residue-histogram rigidity at five, with hidden Smith factor 15

Cycle 193/223. Independent arithmetic/combinatorics. The previous cube's mod-five α divisibility was established by 1368 finite cube charts. We can remove the cube assumption, replace exhaustive enumeration by a four-type integer incidence theorem, and retain much more information than the coefficient α.

Let any cubic bipartite graph have edge labels q_e that are units mod5, and suppose every vertex has the same incident sum S mod5. Each shore reads each labelled edge once. Put a_e=3q_e−S mod5; each vertex's triple has sum0 mod5 and excludes residue −S. If S=0 the allowed residue set is {1,2,3,4}; if S≠0 scale all a_e by the same nonzero factor so the excluded residue is 1, allowed {0,2,3,4}. There are exactly four unordered zero-sum triple types in either case:
* excluded0: (1,1,3), (1,2,2), (2,4,4), (3,3,4).
* excluded1: (0,0,0), (0,2,3), (2,4,4), (3,3,4).

For each type let its incidence vector be its count of the four allowed residue labels, as an INTEGER vector. The two four-by-four incidence matrices (column=type, row=residue) are
A0=[[2,1,0,0],[0,2,1,0],[1,0,0,2],[0,0,2,1]],
A1=[[3,1,0,0],[0,1,1,0],[0,1,0,2],[0,0,2,1]].
Both have determinant −15 and Smith normal form diag(1,1,1,15) (gcds of 1-,2-,3-minors all 1 and absolute determinant 15).

Let n_L,n_R be literal integer counts of vertex types on the two shores. The edge residue histogram is identical, so A_s(n_L−n_R)=0 over Z, forcing n_L=n_R exactly. Do NOT reduce this equation mod5: doing so produces a one-dimensional false ambiguity, precisely the torsion-15 factor. That would lose the actual count information.

Consequently **the entire multiset of unordered vertex triples mod5 agrees across shores**, not just their product sums, and after reversing the affine change the multiset of q-products mod5 agrees. This works for arbitrary cubic bipartite carriers, no connectivity, equal integer margins, simplicity, or prime hypothesis beyond units mod5 is required for the residue argument.

## Corollary for prime-labelled additive magic flow trades
For actual odd prime factors above 5 with common exact vertex sum, zero-centered translation gives Δe₂=(ΔΣB²)/2 and homogeneous degree six as in 125. Our mod-five histogram rigidity implies 5|α=Δe₂ for all cubic bipartite semimagic trades, without a 4×4 enumeration. The binary parity-count proof of 125 and the ternary minority-edge matching proof also apply (on each connected component in the all-one-sign mod3 case). Thus 2⁸3⁴5=103680 divides α throughout the cubic physical trade family. The cube and 3×3 Latin examples are two manifestations of one residue-histogram gate; sharpness as integer unit labels was already shown in 125. This does not require that a given trade lift occur inside an actual prime-free Andrica interval.

## Why this is an actual continuous/discrete dictionary
Over Q the integer histogram matrix is invertible, but over F₃ and F₅ it loses a dimension; treating the local colours as field coordinates rather than exact population counts creates a phantom degree of freedom. The torsion is exactly cyclic fifteen. At a prime ℓ where the incidence matrix has more types than independent integer residue columns, this mechanism need not give rigidity; e.g. mod7 already allows the nonzero α charts in 125. Thus the five threshold is not asserted to generalize to arbitrary alphabet size.

## Fresh archives
* [Quarter torsion toothpick Smith computation](../04-computation/lrc14_quarter_torsion_toothpick_codex_20260722.py): exact integral count matrices can have a small characteristic-dependent kernel without a rational one.
* [Residue-six triple certificate](../04-computation/lrc14_residue6_triple_certificate_codex_S18.py): retain the complete local type histogram, rather than only one spectral scalar.
* [Octahedral prime-power classification](./euclid-crypto043-octahedral-prime-power-classification.md): arithmetic cutoff depends on exact prime-local forms, not a presumed smooth interpolation.
* Hardy's 81-edge axis-line carrier and Fermat's separating-coloring bank retain named physical triples; this theorem says the four-type five-residue histogram cannot differ across shores of any such cubic carrier. The residue Smith defect is not an extra arithmetic degree of freedom over integer counts.
