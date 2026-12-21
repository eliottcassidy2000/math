# Two stable alternating forms force genuinely longer null cycles in a cyclic rank-six witness

Kaczynski, 2026-12-21. Use [Gauss's five alternating-form charts](./gauss-rank-six-seven-probe-no-twisted-legs-or-swaps.md) rather than assuming that the relative degree-four permutation is the actual third matching. In a genuinely cyclic tensor T write f for its directed null permutation and A=T+T^transpose for the alternating 3-form. We obtain two unconditional exclusions of the involutive-null case within these charts, and a smaller linear orientation search when the diagonal is marked.

## 1. Elliptic type: no involutive null partner

The stable 3-form with every nonzero contraction of rank four is the trace of the volume form on F₄³:
```
A(v,w,z)=Tr_(F₄/F₂) det_(F₄)(v,w,z).
```
For nonzero v its contraction radical is precisely the F₄-line F₄v: if w is not in that line, choose z so the determinant has nonzero trace. This characterizes the all-rank-four orbit among Gauss's six representatives (their contraction-rank histograms are checked below).

If f²=identity, Gauss's exact identity A(v,f(v),-)=0 forces f(v)∈F₄v. Thus f preserves every three-point F₄-line. A passing cyclic border gives a bilinear form R over F₂ with R(v,f(v))=1 for all v≠0. On each two-dimensional binary line F₄v, its restriction must be nonsingular: a nonzero left-radical vector would have zero value against its matched partner, which belongs to the same line.

Fix ω∈F₄ with ω²+ω+1=0. The determinant of R restricted to the basis v,ωv is therefore one at every nonzero v, and zero at v=0. But the four entries R(v,v),R(v,ωv),R(ωv,v),R(ωv,ωv) are Boolean quadratics in six variables, so their two-by-two determinant has degree at most four. The nonzero indicator has degree six. Contradiction.

More generally the same argument excludes a null permutation preserving every F_(2^k)-line under a common linear border whenever the binary dimension n exceeds 2k: take the k×k determinant in the fixed scalar-multiple basis, of Boolean degree ≤2k. This conclusion does not require a Singer-equivariant permutation.

## 2. Split stable type: at least sixteen points have null-cycle length at least three

Write V=U⊕W with 3-dimensional binary U,W, and A=vol_U+vol_W. In the mixed sector v=(u,w) with u,w nonzero (49 points), its radical is the plane spanned by (u,0),(0,w). The only mixed nonzero point in this radical is v itself. Therefore every mixed point in a genuine 2-cycle of f must be paired with one of the 14 pure points. There are at most 14 such mixed points.

To bound fixed mixed points let Q(v)=T(v,v,-). Its polar form is A, so Q(u,w)=Q_U(u)+Q_W(w). A fixed point requires Q_U(u)=Q_W(w). Project Q_U to U*; it is a quadratic map with polar 3-volume. Its nonzero-input fiber multiplicities n_i obey Σn_i²≤19. Here is a direct proof. For each nonzero difference h, the equation Q_U(x+h)=Q_U(x), after projection, is affine with linear part A(h,x,-) of rank two. It therefore contributes at most one unordered collision pair. At least one of the seven differences contributes none: the scalar Q_U(h)(h) has Boolean cubic part the volume monomial and so is not identically zero. At such an h no collision is possible, because evaluating A(h,x,-) at h gives zero. Thus there are at most six unordered collisions among the seven nonzero inputs, and Σn_i²≤7+12=19. The same holds on W. The full V*-valued Q_U and Q_W only refine those projected fiber counts, so Cauchy–Schwarz bounds the number of fixed mixed points by 19.

Consequently at most 19+14=33 of the 49 mixed points can have f-cycle length one or two. At least **16 mixed points have cycle length three or greater**. This in particular excludes f²=identity in the split chart. It does not exclude permutations with longer cycles.

For identification, the contraction-rank histograms of the known six alternating orbit representatives are respectively
```
0:                         rank0 63
123:                       rank0 7, rank2 56
125+134:                   rank0 1, rank2 30, rank4 32
126+135+234:               rank2 7, rank4 56
156+234:                   rank2 14, rank4 49
135+136+146+236+245:        rank4 63
```
These were evaluated directly for all 63 nonzero vectors per chart. The split and elliptic cases above are the final two, distinguished exactly by those counts.

## 3. Smaller orientation search with the same marked diagonal

Fix A and Q(e_i) on the six basis vectors. This fixes the full quadratic diagonal Q by its polar identity. The remaining cyclic tensor freedom consists exactly of a symmetric *alternating* 3-form C: the difference of two such tensors is fully symmetric (their A agree) and zero whenever two arguments agree (their Q agree). There are 20 free coefficients in Λ³V*.

For a proposed directed match on independent v,w, the condition T(v,w,-)=0 now gives a linear affine system on just those 20 bits. Its first compatibility test is
```
Q(v)(w)=0,   Q(w)(v)=0.
```
These are the evaluations of T(v,w,-) on v and w. If they pass, the remaining four components are freely controllable by C: the map C↦C(v,w,-) onto the annihilator of span(v,w) is surjective by extending v,w to a basis. Thus one independent directed edge that passes its two compatibility bits imposes exactly four independent linear constraints. Reciprocal edges require A(v,w,-)=0; the rank and border checks still follow.

Multiple proposed matches can be handled by a single exterior-space elimination: the rank of their joint linear map is the dimension of the span of their subspaces v∧w∧V in Λ³V. This keeps the exact shared information between edges instead of treating their four equations as independent. For example on a fixed six-coordinate basis, six pair directions from the two disjoint triangles on complementary three-element shores cover all 20 triples; five coordinate pairs cannot do so, since the complementary ten pairs would contain a triangle by the elementary triangle-free extremal bound on six vertices. Thus the small orientation register has a genuine six-pair covering dictionary from K₃,₃.

This gives a way to search a cyclic candidate using the actual marked first/second contraction incidences and the 20-bit exterior overlap, rather than attempting 56-bit blind tensor enumeration. It combines the old dual K₅/K₃,₃ geometry, the elliptic/F₄ line structure, and the marked rank-one border information. Ordinary cyclic-only and asymmetric rank-six witnesses remain open; no converse to the degree test or general DDHO nonexistence is asserted.
