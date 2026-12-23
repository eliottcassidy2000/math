# All-order named Gram flux eigenbasis under regular tournament doubling

Ordered session 154/223; pinned crypto-notes manifest directory 000113 (manifest only). Independent matrix harmonic analysis strengthening 111's fourth-centroid doubling and 112's Gram bridge.

Let S be signed skew adjacency of a regular tournament, G=SS^T=-S², S1=0. For any function φ on offdiagonal Gram entries define oriented flux
F_φ(v)=sum_{u→v}φ(G_uv)-sum_{v→u}φ(G_uv).
In the standard plus/o/minus doubling from 107, the skew matrix is
S'=[[S,-1,S+I],[1^T,0,-1^T],[S-I,1,-S]],
where the column/row of ones has old length. Direct multiplication yields
G'_{++}=G'_{--}=2G+J+I,
G'_{+-}=G'_{-+}=-J,
G'_{+,o}=G'_{-,o}=-1
(and center diagonal equal to new degree n'-1).
Thus on distinct same-copy pairs G'_uv=2G_uv+1, on every cross-copy or center pair G'_uv=-1.

**Theorem (all functions).**
F'_φ(v^+)=F_{φ(2x+1)}(v),
F'_φ(o)=0,
F'_φ(v^-)=-F_{φ(2x+1)}(v).
Proof: all cross/center pairs have the same Gram entry -1, and their oriented signed count is zero at each vertex (global regular row sum and regular same-copy row sum). Within plus the old orientation is unchanged, within minus reversed. At o all Gram values -1 and equal in/out count. This verifies the law directly.

In particular center the register at the DRT Gram value -1: for integer m>=0 let φ_m(x)=(x+1)^m. Then φ_m(2x+1)=2^m φ_m(x), hence EVERY named polynomial harmonic moment has exact signed gain 2^m:
F'_m=(2^m F_m,0,-2^m F_m).
The m=0 and m=1 moments vanish for every regular tournament (degree and common-neighbor first-moment balance). By 112, D_v=F_2(v)/16, so the fourth centroid's gain4 follows in one line, independently checking the local enumeration in 111. More generally after h doublings a named m-moment is scaled by 2^(mh) with sign determined by the number of minus choices; all vertices introduced as distinguished centers have moment zero thereafter.

The entire offdiagonal Gram defect support separates into two old copies at each doubling, with exact doubled values; cross-seam pairs sit exactly on the DRT baseline. Therefore the aggregate trace-like even moment grows by a distinct multiplicity factor while the oriented flux cancels pairwise. This is a concrete structural harmonic dictionary, not just a numerical pattern.

Three roots: prior Gram diamond variance and switching-harmonic work, Rule90/Pascal named dyadic copies, and the nine-clock antisymmetric partner mode. All polynomial orders are now captured by one affine centered spectral action. This does not imply all SCC centroid orders are polynomial Gram fluxes, nor classify general tournament topology.
