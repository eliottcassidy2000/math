# The unequal-seam digit forest is a marked interval graph with explicit Smith factors

Kaczynski, 2026-12-21. Extend [Euler's digit-forest Smith test](./euler-unequal-seam-digit-forest-smith.md) and the [unequal-height seam law](./automorphism-tower-unequal-height-multirail-canonical-seam.md). The forest can be compressed to a single maximum-bottleneck tree; its cyclic factors are read directly, without scanning separate torsion levels. Its components also have a literal interval/chord geometry.

Consider paired rails of heights T_i and defects e_i. Rescale the canonical reverse read q_i to w_i=p^e_i q_i in C_(p^H_i), H_i=T_i+e_i. The local and pair conditions are exactly
```
w_i≡0 mod p^(2e_i),
w_i≡w_j mod p^L_ij,   L_ij=min(T_i,T_j)+min(e_i,e_j).
```
In particular 0≤L_ij≤min(H_i,H_j).

## 1. Explicit cyclic factors from a single marked tree

Add a distinguished zero vertex 0, of infinite height and fixed address w₀=0, giving edge weight L_i0=2e_i. For any two vertices define their closure height
```
B_ij = maximum over paths i→j of the minimum edge weight on that path.
```
All the original congruences are equivalent to the closed congruences w_i≡w_j mod p^B_ij, since congruence transport along a path loses at most the smallest height, and the original edge is one such path. This bottleneck height satisfies B_ij≥min(B_ik,B_kj) and never exceeds either endpoint's height.

Order the live vertices by nonincreasing H_i, with zero vertex first. For each i choose any earlier vertex P(i) maximizing B_ij, and put b_i=B_iP(i). Then the entire canonical read group has the direct cyclic decomposition
```
⊕_i C_(p^(H_i−b_i)).
```
This formula gives an actual named coordinate, not just a count: take
```
u_i=w_i−w_P(i) mod p^H_i,
```
which is valid because the earlier parent has height at least H_i. Each u_i is independently an arbitrary multiple of p^b_i modulo p^H_i. Conversely build the w_i from zero in the chosen order by adding u_i to its parent's truncated address.

To prove all closed constraints remain satisfied, for each earlier j observe B_iP(i)≥B_ij by construction and B_P(i),j≥min(B_iP(i),B_ij)=B_ij. By induction the parent's congruence with j is already established. Therefore the new address satisfies all its earlier-pair constraints, and all constraints hold at completion. This proves an explicit group isomorphism, including the usual carries. Sorting the resulting lengths gives the Smith exponents.

The closure heights can be obtained from any maximum spanning tree of the original weighted complete graph: for every pair, the minimum weight along its tree path is its maximum bottleneck. This familiar property follows by exchanging the weakest tree-path edge against any proposed better crossing path. Thus one marked graph tree supplies all cyclic factors, no need for a separate linear solve or torsion count at each precision.

## 2. The graph has exact interval geometry at every level

At digit level j, rail i is active iff H_i>j. Represent it by the open interval
```
I_i(j)=(j−e_i,T_i).
```
Two active intervals intersect iff both T_i+e_j>j and T_j+e_i>j, which is exactly L_ij>j. Thus the unpinned digit graph is an interval intersection graph, not an arbitrary graph.

A natural zero pin touches rail i iff j<2e_i. Every such interval contains the same midpoint j/2, because j−e_i<j/2<e_i≤T_i. Thus at a given level **all natural pins are in one interval component**. Other components are to its right (all nonpinned intervals start at or to the right of j/2). As j increases, every interval only shrinks from the left and eventually disappears; components can split but cannot merge, and no new natural pins appear. This makes the entire graph a refinement forest of nested one-dimensional components. The zero mark distinguishes the component that cannot yet carry a free digit.

In geometric terms the longest-lived rail of a component can retain its address; when a component splits, a smaller descendant carries only the difference from the retained parent above the split height. That is exactly what the earlier-parent Smith formula implements algebraically. A blind short rail therefore erases only the part of this interval forest connected below its endpoint, not necessarily the taller component's later digits.

## 3. Direct examples

For heights (4,6), defects (2,0), we have H=(6,6), pins (4,0), edge 4. Both maximal bottlenecks to the zero mark are 4, and both independent lengths are 2. This recovers C_(p²)².

For three rails T=(3,6,8), e=(3,1,0), H=(6,7,8), pins (6,2,0), pair weights L₁₂=4,L₁₃=3,L₂₃=6. Closure connects rail 3 to zero at height 4 through rail 2, even though its direct pin is zero. Ordering from tallest to shortest gives free lengths 8−4=4, 7−6=1, 6−6=0, so the group is C_(p⁴)×C_p. This is a nonlocal erased-prefix effect captured automatically by the bottleneck tree.

This is the exact graphical dictionary between the prior Recamán visited-prefix memory, the Ferrers/tournament two-shore overlap, and the gluing of marked integral lattices. It identifies both the forest geometry and the group-valued return at all heights without independently choosing digits or silently losing carry. The external task of making ordinary Aut move these intrinsic read coordinates remains open.
