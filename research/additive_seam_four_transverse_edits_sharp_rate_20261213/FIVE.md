# Five transverse edits have sharp direct-probe rate 51/26

Continuing the [four-edit sharp-rate and equality argument](README.md), for a known baseline with eight balanced phases let D₅(q) be the minimum fixed direct-edge budget detecting every nonempty set of at most five transverse row edits. Then
$$
   D_5(q)\ge\lceil 51q/26\rceil.
$$
This is exact for q=104m, m≥5, and is attained up to an absolute additive constant for all sufficiently large balanced sizes. In particular the fifth edit does not yet require the regular four-direction cost 2q. As before the lower bound holds for deterministic adaptive worst-case detection, since the unchanged input traces a fixed bank.

## Lower bound: the five-row path forbids two attachments

Keep the four-edit lower bound's classes L, A, B, H, counts l,a,b,h, total high excess T, and number s of H-to-L edges. No A–A edge is allowed, and every A has exactly one low neighbor.

If a B vertex had two A neighbors, its two A edges must be in its own circuit. Otherwise an outside edge at B can hide two edits if outside at A, or three along L–A–B if inside at A. At B toggle both A incidences. At either A, if the B edge is outside its circuit toggle only that edge; if inside its circuit toggle that edge and its low incidence. The low rows can cancel those incidences, even if the two low rows are the same (a basis star can toggle any subset). This is a hidden pattern on at most five rows. Therefore each B has at most one A neighbor.

For a row in H of degree D with u low neighbors, the code shortened to those u coordinates must now have minimum nonzero weight **at least five**. Otherwise at most four low singletons cancel its signature. The shortened dimension is ≥3−D+u. For D=5, this forces u≤2, and for D=6 it forces u≤3, from the elementary total-weight inequality: a binary code of dimension j and length u has total weight at most u·2^(j−1), too low to give weight at least five to each nonzero word at any excluded pair (D,u). For D=7 the same inequality excludes u≥6, giving u≤5. For D≥8 the trivial bound u≤D≤2(D−4) suffices. Thus s≤2T.

As before a+s=3l. The three remaining incidences of every A go to B or H, with capacity now at most b+4h+T−s, since each B takes at most one. Substituting gives 3a+4l≤q+3h+T. Using a=3l−s and h≤T yields
$$
   13l\le q+3h+T+3s\le q+10T,\qquad
   E=\tfrac12(4q-l+T)\ge \frac{51q}{26}+\frac{3T}{26}.
$$

## Matching construction on 13 row types

Use the circuit directions d₀,d₁,d₂,d₃=1,2,4,7. Each type has one copy for every phase x∈F₂³ and fiber coordinate w∈Z/mZ.

* There is one low type L. For i=0,1,2 connect L to type A_i by matching (x,w)↦(x+d_i,w).
* There are three B types B_(i,j) for each i, one per j≠i among 0,1,2,3. Connect A_i to B_(i,j) by matching of direction d_j without changing w.
* Within each B type join even phases to odd phases using its other three circuit directions d_c, c≠j. Along those three matchings add distinct voltages 0,1,2 to w when going from even to odd phase.

Every L star spans (a basis); every A or B star is a full circuit. The graph is bipartite by phase parity. It has no four-cycle: a cycle touching L would need two A rows to share a B row or both attach to two L rows, neither possible. A cycle touching A but no L would require traversing a B type and returning to the same A through its unique matching to that B type, hence returning through the same B row, or else two A rows sharing a B row. Both are impossible. Within a B type the three phase directions are independent, so a non-backtracking four-cycle would alternate two directions. Its voltage is twice the difference of the two voltages, nonzero modulo m≥5.

Distinct low rows are at distance at least five: any path of length at most four starting and ending at low rows would be L–A–L, L–A–B–A′–L′, or pass through another low earlier. An A row has just one low neighbor, a B row has just one A neighbor, and these rules exclude such a path. Now any hidden support on at most five rows must be a forest in the cancellation-edge graph. Its leaves must all be low because every other star has even signature. Two low leaves cannot fit in a tree of at most five vertices. Thus the bank detects every such edit.

There are q=104m rows and 204m probes exactly. For arbitrary large q=8M, use m=floor(M/13)−1 and the degree-four K_(4,4) remainder lift from the four-edit proof, on the remaining 13 to 25 rows per phase. Its four-cycle-free, bipartite, all-even bank also detects five edits. The additive error is at most (2−51/26)·200=100/13 probes. This gives the sharp leading rate for all balanced sizes, not an exact rounded formula for powers of two.
