# The two independent changes at 15 and 16

Let \(Q(S)\) be the simple graph on a set of positive integers \(S\) joining distinct vertices when their sum is a square. For a connected graph let \(W(G)=\sum_{\{u,v\}}d_G(u,v)\) be its Wiener index. On a disconnected graph sum this quantity over components. On a path of order \(m\), exactly \(m-i\) pairs have distance \(i\), hence
\[
                     W(P_m)=\sum_{i=1}^{m-1}i(m-i)=\binom{m+1}{3}.
\]
This is precisely the Pollock score \(F(m)\) of a rank-\(m\) mark. Appending an endpoint changes it by \(1+2+\cdots+m\).

## A square of labelled changes

Start with the three components of \(Q(\{1,\ldots,12\})\): \((2,7,9)\), \((12,4,5,11)\) and \((10,6,3,1,8)\). Keep their labels and independently include 15 and 16. The birth at 15 was discarded by the full-prefix one-neighbor filter of the [earlier tripartition](../square_sum_345_leech_divisor_balance_20261130/README.md); restore it for this construction.

* Site 16 extends the first path at 9. Its distances to \(9,7,2\) are \(1,2,3\). Thus \(W\) increases from 4 to 10, exactly the rank-3 to rank-4 suffix edit.
* Site 15 joins 10 and 1 on the third path, closing the unique pentagon \((1,3,6,10,15)\). Keep 1 marked; it also carries the pendant edge to 8. The distances from 15 to the five old sites sum to 8. The pairs \(1,10\) and \(8,10\) each get one unit closer. The net \(W\) gain is 6, from 20 to 26. The ordered-pair distance sum \(2W\) therefore gains 12.
* The two births have disjoint supports and there is no edge \(15,16\). With \(c,s\in\{0,1\}\) indicating the presence of 15 and 16, the changes in **ordered distances on the third component, unordered distances on the first, and pentagons at 1** are exactly \((12c,6s,c)\). On the tournament the same vector records the change in ordinary path count, the change in the five marked rows' sum, and the change in directed pentagons through the designated mark, when \(c\) selects all three core reversals together and \(s\) selects the suffix swap. Both diagrams give \(12(c-s)\) for the change in the first reading minus twice the second. [Physical tournament ports](../paley21_quintic_ports_20261203/PORTS.md)

This matches the four readings at the corners, with the three core flips grouped. The three square-sum edges bypassed along \(10,6,3,1\) form a connected path on four vertices. The three reversed tournament arcs have support \(P_3\sqcup P_2\) on five vertices, preventing an identification of those edge incidences. The first component cannot supply the pentagon by closing \(2,7,9,16\) with one more integer: a common new neighbor of 2 and 16 would make two squares differ by 14, impossible modulo four.

**Scope checks.** In the graph on the selected sites, whole-graph \(W\) rises from 34 to 46 after both births. In the full prefixes the intervening vertices 13 and 14 connect the three lineages, giving \(W(Q_{14}),W(Q_{15}),W(Q_{16})=419,488,601\). In the original filtered forest, 16, 17 and 18 have successive gains 6, 15 and 8. In the last step 18 branches at 7, yielding total \(W=63\); the same-size path would have given gain 10. The three edge counts in lineage order are then \((4,3,5)\). In the full prefix, 19 has two earlier neighbors, 6 and 17.

## When do the two gains agree?

**PROVED.** Suppose \(v_0,v_1,v_2,v_3\) is a path in a tree. Delete its three edges and let \(n_i,D_i\) be the size and the sum of distances to \(v_i\) in its remaining component. Add a vertex adjacent exactly to \(v_0,v_3\). It creates one pentagon and
\[
       \Delta W=\sum D_i+n_0+2n_1+2n_2+n_3-n_0n_3 .
\]
The positive terms sum distances to the new site. Among old pairs, exactly those projecting to opposite ends of this path get one unit closer. The formula explains why the same 15 birth contributes 69 in the full \(Q_{14}\) tree.

For a path with a single tail of \(t\) further edges attached to one end of the three-edge segment, the formula reduces to \(5+\binom{t+1}{2}\). An independent endpoint extension of \(P_m\) gains \(\binom{m+1}{2}\). Equality is equivalent to \((m-t)(m+t+1)=10\). The only nonnegative cases with \(m>0\) are \((m,t)=(3,1),(5,4)\). Both occur with consecutive integer births on induced square-sum graphs. The second starts from the disjoint paths
\[
 (23,13,12,4,21,15,1,8),\qquad(14,22,27,9,7).
\]
Among these sites 28 connects exactly to 21 and 8; 29 connects exactly to 7. The two gains are 15, giving \((30c,15s,c)\) with 21 marked. The classification concerns this tail geometry; other branches have the response in the general formula.

## A four-flip tournament for the second case

**FINITE-EXACT.** The \((30,15,1)\) square has a tournament realization ending at \(7p\) for the ordinary prime \(p=2447\). Use the [single-outneighbor left chain](../prime_transport_fifth_repair_20261203/REPAIR.md) at \(k=5\), with rooted profile \((h,R,e)=(33,33,1)\). In dual coordinates the two eight-site right boards, both rooted at site 7, have outmasks
\[
 (188,137,242,244,194,146,35,64),\qquad (148,137,242,245,130,147,51,64).
\]
Their rooted profiles are \((253,268,94)\) and \((257,264,64)\). The one-return-arc join law gives a change of \(4h-4R+30e=30\), from 17,099 to 17,129. The root-starting path counts on one, two and three right sites change from \((1,1,3)\) to \((1,1,4)\). Every mixed pentagon passes through the return arc; those with two left sites through the chosen left outneighbor have one eligible left segment, and those with three or four left sites use the unchanged shorter right prefixes. The marked pentagon count therefore gains one, from 28 to 29. For the same chain family its value is \(\binom{k+1}{3}+k+s_3\), with \(s_3=3,4\).

Append a transitive suffix of length 20. The five fixed ranks are \((5,14,15,18,34)\) and \((6,14,15,18,34)\). At both endpoints \(H=2\sum F(j)+1\). In physical zero-based labels the only reversals are \(10\to7,12\to7,13\to11\) in the core and \(23\to15\) in the suffix. Independently, the nine-site board with masks \((188,341,208,294,488,326,9,106,197)\) has \(p=2447\) ordinary paths and can be extended by a transitive suffix with the five positive ranks \((2,3,8,10,18)\). The new example verifies a lower prime, an upper marked repair, and their septuple relation. Its initial upper height is \(7p-30\). It supplies no extra lower transition or general prime-coverage claim.

Run `python3 -B distances_check.py` for exact induced edges, shortest distances, marked pentagons, all four states of both constructions, and prefix controls.
