# Optimal pairwise probes without repeated coordinate pairs

The [complete two-sparse table](slack_seminar_pairwise_probe_complete_small_rank_table_20261209.md) permits parallel readings. Now require at most one probe on each unordered pair and at most one unary per coordinate.

**Theorem.** Over every \(\mathbb F_q\) with q>2 and \(4\le D\le r-1\), the optimum is still \(\lceil rD/2\rceil\), with no unary probes needed. At D=r every pair and unary is necessary and sufficient. At rank six and distance three, the exact simple cost is ten over \(\mathbb F_3\), but nine over every q≥4.

## Simple cut-optimal graphs with enough frustrated cycles

Use [Harary's construction](https://doi.org/10.1073/pnas.48.7.1142) with cut connectivity D and \(\lceil rD/2\rceil\) edges. For D=2k it is the kth power of a cycle; for D=2k+1 add the opposite matching at even r, or \(\{i,i+j\}\) for \(0\le i\le j,\ r=2j+1\). Give every edge the same nonidentity gain in a transitive orientation. Each triangle is unbalanced, so a full-support assignment must fail at least one probe per edge-disjoint triangle; proper support is detected by its cut.

For D≥6, the triangles \(\{i,i+1,i+3\}\) for all i cyclically are edge-disjoint, since their edge differences 1,2,3 are distinct and below half of r. They give r>D failures. For D=4,5 consecutive triples with starts \(0,2,\ldots,2\lfloor r/2\rfloor-2\) give \(\lfloor r/2\rfloor\) edge-disjoint triangles, enough when \(r\ge2D\).

At D4,r5 use \(K_5\), whose triangle-free satisfied subgraph has size at most 6. At r6 use the octahedron, with four disjoint-edge triangles corresponding to the four stars of \(K_4\) in its line graph. At r7 the cycle square has seven consecutive triangles with each edge in at most two, so four failures are required. For D5,r6,7 the triangle-free edge maxima are 9,12, giving the requisite failures at 15,18 total edges. For r8,9 the odd Harary augmentation of the cycle square has the following edge-disjoint triangle packs (vertices numbered from 0):
- r8: 012, 046, 135, 234, 567;
- r9: 012, 048, 135, 234, 456, 678.

The triangle-free bound follows by summing \(\deg(u)+\deg(v)\le r\) over its edges and using Cauchy–Schwarz. Thus all cut-optimal readings meet D, proving the incidence lower bound is attained. At D=r, each coordinate must appear in all r of its allowed supports; all pairs and unaries then work since a size-t support has \(t(r-t)\) crossing rows plus t unaries.

## Rank six, distance three: \(K_{3,3}\) versus the prism

At nine rows every coordinate must have degree three and every row be binary. The complement is 2-regular, so the graph is \(K_{3,3}\) or the triangular prism.

Over \(\mathbb F_3\), in \(K_{3,3}\) assign the column signs so one entire row is satisfied. Each of the other two row signs can now satisfy at least two of its three comparisons, so at least seven of nine vanish. In the prism first plan to satisfy the three matching edges, identifying top and bottom signs by a gauge. A balanced triangle attains three satisfied edges in one relative assignment and one in every other. An unbalanced triangle attains two in three relative assignments and zero in the fourth. If both triangles are balanced or both unbalanced, there is a common relative assignment satisfying at least four edges in the triangles combined. If one is balanced, satisfy it completely; the only bad case then is zero satisfied in the other triangle. Flip one vertex of that other triangle: it now satisfies two and still two matching edges are satisfied. In all cases at least seven vanish, excluding nine probes at D3. Ten work by choosing both prism triangles unbalanced and adding a unary; a full-support input fails at least three and every proper cut has size at least three.

For q≥4, use \(K_{3,3}\) with three rows of gains such that the coordinatewise ratio of any two rows has three distinct entries. In exponents for a generator of the unit group, use \(000,012,024\) if q−1=3 or q−1≥5, and \(000,012,031\) if q−1=4. On full support, if a row is fully satisfied then each other row satisfies at most one comparison. Otherwise each row satisfies at most two. At most six of nine vanish, and proper supports satisfy the cut bound. Thus the threshold is an exact difference in local gain geometry, not a change of degree.
