# Three children, an old parent, and balanced binary lifts

## 1. What the ternary tree counts before quotienting

At one prime the allocations of its \(2m\) copies are \(a=0,\ldots,2m\). The three marked extensions are \(a\mapsto a,a+1,a+2\), corresponding to sending the next pair right, one each, or left. With a retained parent these are the three children of a ternary history tree. After forgetting the history they **overlap**. The quotient contains \(2m+1\) states, not \(3^m\). For a negative prime the Hilbert sign at the endpoint is \((-1)^a\), precisely the parity of central moves, so it descends even though the multiplicity of histories does not.

With \(P_m(t)=1+t+\cdots+t^{2m}\), the exact duplicate correction for \(m\ge1\) is
\[
 (1+t+t^2)P_m(t)-P_{m+1}(t)=tP_m(t)+t^2P_{m-1}(t).
\]
Thus counting all arrows of the ternary tree instead of one copy of each target would introduce a real bias. This is the slot-level counterpart of first choosing the measure and then imposing the proper-divisor boundary.

## 2. A graph with one fewer edge than vertices need not be a tree

Inherit the [line/star/cycle-plus-solo trijection](../trijection_four_nodes_three_edges_20261020.md). For a tournament with named forward Hamilton path, a free arc \((i,j)\) with \(j\ge i+2\) is a graph bit at \(\{i,j-1\}\) on one fewer vertex. This is a bijection of bits with the entire simple-graph cube, **not** a restriction that every encoded graph has one fewer edge than vertices. In the latter slice, if a graph has c components, its total cycle rank is exactly \(c-1\). The missing connections and surplus cycles balance. Choose and retain a spanning forest; replace its \(c-1\) omitted edges by \(c-1\) bridges between components along any chosen component tree. This repairs the graph to a tree in the minimum possible number of edge replacements, since one insertion can merge at most two components. In the tournament chart each replacement is two free-bit changes and leaves the named path intact. The three-child star is one graph in this family; it is not an invariant of every element.

At the four-site shadow of an order-five tournament this slice has 20 labelled states: 12 paths, 4 stars, and 4 triangles plus a solo. There are also 20 reflection-merged **edge reports** of the 64-tiling cube. The following gives an exact marked bijection while keeping the two move structures distinct:

1. Use complement to normalize one permanently reflection-fixed bit to 0; the other fixed bit is now a flag. The other four bits come in two reflected pairs. Regard them as two labels from \(\{00,01,10,11\}\) exchanged by reflection. Thus the report consists of a two-label multiset and a flag.
2. Convert this to an occupancy of three identical tokens on four labelled sites. If the multiset repeats x, choose either three copies of x or one of every other label, according to the flag. If the multiset is \(\{x,y\}\) with x≠y, choose which site gets the double occupation using the flag and a fixed label order.
3. Stars-and-bars makes this occupancy a choice of three of six positions, hence a three-edge labelled graph on four sites in a chosen edge order.

All steps invert exactly. This explains a reusable finite **address** for the twenty reports, but it does not identify a graph rewiring with the original antipodal/blue/black moves. The numerical equality is not generic: at order six there are 272 reflection-merged edge reports and 210 four-edge graphs on five sites.

## 3. A binary matrix has to specify which tilings its edges join

Let \(F_i\) be the tiling fibers over the ten merged nodes, of sizes \(m_i=1,2,10,1,9,9,11,5,13,3\) in the inherited canonical order. A symmetric Boolean matrix between \(F_i\) and \(F_j\) can descend as an *equitable* edge only if each row of that block has degree \(r_{ij}\) and every column degree \(r_{ji}\). Counting pairs requires
\[
 m_i r_{ij}=m_j r_{ji}.
\]
The smallest nonempty such block has degrees \(m_j/g,m_i/g\) where \(g=\gcd(m_i,m_j)\). Partition both fibers into g equal blocks and join matching blocks completely; this attains it. In particular a reversible one-to-one lift exists only for equal fiber sizes. Between fibers 11 and 13 the only symmetric nonzero equitable edge block is the full 143-entry rectangle. This concerns selectable matrices, not a claim about the physical edge incidence of the old metagraph.

If \(L\) replicates a node coordinate on all its tilings, then \(L^\top L=\operatorname{diag}(m_i)\). The unique orthogonal projector onto fiber-constant vectors has entries \(1/m_i\) on the diagonal blocks. Its exact denominator is \(\operatorname{lcm}_i m_i=12870\), and there is no integral self-adjoint splitting of the replication image if a nontrivial fiber is present. An integral section can be picked by marking one tiling per fiber, but that breaks the fiber symmetry. Thus the binary incidence, equivariant averaging and chosen lift are different operations. This is a finite model of an integral comparison obstruction, not an obstruction theorem for all shtukas.
