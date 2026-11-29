# How two or three source classes acquire exponentially many common neighbors

**PROVED, with finite-exact seeds.** For every \(d\ge1\) the converse-merged metagraph on **every** \(N\ge 6d+6\) contains a \(K_{3^d,6^d}\) and a \(K_{2^d,14^d}\) in its paired-black support. At \(N\ge6d+20\) each can be chosen **induced in the combined simple support**, even after blue lines are restored. The five-site classes of heights 11 and 13 give the corresponding \(K_{2^d,2^d}\) at \(N\ge5d+6\), induced at \(N\ge5d+20\). All displayed vertices are pairs of non-self-converse classes. Multiple physical lines per adjacency are allowed.

The six-site triple here shares six distinct *ordered-port* neighbors. A triangle of direct adjacencies among three six-site nodes is a different predicate. Among the two six-site height-37 classes, all \(2^d\) source words even have the **same** Hamilton count and share all \(14^d\) displayed neighbors.

## The marked observation in orders four through six

Use the ordinary isomorphism class \(A\) as a row. A column \((V,f,g)\) is an ordinary tournament with an ordered pair of distinct vertices up to isomorphism preserving their order. An incidence is a Hamilton frame of \(A\) whose nonframe chord complement has type \(V\) and starts at \(f\), ends at \(g\). In the [inherited marked stabilization theorem](../session314_metagraph_constraint_algebra_20261113/HISTORICAL_BRIDGES.md) a symmetric transitive sandwich can recover the column up to reverse-converse. Here we use a pair of different end blocks to keep its two orientations distinct and combine columns at arbitrarily many positions.

**FINITE-EXACT.** The following entry in column \(r\) counts the largest number of ordered-port columns simultaneously incident to \(r\) distinct ordinary rows. The universe is every path mask at the stated order. Each column's set of rows contributes one to the common-neighbor count of each nonempty subset of that set.

| Order | 1 row | 2 rows | 3 rows | 4 rows | 5 rows |
|---:|---:|---:|---:|---:|---:|
| 4 | 5 | 0 | 0 | 0 | 0 |
| 5 | 12 | 2 | 0 | 0 | 0 |
| 6 | 37 | 14 | 6 | 2 | 1 |

At four sites, reverse-converse identification of the columns of the mass-five node gives three blue columns and one black column. Every marked column belongs to just one ordinary source row. At five sites, the classes of heights 11 and 13 have seven and eight reverse-converse column orbits, respectively. They share exactly one, black on both incidences. Before identifying reverse-converse, it is the pair 359, 867. An asymmetric outside context can therefore read **two** common choices in each position that the symmetric context sees as one.

The ordinary atlas row labels, upper-arc column codes and literal source path masks give small certificates. A column code is the minimum of the upper-arc binary mask over label orders with \(f\) first and \(g\) last, scanning pairs lexicographically with the first pair in the least significant bit. Source masks use the [inherited atlas's tile order](../merged_metagraph_black_quotient_bridges_20261020/census.py).

| Order | Ordinary row | \(H\) | Source masks for successive common columns |
|---:|---:|---:|---|
| 5 | 3 | 11 | 42, 14 |
| 5 | 7 | 13 | 44, 38 |
| 6 | 17 | 33 | 531, 758, 842, 666, 863, 191 |
| 6 | 18 | 37 | 563, 764, 172, 698, 687, 159 |
| 6 | 26 | 37 | 217, 762, 284, 732, 415, 799 |

The six columns in the last three rows are \(3483,10671,10697,11663,27037,27038\). Rows 18 and 26 also share eight more columns. Their complete set of fourteen and the \(2\times14\) witness masks are printed by the replay.

## Independent choice at each position

**PROVED.** Suppose \(p\) ordinary rows at one order \(m\ge2\) share \(q\) distinct ordered-port columns. At every \(N\ge md+6\), build a source from \(d\) row choices by ordinal join. The first block is a transitive triple, the last is a directed triangle. Insert \(N-md-6\) singletons just after the first block. A Hamilton frame concatenates the block frames. Choosing the path inside each row realizes any prescribed word of \(d\) columns.

In the literal nonframe complement, cross-block arcs point to earlier blocks except for the single path arc across each consecutive boundary. For an interior block with \(L\) earlier vertices and old complemented internal score \(s(v)\), its score in the output is

\[
 L+s(v)-[v=f]+[v=g].
\]

The old first vertex has a successor and the last has a predecessor. Thus the scores of a block of size \(m_i\) fill positions exclusively in \([L,L+m_i-1]\), allowing repeated scores. A singleton satisfies the same bound. The first and last blocks omit the absent outer seam term. The first block has scores at most \(m_1-1\) since its terminal vertex has a predecessor. The last has scores at least \(L\) since its initial vertex has a successor. Each score interval therefore picks out precisely its own vertices. Its unique forward seams name the ordered endpoints of each interior block. Conversely the word of ordered-port columns determines every output arc up to isomorphism, since the only exceptions to the uniform cross-block directions are these named seams.

Oriented source words are distinct because strongly connected components are totally ordered. Each component lies in one original block, and the known block sizes cut the ordered component list uniquely. The initial source component is a singleton, the terminal component a triangle. Converse interchanges them. On the output side the lowest three scores induce a triangle and the highest three induce a transitive triple. Converse swaps which of these two types appears in the low band. Thus neither side loses any words on passing to the converse quotient. Every source is nonstrong. Every output is strong because its retained path closes via the last-to-first arc. Every joining incidence is black since a reflection-fixed tiling has a self-converse source. This gives all \(p^d q^d\) simultaneous adjacencies.

**Exact multiplicities and zeros.** Take *any* collection of ordinary rows and admissible ordered-port columns of one order. Write \(M_{uv}\) for the number of distinct labelled-frame tiling masks in ordinary row \(u\) giving column \(v\). The actual paired-black multiplicity matrix between the two resulting word families is precisely \(M^{\otimes d}\). Indeed every frame on the ordinal source splits into the indicated block frames, and independent local masks give distinct global masks. For each displayed target the degree-band decoder recovers its ordered columns. Every possible complement of the chosen ordinary source has the triangle in its lowest band, which fixes the target orientation. Reflection pairs each incidence flag at the chosen ordinary source with one at its distinct converse. The other two flags of that line lie at the strong target. Thus each global source mask counts one paired line. The two cap masks are forced, as are masks of any extra singleton or any guard required to give a transitive column. The matrix law includes all zero entries.

For the five-site rectangle \(M\) is all ones, so even after arbitrary amplification every cross-edge is a single paired line. In the displayed six-column order, the three six-site rows are \((1,1,1,2,1,1)\), \((1,1,1,1,1,2)\), and \((1,1,1,1,2,1)\). Thus some of its amplified edges have \(2^d\) parallel paired lines while others have just one. This distinction is available even inside a complete simple bipartite support.

## Making the complete bipartite subgraph induced

**PROVED.** Let \(I\) be any interior interval block of a complementary output. A directed Hamilton path through that output visits \(I\) in at most **three** consecutive runs. Write \(L,H\) for the unions of blocks below and above \(I\). Across the cut from \(L\) toward \(I\cup H\) there is only one upward arc. Thus at most one run starts by arriving from \(L\). A path enters \(H\) from below at most once, so at most \(1+[\text{path starts in }H]\) runs start by arriving from \(H\). Add one if it starts inside \(I\). The two start indicators are mutually exclusive, giving the bound.

Just inside each three-vertex end block, place a seven-vertex source whose nonframe complement along its displayed path is transitive. This source is the nonframe complement of a transitive seven-vertex frame. Place all slack singletons and all variable blocks **between the two sevens**. In every complementary output either seven-block \(I\) is transitive. Its marked endpoints are its unique source and sink. The score formula moves their two extreme internal scores one unit inward. All seven scores consequently lie *strictly* inside the seven-position interval for \(I\).

Suppose two of the displayed outputs were adjacent, including possibly a loop. In an oriented representative of the first output, reverse just the arcs of a Hamilton path. This gives an isomorphic copy of the second output or its converse, since reversing just the path is the global converse of reversing all nonpath arcs. The path reversal changes scores only at its endpoints, by one. All seven original vertices stay inside their score interval. The candidate output in either orientation has precisely seven vertices there, inducing a transitive tournament, by the mirror positions of the two seven-blocks.

But at most three runs cover the seven vertices. One run contains three successive internal vertices \(x\to y\to z\). Transitivity gives \(x\to z\). Reversing the two consecutive path arcs leaves the chord \(x\to z\) in place and produces a directed triangle. This contradicts transitivity on that very same set of seven vertices. Distinct displayed sources also have no mutual lines or self-lines, since every complementary output of a displayed source is strong. Consequently the induced combined simple support consists of exactly the stated black biclique. The extra two blocks cost fourteen vertices.

## Hamilton-count multiplicity in one common neighborhood

For the unguarded six-site construction, fixing exactly \(j\) positions of height 33 gives \(\binom dj 2^{d-j}\) distinct merged source nodes of Hamilton count \(3\cdot33^j37^{d-j}\) at every \(N\ge6d+6\). Every one is incident to every one of the \(6^d\) displayed outputs. There are twice as many ordinary isomorphism classes from these nodes. At \(j=0\) even the \(14^d\) common outputs are available. At five sites the corresponding source heights are \(3\cdot 11^j13^{d-j}\). These are exact height families by ordinal path concatenation. Coverage of all admissible odd integers remains open.

Run \(\texttt{python3 -B growth.py}\) here. The program enumerates every marked incidence through order six from the ordinary atlas and constructs literal multi-block complements for every entry of the five-site and six-site triple certificates. It checks mark recovery, score bands and protected transitive cells with zero, one and three slack vertices. The run bound and all-order amplification use the proofs above.
