# Which way do two colors point?

**PROVED for the specified walk at all sizes. FINITE-EXACT counts through eight.** A complement line has the same multiplicity viewed from either end. There are two natural ways a direction nevertheless arises. One compares the chance of reaching the other owner in a single step. The other compares the two possible orders of a blue and a black step. They answer different questions about the 11–13 pair.

At an owner \(u\) choose one of its \(M_u\) tilings uniformly and follow its complement. Repeat with a fresh uniform choice each time. Let \(B,K\) be the blue and paired-black adjacency matrices with each loop doubled. Physical incidence is \(A=B+2K\), and \(M=A\mathbf1\). A single step toward \(v\) has probability \(A_{uv}/M_u\). On an edge the larger of the two directed probabilities always goes from smaller to larger mass. Equal masses tie. At size five the probabilities across the 11–13 edge are respectively \(2/11\) and \(2/13\). This one-step comparison cannot generate a directed cycle.

## A comparison with genuine cyclic preferences

Start the walk from the stationary mass distribution \(M_u/\sum M\). Compare the chance it goes from \(u\) to \(v\) on a blue step followed by a black step with the chance of the same ordered colors from \(v\) to \(u\). Up to the same positive factor \(2/\sum M\) for every pair, the margin is the skew matrix
\[
 J=B D^{-1}K-K D^{-1}B,\qquad D=\operatorname{diag}(M).
\]
Give \(u\to v\) when \(J_{uv}>0\), and leave ties unoriented. This is also the comparison of blue-then-black with black-then-blue in the same direction, by reversibility. These arrows measure resampled walks of length two. Repeatedly complementing one fixed tiling only gives a two-step return.

A middle owner compares the blue fractions of its two ports. With \(b_{uw}=B_{uw}/A_{uw}\) on an occupied edge, expansion gives
\[
 2J_{uv}=\sum_{w:A_{uw}A_{wv}>0}\frac{A_{uw}A_{wv}}{M_w}(b_{uw}-b_{vw}).
\]
Its individual comparisons come from a linear ranking with ties. Their sum can give a cycle. A pure-blue owner never has a negative outgoing margin, and a converse-pair owner never has a positive one. Every directed cycle therefore consists of mixed self-converse owners. The net outgoing margin also has a simple local prediction. For the total blue fraction \(f_u=\sum_w B_{uw}/M_u\), one has \(2J\mathbf1=(D-A)f\), by summing the displayed port formula.

## The hidden third partner at size five

Let \(a\) be the nine-tiling owner with one blue tiling, \(b\) the other nine-tiling owner, and denote the 11- and 13-tiling owners by their masses. The only directed triangle is
\[
 a\longrightarrow 11\longrightarrow 13\longrightarrow a .
\]
Its margins in this order are \(7/99,1/9,2/99\). In particular 11 and 13 have just one contributing middle owner for their comparison, namely \(a\), which sees a blue port to 11 and a black port to 13. For the first and third sides the competing middle owners are 11 and \(b\). More generally replace \(M_w^{-1}\) by \(M_w^{-s}\). The three margins become
\[
 2/11^s-1/9^s,\qquad 1/9^s,\qquad 1/9^s-1/11^s .
\]
The cyclic orientation holds exactly for \(0<s<\log2/\log(11/9)\). Equal weighting of every two-edge walk ties the third side. Resampling once at the common owner resolves it. All three pairs have a direct line as well as this independent two-step comparison.

## How the comparison changes at six and beyond

In the table, “direct” means that every side of the directed triangle also has a physical blue or black line. The tie rule is strict. Each unordered triple is counted once.

| Order | Equal-weight two-edge walks | Of these direct | Uniform owner resampling | Of these direct |
|---:|---:|---:|---:|---:|
| 3 | 0 | 0 | 0 | 0 |
| 4 | 0 | 0 | 0 | 0 |
| 5 | 0 | 0 | 1 | 1 |
| 6 | 0 | 0 | 0 | 0 |
| 7 | 1,698 | 58 | 2,945 | 97 |
| 8 | 10,562 | 169 | 18,532 | 383 |

At six there are exactly two directed four-cycles and one directed five-cycle in the two-step comparison. One four-cycle has masses \(17\to29_a\to29_b\to33\to17\), in October atlas IDs \((1,23,24,10)\). The 29-to-29 arrow distinguishes the shared edge of the [two internally symmetric triangles](TRIADS.md) even though its one-step probabilities tie. The four positive margins are \(1/33,1/37,8/1073,41/493\).

An extra black step does give a three-way cyclic comparison at six. Use the stationary forward weight of the color word blue–black–black, subtract its transpose, and ignore the common probability factor. There are 11 directed triangles. One has masses \(17\to41\to33\to17\) (IDs 1,11,10). None has all three sides directly adjacent. The word blue–blue–black has no directed triangle here. For either word, a pure-blue owner can only send and an owner without blue can only receive a strict arrow, since the word starts in blue and ends in black. Palindromic words always tie by reversibility. Thus three is the least word length attaining a directed triangle at order six.

The code reads the complete earlier edge ledgers and uses exact rational arithmetic. Run `python3 -B color_order.py` in this directory. The source tables are the [small atlas](../merged_metagraph_black_quotient_bridges_20261020/README.md) and the [order-eight ledger](../session67_metagraph_enumeration_information_20261026/session67-root/output).
