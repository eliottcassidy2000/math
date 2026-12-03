# Covariance, the folded score graph, and quadratic reciprocity

The two-view covariance of marked local probes is not just correlated with the metagraph. It supplies exact missing bits. There are two measurement models below: incident wedges for the finite full-class census, and comparisons to the fixed closing arc for an all-order literal reconstruction theorem. The latter may compare disjoint free edges. Distinguishing the models is essential.

## 1. What coherence gives for free

A line has a chart x and its free complement φx. Relative comparisons are unchanged by φ. Path reflection τ supplies a second view. For any list of comparisons, let u,v be the answer words in the two views, represented numerically. With the two views equally weighted,
\[
 \mu=\tfrac12(u+v),\qquad
 \operatorname{Cov}=\tfrac14(u-v)(u-v)^{\mathsf T}.
\]
Thus means and covariance recover the unordered whole words at all orders. This is rank one or zero, not a generic covariance estimation problem. A coordinate is active if its two bits differ. The nonzero pairwise covariances give relative signs of the active coordinates. For arbitrary binary view words with these means, a graph of measured pairs recovers the words iff its restriction to active coordinates is connected (except the trivial cases of zero or one active coordinate). Each connected component has an independent orientation, with one simultaneous reversal immaterial. In particular k active coordinates need only k−1 adaptive pair correlations, while a fixed design that works for every possible active subset of size two needs every pair.

For the earlier five-vertex masks 6 and 35, taking the two incident comparisons (02,03) and (03,13) gives words {00,11} and {01,10}. The two covariance readings are +1/4 and −1/4. They have identical marginal answers to every individually folded wedge. Coherence changes the information.

Using the existing exact test for potentially different folded class adjacencies, we ran a second exhaustive hitting-set calculation: give the decoder *all individual incident-wedge marginals*, then ask for the minimum number of fixed pair-covariances to repair the fold. This is not the preceding minimum of 2,3,7 coherent wedge **positions**.

| n | pairs still ambiguous after all individual wedge marginals | min extra pair-covariances |
|---:|---:|---:|
| 5 | 1 | 1 |
| 6 | 0 | 0 |
| 7 | 303 | 2 |

An order-seven optimum is the covariance between (05,06) and (05,15), plus the covariance between (02,24) and (05,35). A single covariance fails: the audit tests every pair of wedge positions up to reflection, identifying equal tests. It gives 67 distinct nonzero coverage patterns, none covering every ambiguity. This concerns folded adjacency with the class-labelled score port inventory available; it does not claim to identify individual tilings or extend this two-probe answer beyond order seven.

## 2. All-order theorem: scores turn the unknown phases into ordinary edge orientations

Let R reverse vertex positions, and let e* be the reflected tile of a free edge e=(i,j), i<j; thus e*=(Rj,Ri). The closing pair f=(0,n−1) is reflection-fixed. Normalize the whole line by its unique representative x with the closing sign +1; this removes φ. Equivalently use the complement-invariant comparisons x_e x_f. Keep all their two-view means.

For a reflected edge-pair {e,e*}, its mean is +1 or −1 when the normalized signs agree, fixing both. A zero mean leaves one unknown sign, with the opposite sign on the other tile. Draw one edge of a multigraph M for each such pair, between the vertex orbits [i] and [j] of the reflection; call the edge active. These vertex orbits are distinct (otherwise the free tile is fixed). Parallel edges are allowed. Orient this edge according to the sign at a designated member e, using the ordered endpoints [i],[j] for its + choice. Set L_i=e_i+e_Ri in the real vertex-coordinate space, including 2e_i for a fixed central vertex. If the sign at e is s, the active pair contributes
\[
 s\big((e_i-e_j)-(e_{Rj}-e_{Ri})\big)=s(L_i-L_j)
\]
to the full free score vector. All equal-sign pairs and fixed tiles contribute a known vector r_0 with Rr_0=−r_0.

Consequently the full scores of the two views are r_0±∑_v d_v L_v, where d is **ordinary outdegree minus indegree** in the oriented active multigraph. The L_v for distinct orbits are linearly independent. Thus knowing the two scores without an order fixes {d,−d}. Conversely every orientation of M with that divergence gives a chart with the given means and scores, by restoring its signs together with the already known signs. Reflection just reverses all active edges. This is an exact bijection of literal line-orbit fibres.

For nonzero d, pick its sign and then all remaining ambiguities are exactly the orientations at that fixed divergence. Two such orientations differ by directed circuit reversals, including directed 2-cycles on parallel edges. The proof is the Eulerian disagreement argument: at each vertex equal divergences force as many changed incoming as outgoing arcs, so cycles peel off. Conversely every such flip preserves d. The fibre is a singleton iff the current orientation is acyclic. At d=0 and b>0 active edges the orientation count is halved, since reflection is free there. The fibre is a singleton iff the non-isolated part of M is a single cycle, allowing a doubled edge. If there is more than one circuit, an Euler decomposition contains at least two cycles and reversing only one is neither identity nor global reversal. If there are no active edges the line is already unique.

**Cycle-rank query bound.** Let β=|E(M)|−|V(M)|+#components. Fix a spanning forest. After reading the orientations of the β chords, the forest signs follow by leaf elimination from d. For d≠0, use one nonzero score-view coordinate (after subtracting r_0 and reading in the L basis) as a reference to order the views; covariance of each chord sign with this coordinate reads the chord sign in that view. At most β pair-covariances suffice. For d=0, choose one chord as phase reference and use at most β−1 chord-to-chord correlations; treat the empty active graph separately. These bounds are sharp in general: in disjoint active triangles, cyclic choices are independent, so β−1 relative bits survive global reversal; adding a separate active bridge with prescribed signed divergence fixes a reference and leaves β bits. The path charts realize these examples at arbitrary size by using the crossing free tile-pair between two distinct reflection vertex pairs; such crossing pairs form a complete simple graph on the noncentral reflection pairs. Other phase choices can be set inactive.

## 3. Exact checks of this literal reconstruction model

| n | number of literal line-orbits | score-plus-mean fibres of size >1 | maximum fibre size |
|---:|---:|---:|---:|
| 5 | 20 | 0 | 1 |
| 6 | 272 | 12 | 3 |
| 7 | 8320 | 648 | 5 |
| 8 | 525312 | 91700 | 25 |

At six, masks 269 and 329 give a size-two ambiguity: after aligning the divergence, a doubled edge on quotient vertices 0,2 can reverse while a bridge on 0,1 keeps its direction. At seven, masks 6419 and 10297 give a zero-divergence example: a doubled edge on 0,2 and a triangle on 0,1,3; the relative orientation of the two circuits is the missing bit. At eight one maximum fibre has the active multigraph K4 doubled along 02,03,13, at divergence (1,0,0,−1); it has exactly 25 orientations at that divergence. The audit independently counts orientations of the active multigraph in each fibre through order seven and uses a packed exhaustive census at eight. These are literal score/mean fibres, not the number of possible class adjacency arrays in the smaller measurement model of Section 1.

## 4. A literal quadratic-reciprocity transfer, and its limit

Take distinct primes p_i≡3 mod 4, and declare i→j when (p_i/p_j)=+1. [Quadratic reciprocity](https://ocw.mit.edu/courses/18-781-theory-of-numbers-spring-2012/resources/mit18_781s12_lec9/) reverses the sign when exchanging i and j, giving precisely a tournament, not a symmetric graph. Conversely every labelled tournament has this representation: when adding prime p_j, prescribe its Legendre symbol modulo each earlier p_i (the negative of the desired forward sign), choose a nonzero residue of that type, impose p_j≡3 mod 4, and use CRT and Dirichlet's theorem on that coprime progression. Infinitely many choices exist at every step. This proves reciprocity with unconstrained primes is a faithful encoding but imposes no new combinatorial obstruction.

The five-vertex covariance witness itself has small prime certificates:
\[
 (3,11,19,59,191)\quad\text{and}\quad(3,11,83,179,223).
\]
They give masks 6 and 35 with the same forward path. The covariance sign of the two wedge positions above is the product of the signs on 02 and 13, since the repeated 03 sign cancels. On these named representatives, both crossing checks 03 and 12 are forward, so that product equals the rectangular Jacobi symbol
\[
 \left(\frac{p_0p_1}{p_2p_3}\right),
\]
which is +1 and −1 respectively. Exchanging the two sides of the rectangle preserves its sign by four applications of reciprocity. This is a literal four-prime distinction between two charts that individual wedge marginals cannot separate. An arithmetic proof that rules out some metagraph configurations would therefore need additional constraints on the primes or character values, not reciprocity alone.
