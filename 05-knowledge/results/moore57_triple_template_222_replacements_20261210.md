# The 44-slot reader boundary leaves a 222-replacement Moore floor

**Proved, with two exact finite certificates.** The marked eight-symbol Moore-57 triple template requires **at least 222 matching replacements**. Equality would force 56 touched branches, exactly one cost-four branch, and incident cost eight on all the others. This closes the ten-branch equality rail of the [220 bound](moore57_triple_template_220_replacements_20261210.md), rather than assuming that a 44-slot exterior reader still has rank one. The result does not decide Moore-57 existence.

Use the common reference, centered \(B\), reader \(W\), and costs \(M_j\) from the [200 proof](moore57_triple_template_200_replacements_20261210.md). An outside readout on the reader of a touched source \(j\) is the linear map \(u\mapsto\sum_iP_{oi}D_{ij}u\), where \(D_{ij}=P_{ij}-Q_{ij}\). Its image is in \(W_o\). No pair of distinct actual slots can have two common neighbors. Throughout §1–3 take ten touched branches and one proposed source of cost \(M=44\); there are 47 outside branches and the source has seven to nine receiving tables.

## 1. If all exterior maps have rank at most one

There is a nonzero exterior map, since a fixed generic spike cannot have a mate in all 47 branches when there are just 43 other occurrences. Its reader support is at least 30, with at least \(60-44=16\) singleton occurrences. On the kernel of their common input line the support drops to at most \(44-16=28\), so all outsiders read zero. A surviving nonzero spike there would need more mates than exist, exactly as in the earlier kernel argument. Therefore all raw moved rows are multiples of one fixed signed triple difference; normalize them to \(\pm1\). As before the tables are parallel swaps. Let \(a\) be the size of one side of the difference, \(m\) the largest table cost and \(U\) the sum of squared table costs.

The combined energy lower bound now works **even for exterior words of weight above 30**. At one branch, the squared norm of the sum of all normalized raw spikes is \(M\) plus twice the same-sign coincidences minus twice the opposite-sign coincidences. Summing and using at most \((M^2-U)/4\) opposing pairs across the whole exterior gives \(E\ge M(47-M/2)+U/2\). Likewise \(E\ge30(47-(M-m)/2)\) by tracking one positive spike in the largest table on rows reading zero. The upper bound remains \(15aU/8\). The [partition replay](../../04-computation/experiments/moore57_reader_44_two_channel_certificate_20261210.js) leaves only \(a=1\) and \(m=28\) or 30.

For \(a=1\) the largest table supplies a partial signed point-pair word. At any outside branch compare the reader output to the **full** transported signed point-pair word from this table. Their difference is an integer reader; in literal coordinates it consists of at most \(30-m\) missing entries of the full word and \(M-m\) raw spikes from smaller tables. Its \(\ell^1\) norm is at most \(M+30-2m<30\), so it vanishes by minimum support. A fixed spike of a smaller table must then hit a missing slot of the full word or another small-table spike at *every* outside branch, as in the 220 proof. It has at most \(30-m+M-m-2\) possible mates, fewer than 47. This excludes the rank-one case.

## 2. Classify what a collision-free rank-two map would expose

The replay extends the [reader-span enumeration](moore57_triple_template_220_replacements_20261210.md#1-the-reader-stays-rank-one-through-43-occupied-slots) to 12 forced zero triples. Maximum block sizes one can still be omitted, since with all eight weights distinct at most nine triples vanish. Among reader spaces supported on at most 44 slots it checks that dimension two is possible only on all 44, and that every two-dimensional space at that threshold has, up to a permutation of the eight letters, one of the coefficient forms
\[
\begin{array}{ll}
( a,a,a,a,-2a,-2a,b,-b),\\
( a,a,a,b,b,-a-b,-a-b,-a),\\
( 0,0,0,0,a,-a,b,-b).
\end{array}
\]
The certificate records the generic equality multiplicities of the weights and checks the displayed linear relations in the row space; these are equations for the whole subspace, not tests of sampled input values. The first two families' triple readings contain both \(a\) and \(3a\) (take three copies of \(a\); for \(a\), use either \(a,b,-b\) or \(a,a,-a\)). At a rank-two outside map all 44 occurrences must land at distinct positions. Every nonzero reader row at that branch is therefore a **single** source triple difference, whose coefficients on source point weights belong to \(\{0,\pm1\}\). Both a nonzero row and its triple cannot be such differences. This rules out the first two families.

For the third family, the two independent linear functionals \(a,b\) on the source correspond to centered signed point vectors \(\alpha,\beta\). The four forms \(a,b,a+b,a-b\) all occur as single raw rows. Thus \(\alpha,\beta\) have entries \(0,\pm1\), their supports are disjoint (otherwise one sum or difference has an entry of absolute value two), and their side sizes \(r_A,r_B\) satisfy \(r_A+r_B\le3\), since \(\alpha+\beta\) itself is a triple difference. Count the 44 collision-free raw rows using the coordinates \(a,b\) of this outside reader: each channel is nonzero on 30 rows and **both** channels are nonzero on 16, by selecting one letter from each of the disjoint output pairs and a third from the other four.

If we evaluate the raw inputs separately at \((a,b)=(1,0),(0,1)\), each sending table has \(n_A,n_B\) nonzero spikes in its two channels, with balanced signs per channel. On each channel the exterior energy is at least \(30(47-15)+\frac12\sum n_A^2\), or the same with \(B\), by the opposing-pair ledger at total raw mass 30. The two-channel sum is therefore at least
\[
                         1920+\tfrac12\sum(n_A^2+n_B^2). \tag{1}
\]

## 3. Two-channel transport energy stays below that requirement

A discrepancy at any sending table is a permutation of source triples within each fiber modulo \(\mathbb Z\alpha+\mathbb Z\beta\), since every individual move is a signed \(\alpha,\beta,\alpha+\beta\), or \(\alpha-\beta\). In each fiber, each coordinate is either fixed or can toggle between the full positive and full negative letter subsets of its signed vector. Consequently the fiber is one point, a two-point toggle, or a square of two independent toggles. A fiber with both toggles has \(\binom{8-2r_A-2r_B}{3-r_A-r_B}\) choices of the outside triple filler. Its four vertices have bits \((A_x,B_x)\).

For each table let \(\tau\) be its relative permutation, so the preserving comparison following \(\tau\) does not affect the reader norm. At destination \(\tau x\) the \(A\)-channel spike has value \(A_x-A_{\tau x}\). Its unnormalized centered point-coordinate sum is \(-n_A\alpha/2+e\beta\), where \(e=\sum_x A_x(B_{\tau x}-B_x)\); the \(B\)-channel sum is \(f\alpha-n_B\beta/2\), with \(f=\sum_xB_x(A_{\tau x}-A_x)\). This follows by summing the destination incidences within each fiber; the diagonal contribution is minus the number of increases in its bit. Only square fibers contribute to \(e,f\), each by at most one in absolute value. The reader Gram factor is 15 and the exterior norm bound is \(225/4\). Since the point vectors have disjoint supports, their squared norms are \(2r_A,2r_B\). Subtracting the quadratic term of (1) from our upper bound, we would require
\[
 \sum_{\rm tables}\left[
 \left(\tfrac{15r_A}8-\tfrac12\right)n_A^2+
 \left(\tfrac{15r_B}8-\tfrac12\right)n_B^2+
                 \tfrac{15}2(r_Be^2+r_Af^2)\right]\ge1920. \tag{2}
\]

* If \((r_A,r_B)=(1,2)\) after exchanging channels, there is one square per table and \(n_B\le8\), since at most eight source triples can use the full positive or full negative pair. There are 16 mixed moves altogether, and at most four per table. Thus for any table at least 12 mixed moves, and hence at least 12 \(A\)-moves, lie outside it, so \(n_A\le18\). The sums of squares are bounded by \(18^2+12^2=468\) and \(8\cdot30=240\). In (2) add the cross-term cap \(9(15/2)\cdot3\), giving at most \(1626<1920\).
* If \(r_A=r_B=1\), there are four squares, seven \(A\)-only toggles, and seven \(B\)-only toggles per table. For example an \(A\)-only toggle can contain both \(B\)-symbols (one filler choice) or neither (six choices of two fillers among four outside symbols). Enumerate the 24 permutations of each square and both choices for each toggle. For each triple of counts \((n_A,n_B,n_{AB})\), keep only the maximum of \(11(n_A^2+n_B^2)+60(e^2+f^2)\), eight times the one-table contribution in (2). The [exact recurrence](../../04-computation/experiments/moore57_reader_44_two_channel_certificate_20261210.js) adds these count triples and values over seven, eight or nine nonempty tables, keeping a maximum at each partial count. The required final state is \((30,30,16)\). Its three maxima after dividing by eight are **1716, 1628, 1474**, all below 1920. Allowing arbitrary fiber permutations and ignoring all constraints between different tables only enlarges this optimization.

This excludes a rank-two outside map. The reader certificate has excluded larger ranks on 44 slots. Hence a ten-branch source cannot have incident cost 44, and that rail needs at least \(10\cdot45/2=225\) replacements.

## 4. Finish the all-support count

The \(s=13\) rail at cost at most 221 would need some incident cost 34 after the [220 proof](moore57_triple_template_220_replacements_20261210.md). For \(M=34\) the rank-one machinery of that proof applies. The same three energy comparisons as in §1 leave only \(a=1\) and \(M+30-2m<30\) (one partition in the replay), so the full-word mate argument of §1 excludes 34. Cost 35 is odd and already ruled out by parallel swaps. Thus the 13-branch rail needs at least \(13\cdot36/2=234\).

For 54–56 touched sites **without** a cost-four branch, the probe-of-cost-nine argument of the 220 proof still excludes budget 222: its minimum source cost is at most 8, and at least 48 or 27 probes remain before omitting the at most five source-related sites (use base costs 8 at 54 and 6 otherwise). At most 10 probes can be served. A cost-four branch can only occur at 56 touched sites and forces every other branch to cost at least eight by the same proof. This gives 222 and the stated equality shape. All other rails already require more than 222 by the [cost table and signed support](moore57_triple_template_220_replacements_20261210.md#2-the-largest-surviving-table-must-agree-with-every-nonzero-readout).
