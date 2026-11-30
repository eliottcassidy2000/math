# A quantitative Petersen certificate and a gluing bound

This lane uses the nested superlevel sets of sorted weights from [Session 192, braid-fan coarea for tournament births](../session192_surprising_approaches_20261105/weighted_cuts/PROOF.md). The [square-sum chamber calculation](../session257_permutohedron_squares_20261111/chambers/PROOF.md) explains how many linear orders may project to one graph observable. Here the weight order selects a distribution of cuts, and the two indices of a pair of superlevel sets retain the quadratic interaction. The [Petersen current calculation](../petersen_kuratowski_flow_triangles_20261128/README.md) supplies the ten-site template. [The previous pentagon stability mechanism](../conjectures_io_pentagon_satellites_totient_support_20261130/SHARED_CLASSES.md) pays for off-template edges when its five typed classes are nearly balanced. The following estimates obtain a different budget from unbalanced Petersen weights.

## A bound with a quantitative gap

**PROVED via a finite integer certificate.** Take the Petersen graph \(P\) on the ten two-element subsets of five labels, joining disjoint pairs. Let \(w\) be a nonnegative probability vector on its vertices. Give each edge \(uv\) mass \(w_u w_v\), and let \(b(w)\) be the minimum total mass of uncut edges. Order the weights decreasingly, write \(A_i\) for the prefix of size \(i\), and put \(r_i=i(w_{(i)}-w_{(i+1)})\), where \(w_{(11)}=0\). Then
\[
 b(w)\le \frac1{25}-\frac1{250}
 \sum_{i:\,P[A_i]\text{ is not a pentagon}} r_i^2 .
\]
Here \(\sum_i r_i=1\) and \(w=\sum_i r_i \mathbf1_{A_i}/i\). Let \(\mathcal C\) consist of the uniform probability vectors on the induced pentagons. A consequence independent of the tie-breaking order is
\[
 b(w)\le\frac1{25}-\frac{\operatorname{dist}_1(w,\mathcal C)^2}{10000}.
\]
If \(A_5\) is a pentagon, the distance is at most \(2(1-r_5)\) and Cauchy–Schwarz applies to the remaining nine coefficients. Otherwise \(\sum r_i^2\ge 1/10\) and the distance is at most two. Equality in the original Erdős bound therefore requires exactly uniform support on one pentagon. Conversely a balanced pentagon attains the bound. For a finite subgraph of such a blow-up, equality further forces every cyclic class pair complete: a missing edge decreases the cost of the cut keeping that pair monochromatic.

To verify the certificate, write \(Q\) for the symmetric bilinear form whose diagonal equals the uncut mass of a fixed class cut. For each ordering we find a probability distribution on cuts for which every \(Q(\mathbf1_{A_i}/i,\mathbf1_{A_j}/j)\) averages at most \(1/25\), with the extra discount \(1/250\) on each diagonal entry in the stated sum. Expanding in the nonnegative \(r_i\) proves the first inequality. An integral cut costs at most its expectation. The index-two factor in the code comes from assigning half the undirected edge mass to each orientation.

Relabeling five ground elements acts freely on full orders. There are \(10!/120=30240\) representative orders. Exactly 17,056 admit a single cut obeying all the discounted coefficient inequalities. The other 13,184 are covered by the [204 stored cut mixtures](petersen_mixtures.json), each with at most nine terms and total integer mass at most 8500. [The verifier](petersen.py) checks all representatives using only integer operations. All its matrix entries in the final comparisons fit signed 32-bit integers; it uses 64 bits. A cut mask indicates which vertices, in lexicographic ground-pair order, lie on one side. An entry of a mixture is the mask followed by its positive integer weight. The complement symmetry permits vertex 9 on the fixed side. Replay with `python3 petersen.py` using NumPy.

This yields a check for a graph on \(N\) vertices with ten named classes, even when it has edges outside the template. If the number of those extra edges is at most
\[
 \frac{N^2}{250}\sum_{i:\,P[A_i]\text{ is not a pentagon}}r_i^2 ,
\]
the desired cut exists: absent intended edges can only help and every extra edge costs at most one. This version needs no density or triangle hypothesis after the partition and defect count are supplied.

**Scope.** The unquantified bound for exact Petersen-homomorphic graphs already follows by combining two older mechanisms. Select a uniformly random ground element and cut the independent set of pairs containing it from its complement. Each Petersen edge is uncut with probability \(1/5\), giving the bound for \(|E(G)|\le N^2/5\). The upper-density regime of [Balogh, Clemen and Lidický](https://arxiv.org/abs/2103.14179) covers the rest by blow-up. The quantitative gap, ordered cut distributions, and edge-defect budget are what the certificate establishes. The Petersen sparse-half result of [Norin and Yepremyan](https://arxiv.org/abs/1311.5818) concerns a different objective.

## Absorbing arbitrary weighted blocks at articulation vertices

**PROVED.** Consider a finite triangle-free template with nonnegative vertex weights of total \(W\) and its usual block decomposition, counting a bridge as a block. Assign every edge the product of its endpoint weights. If one of the heaviest blocks satisfies the weighted Erdős bound on its own vertices, then the entire template satisfies the bound. In particular, graphs certified by the weighted result are closed under gluing at articulation vertices, and a weighted Petersen block may serve as a certified heaviest block. Treat connected components separately, since the sum of their squared masses is at most \(W^2\).

In fact a triangle-free graph of total weight \(s\) with a specified independent set \(I\) has a cut that keeps all of \(I\) together and costs at most \(s^2/9\). Normalize \(s=1\); the zero case is immediate. Write \(e\) for the mass of edges incident to \(I\), \(r\) for the vertex mass outside \(I\), and \(m\) for the edge mass inside that remainder. Weighted Mantel gives \(m+e\le1/4\), and \(e\le r(1-r)\).

First, every triangle-free graph of mass \(r>0\) and edge mass \(m\) has an unrestricted cut of cost at most \(r^2/16\). Choose a vertex with probability proportional to its weight and cut its independent neighborhood against its complement. Writing \(d_u\) for weighted degree, the expected crossing mass is \(\sum_u w_u d_u^2/r\ge4m^2/r^2\). The quadratic \(m-4m^2/r^2\) is at most \(r^2/16\). Put the entire set \(I\) on whichever side of this cut adds less cost. For \(e\le1/8\) the result costs at most \(r^2/16+e/2\). When \(r\le7/8\) this is at most \(113/1024<1/9\). When \(r\ge7/8\) use \(e\le r(1-r)\): the resulting upper bound \(r/2-7r^2/16\) is decreasing there and its value at \(7/8\) is \(105/1024\).

If \(e>1/8\), put each remaining vertex independently on the side of \(I\) with probability \(p\). The expected cost is \((1-2p+2p^2)m+pe\). When \(e\ge2m\), take \(p=0\) to pay \(m\le1/12\). Otherwise \(p=(2m-e)/(4m)\) gives \((e+m)/2-e^2/(8m)\le7/64<1/9\), since \(m\le1/4-e<1/8\). Scaling proves the pinned bound.

Root the block tree at a heaviest certified block, of mass \(S\). In each other block, let \(s_i\) be the mass excluding its unique parent articulation. These masses and \(S\) partition all the vertex weight. The neighbors of that articulation in this block form an independent set. Use the pinned bound with their color opposite the articulation. This cuts every edge incident to the parent, and the remaining cost is at most \(s_i^2/9<3s_i^2/25\) for positive new mass. The cuts combine down the tree. Since \(s_i\le S\),
\[
 S^2+3\sum_i s_i^2\le S^2+2S\sum_i s_i+(\sum_i s_i)^2=W^2 .
\]
This proves the statement including arbitrary nonnegative weights. The analogous independently pinned estimate for an edge separator requires further control: in a pentagon containing the separator edge, force its endpoints to opposite colors and force all their other neighbors opposite to them. Within the other three classes of masses \(s/4,s/2,s/4\) along the remaining path, a cost of \(s^2/8\) can be forced. That exceeds the single-articulation constant.
