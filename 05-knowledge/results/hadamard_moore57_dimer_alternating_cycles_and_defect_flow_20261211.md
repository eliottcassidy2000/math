# An isolated Moore defect dimer forces alternating cycles and a signed defect flow

December 11, 2026. In the conditional Gewirtz switch model, [the isolated-dimer trace constraint](moore57_gewirtz_isolated_defect_component_trace_surplus_20261211.md) can be localized before assembling a full primary. An isolated low unit dimer forces \(C_{10}\) or \(C_4\sqcup C_6\) on its symmetric-difference neighborhood; an isolated weight-two dimer forces \(C_4\). Each support vertex must also spend at least the dimer's weight in defect across its two signs. These are ledger pruning rules, not an exclusion of the conditional five- or six-high profile.

Use the prior notation \(B\) for simple adjacency, \(Z\) for the nonnegative defect, and \((B+I)^2=9I+2J+3Z\). All three edges of a \(B\)-triangle must have positive \(Z\)-defect. Let \(u,v\) be isolated low vertices in a weight-\(\omega\) \(Z\)-dimer. They cannot be adjacent in \(B\): a common neighbor of an adjacent pair would give a triangle violating the defect support rule, but positive \(Z_{uv}\) requires \(3\omega\) common neighbors if adjacent. Both have \(B\)-degree ten; as a nonedge they have \(2+3\omega\) common neighbors. With \(b=e_u-e_v\), put \(w=Bb\), let \(P,N\) be the positive and negative supports, and write \(s=|P|=|N|=8-3\omega\).

Since \(Jb=0,\ Zb=-\omega b\), the adjacency identity gives
\[
            (B+2I)w=(8-3\omega)b=s b.
\]
Moreover \(1^Tw=0\), and \((B+I)^2 w=(9-3\omega)w\) because \(B\) commutes with its own square polynomial. Hence
\[
                              Zw=-\omega w .
\]
These are equalities on the original labeled rows, not just eigenvalue counts. In \(B\), neither sign class contains an edge: two positive vertices have common neighbor \(u\), whose \(Z\)-rows toward them are zero, and the negative case is identical. Consequently the first identity forces every support vertex to see **exactly two** of the opposite sign, and every neutral vertex other than \(u,v\) to see equally many of each sign. Thus the entire \(B\)-graph on \(P\sqcup N\) is bipartite 2-regular. Since \(s=5\) or \(2\) for the surviving weights, its only cycle partitions are as asserted. Weights \(\omega\ge3\) are already impossible by the neighborhood count.

The second identity forces the cross-defect weight at each support vertex to be precisely \(\omega\) plus its same-sign defect weight, including any diagonal. At every neutral vertex it forces equality of the two sign-defect totals. If all support vertices are low, the diagonal is zero, and summing gives
\[
 Z(P,P)=Z(N,N),\qquad
 Z(P,N)=\omega s+2Z(P,P),
\]
where the first two quantities count unordered pairs once. In particular a weight-one dimer needs at least five units of cross defect across its neighborhood even in the single \(C_{10}\) case.

## A four-cycle spends at least five distinct defect contacts

Suppose a local alternating \(C_4\) has two positive and two negative vertices. The positive pair already has \(u\) and both negative vertices as three common neighbors. Being a nonedge it must have at least five common neighbors and positive defect. No other signed vertex can supply an additional common neighbor because the two positive vertices use their entire opposite-sign degree inside this four-cycle. Nor can a common neighbor of \(u,v\) contribute: an edge from that common neighbor to a positive support vertex would form a forbidden triangle with \(u\). Thus at least two further neutral vertices see both positives.

For a weight-two dimer the support **is** the four-cycle, so balance forces both neutrals to see both negatives as well. Each neutral then forms triangles with the four cross edges of the cycle. It follows that all six pairs inside the four vertices are positive defect pairs (the same-sign pairs by common-neighbor counts), and each of the four vertices also has both neutral vertices as positive defect neighbors. Thus each support vertex has at least **five distinct positive off-diagonal defect contacts**. In a ledger where every candidate support vertex has defect row budget at most four, an isolated weight-two dimer is impossible. For a unit dimer with one additional six-cycle, the neutral balance alone does not force the two negative neighbors to be in the four-cycle, so this last stronger assertion is deliberately restricted to the weight-two case.

The pair of equations is a short completion test: the signed adjacency rows form an alternating cycle partition, and the defect rows must carry a compatible signed flow. Both tests are independent of the rational primary Gram and trace cuts.
