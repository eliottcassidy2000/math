# Square-sum 25/32 and the Fano cut graph: a spanning embedding after one edit

November 30, 2026. This follows the [32-site cut certificate](../erdos23_binary_cut_fano_certificates_20261130/README.md), the [square-sum parity atlas](../square_sum_fano_moore_trades_20261129/README.md), and the [September 24-to-25 endpoint proof](../decoder_prime_square_20260925.md).

**Results.** The 32-site Fano graph can be built using actual square-sum circuit signatures, respecting the rank jumps at 25 and 29. Independently, deleting **any** edge of the first and only triangle of the ordinary 32-site square-sum graph gives a **spanning subgraph** of that same Fano graph under an explicit bijection. Each repaired graph also maps to a pentagon. The sharp product-weight worst case is \(W^2/25\) for \(Q_{25}\), \(Q_{29}\), and all three repairs of \(Q_{32}\), but \(W^2/9\) for unrepaired \(Q_{32}\). These are partial results related to [Erdős 23](https://conjectures.io/problems/erdos23-erdos-23), not a proof of the conjecture.

## 1. From the forced vertex-25 port to a 32-state graph

Let \(Q_n\) be the ordinary square-sum graph on \([1,n]\), and \(W_n\) the span over \(\mathbb F_2\) of its closed-walk signatures in the six root colors \(2,\ldots,7\). A signature records each color modulo two. Odd roots cross the odd/even cut, so \(W_n\) is contained in the five-dimensional space \(z_3+z_5+z_7=0\). Regard root \(k\) as bit \(k-2\). Inherited and replayed ranks are
\[
 W_{20}=W_{24}=U=\langle 11,17,30\rangle,\qquad
 W_{25}=W_{28}=U+\langle b\rangle,\qquad
 W_{29}=W_{32}=U+\langle b,c\rangle.
\]
These are *bit masks* \(11,17,30\), not vertex numbers. Fix
\[
 b=34=\operatorname{sig}(11,5,4,12,24,25,11),\qquad
 c=44=\operatorname{sig}(7,9,16,20,29,7).
\]
Thus \(b\) has root bits \(3,7\); \(c\) has \(4,5,7\).

At birth, vertex 25 has exactly two contacts, to 11 and 24. Every simple circuit through it traverses the same \(11,25,24\) port that the September proof found obligatory in every Hamiltonian path on \(Q_{25}\). Their pairwise differences have signature in \(W_{24}\). Since one such circuit gives \(b\notin W_{24}\), a simple circuit has the new signature bit **if and only if** it visits 25 at order 25. At order 29, the same argument for the two contacts of 29 (to 7 and 20) gives the next signature bit. These equivalences are at the stated birth orders; they need not hold after more sites arrive. Full 32-state rank is already attained at 29. In contrast, the [first spanning square-sum cycle](../square_sum_fano_moore_trades_20261129/README.md) is at 32 and has zero signature.

Form this Cayley graph **on the signature states \(W_{32}\)**:
\[
 S=\{\,b+u: u\in U\setminus0\,\}\ \cup\ \{c,\ c+b\}.
\]
All nine generators have single simple-circuit witnesses: the seven \(b+u\) through the actual port at 25, and \(c,c+b\) through the port at 29. The verifier checks the nine explicit cycles. Via the inherited bijection with the 32 orientation rules on 11 labels, these are simultaneous flips of whole arc orbits, not single-arc reversals.

This graph is exactly the previous Fano example. In coordinates \((u,i,j)\) where \(i,j\) are bits of \(b,c\), the seven internal directions are \((u,1,0)\) for \(u\ne0\), and the two joining directions are \((0,0,1),(0,1,1)\). Each of the two 16-state cosets is therefore \(K_{8,8}\) minus the matching at equal \(u\). The two further directions join the cosets. For a Fano line \(\{u,v,u+v\}\), its three internal directions sum to \(b\), just as the two joining directions do. These give the seven five-direction pentagon supports. A five-term zero sum must use both joining directions, since five internal directions have an odd \(b\) bit and only one joining direction has odd \(c\) bit. A three-term zero sum is impossible by the same reasoning (the putative internal direction completing the two joins would be \(b\), which was excluded). The old fractional proof is now a construction on square-sum states: two singleton correction packets and seven Fano lines of weight \(1/3\), hence total \(13/3\) and optimal worst-direction failure \(3/13\).

## 2. An actual embedding, not the identification of sites with circuits

The sole triangle of \(Q_{32}\) is \(6,19,30\) with square sums \(25,36,49\). Indeed a triangle needs three distinct square sums; its vertex labels are the three half-sums \( (s_i+s_j-s_k)/2\). Checking the possible sums up to 63 gives exactly that triple, which is born at order 30.

The table in the verifier gives one bijection from the actual sites \([1,32]\) to the Fano vertices for each choice of a deleted triangle edge. It checks all 45 remaining edges. It also checks a \(C_5\)-coloring for each repair. The bijection is **not** the six-color signature map of a forest path: those raw rail colors even force a singleton relation at order 25. The bijection is allowed to relabel individual contacts separately, and does not preserve nonedges. The unedited graph cannot embed in, or even map to, this triangle-free Fano graph; one deletion is necessary and sufficient. Restricting an embedding that deletes a vertex-30 edge gives embeddings of both \(Q_{25}\) and \(Q_{29}\).

## 3. What the \(1/25\) sees and what it misses

For product vertex weights \(w_i\) of total \(W\), let the cut loss be the sum of \(w_iw_j\) over uncut edges. A graph mapping to \(C_5\) has a cut that loses at most \(\min_k a_ka_{k+1}\le(W/5)^2\), where \(a_k\) are the five class masses: cut all but one pair and use AM–GM. Concentrating all weight equally on the actual pentagon \(1,3,6,10,15\) gives equality. This proves the exact worst-case coefficient \(1/25\) for \(Q_{25},Q_{29}\) and the three repairs at 32, on all vertex weights and hence on blow-ups. The full Fano graph has the same sharp coefficient, by its [fractional cut bank plus the high-density theorem](../erdos23_binary_cut_fano_certificates_20261130/README.md) and any five-direction pentagon.

For the unrepaired \(Q_{32}\), triangle weights give coefficient \(1/9\); the replayed 3-coloring gives the matching upper bound by the same least-product argument with three masses. With specific weights we also have the bound
\[
 \beta(Q_{32},w)\le (W/5)^2+\min(w_6w_{19},w_6w_{30},w_{19}w_{30}).
\]
Delete the cheapest triangle edge, use the repaired bound, then put it back. The unit-weight comparison is different:

| Graph | Edges | Minimum lost | Distinct minimum sets of lost edges |
|---|---:|---:|---:|
| \(Q_{25}\) | 32 | 2 | 5 |
| \(Q_{29}\) | 40 | 3 | 4 |
| \(Q_{32}\) | 46 | 5 | 28 |
| \(Q_{32}-(6,19)\) | 45 | 5 | 74 |
| \(Q_{32}-(6,30)\) or \(Q_{32}-(19,30)\) | 45 | 4 | 14 each |
| Fano graph | 144 | 16 | not counted here |

For the square-sum rows a spanning forest gives the fundamental circuit incidence matrix \(H\). A proposed set of lost edges has indicator \(x\), and is exact for some cut iff \(Hx=H{\bf1}\). The replay checks the minimum and census in this affine binary space. In particular deleting the **old** triangle edge \(6,19\) repairs the worst-case coefficient and allows a spanning Fano embedding, but does not improve the unit-weight deletion number at all. The other two edges do improve it. This is why counting triangles, or just counting unweighted lost edges, is not enough to infer what happens under blow-up.

## 4. What \(\{2,3,11\}\) actually marks

The [odd-square bracket theorem](../procgen_numerology_20260923_odd_square_brackets.md) says the only primes lying in the same odd-square interval as their doubles are \(2,3,11\). The witnesses are \(2,4\) and \(3,6\) below 9, and \(11,22\) between 9 and 25. From a lower odd square at least 25, doubling already exceeds the next odd square. Only \(3,6\) among these three pairs is a square-sum edge: for a prime \(p\), \(p+2p=3p\) is square iff \(p=3\). It is an actual edge of the first pentagon and 6 is also a site of the first triangle. The bracket arithmetic itself does not predict a graph cut.

The three prime-named sites have a concrete deletion test. Read the signature span after deleting a marked graph vertex, without relabeling surviving sites:

| Order | No deletion | Delete 2 | Delete 3 | Delete 11 | Delete all three |
|---|---:|---:|---:|---:|---:|
| 20 | 3 | 2 | 2 | 2 | 1 |
| 25 | 4 | 4 | 3 | 3 | 1 |
| 29 | 5 | 5 | 4 | 5 | 3 |
| 32 | 5 | 5 | 4 | 5 | 4 |

At 20 the sites 2 and 11 control the **same** two-dimensional subspace \(\langle11,17\rangle\), while deleting 3 leaves the different plane \(\langle4,26\rangle\). Their intersection is the line \(\langle26\rangle\) as a vector subspace (one nonzero Fano point). At 25, deleting the port site 11 drops exactly to \(U=W_{20}\): it destroys the new gate but retains the old span through alternative routes. By 29 that gate has been bypassed; deleting 11 no longer costs a dimension. Site 3 is different because \(1,3\) is the only edge of square sum 4 at **every** order; deleting 3 makes that root bit permanently unavailable. From order 29 through 32 the surviving subspace after deleting 3 is exactly the one given by zero on that bit. Thus the split of this triple is about interchangeable early sites, rerouting a later port, and an irreplaceable first rail. No causal claim runs from the prime bracket classification to the cut coefficients.

Run node verify.js for all statements involving finite graph data. The useful next question is whether a small number of individual contact edits repairs a failed palette in dense triangle-free inputs, as here, without relying on the exceptional low order.
