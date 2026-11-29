# What can be removed while preserving return walks?

**PROVED.** Observe only self-converse owners \(S\) and hide every converse-pair owner \(N\). Count walks that start in \(S\) and return to \(S\) for the first time at their last step. A fresh incidence may be chosen at each intermediate owner. Let \(B,K\) be the blue and paired-black matrices with loops doubled. Write \(A=B+2K\), \(V=K_{SN}\), and \(W=K_{NN}\). Then the literal first-return matrix by length is
\[
 F(z)=zA_{SS}+4z^2 V(I-2zW)^{-1}V^{\mathsf T}.
\]
Indeed every hidden visit has blue degree zero. A walk with \(j+1\) consecutive hidden visits contributes \(2^{j+2}VW^jV^{\mathsf T}\) at length \(j+2\). The matrix of all \(S\)-to-\(S\) walks, including length zero, is \((I-F(z))^{-1}\), by decomposing at successive returns. Thus deleting every hidden owner leaves every such literal walk count correct modulo four. Modulo eight, the only correction is a two-step transition \(4VV^{\mathsf T}\) inserted at each possible return. These integer weights count flags, as distinct from the probabilities used in [COLOR-ORDER.md](COLOR-ORDER.md).

At five the hidden mass-two node attaches just to the one-blue nine, while the mass-ten node attaches to the five mixed owners of masses 9, 11, 9, 13, 5. All five of these latter ports carry one paired-black line. The two hidden nodes are nonadjacent and loopless, so their two rank-one contributions give the entire correction over the integers at *every* length. At six an accessible hidden-to-hidden edge permits arbitrarily long excursions, by walking back and forth. The finite-memory rule for the nonstrong locus at every order uses a different set of hidden owners. [Nonstrong elimination](MODULES.md)

**FINITE-EXACT.** How many hidden scalar coordinates does any real, time-independent linear realization of the stripped sequence \(VW^jV^{\mathsf T}\), \(j\ge0\), need? Exactly 1, 2, 22, 184 at orders 4, 5, 6, 7. At these orders the answer is the entire number of hidden owners. This is about uniform linear realizations for every entry and time, allowing signed weights. For one fixed observer or one numerical evaluation of the generating function fewer coordinates can suffice.

To see the lower bound, stack \(V,VW,VW^2\) vertically into \(L\). The block matrix with blocks \(VW^{i+j}V^{\mathsf T}\) for \(0\le i,j\le2\) equals \(LL^{\mathsf T}\). A realization \(CR^jD\) of dimension \(r\) factors the same matrix through \(r\) columns, so \(r\ge\operatorname{rank}L\). The modular elimination in the table certifies full column rank of \(L\) over the reals. The original matrices give the matching upper bound. In particular the lower bound already follows from excursions of lengths at most six. Full rank also ensures accessibility of both ends of at least one internal hidden edge at six and seven, since an entire inaccessible component would contribute zero columns.

| Order | Observed owners | Hidden owners | Ranks modulo 65,521 after successive block rows, stopping at full rank |
|---:|---:|---:|---|
| 4 | 2 | 1 | 1 |
| 5 | 8 | 2 | 2 |
| 6 | 12 | 22 | 10, 20, 22 |
| 7 | 88 | 184 | 83, 166, 184 |

The four-vertex center of mass five also admits a direct one-state observation. It has one literal blue loop, a blue edge to the transitive owner of mass one, and two reflected black lines to the converse-pair owner of mass two. Under the open-to-closed orientation both leaves point into the center. Its sole outgoing flag is the blue loop, so the directed observation of its future consists of one state. When one samples unoriented incidences, both leaves return immediately to the center. If each new incidence is chosen uniformly, the center's first-return probability series is
\[
 \frac{2z+3z^2}{5}.
\]
Marking each blue step by \(b\) and each literal black step by \(k\) gives \((2bz+(b^2+2k^2)z^2)/5\). Thus a single observed state retains the complete return law, even though the two leaves differ in color, mass and underlying tournament class. The center itself is a four-site tournament with five Hamiltonian paths.

Run `python3 -B returns.py` in this directory. The input convention and source ledger are given in [the paired-black atlas](../merged_metagraph_black_quotient_bridges_20261020/README.md).
