# Chan–Pak: strong-order intervals, a return-ring decoder, and unused chord choices

**Proved.** There are odd values with arbitrarily many consecutive strong orders. There are also odd values with arbitrarily many strong orders in steps of two **without any prescribed finite set of prime factors**. Explicit primes have two, three, four and five certified strong orders, including a 54-digit prime at orders 135, 137, 139, 141 and 143. There are also literal chord flips that preserve the count and the same named spanning ring, independently in as many packets as desired. The constructions vary the **size at one exact value**, rather than using nearby path counts or adding transitive vertices outside a strong component. The universal target assertion is not proved.

The [odd-cycle order-spectrum note](../chanpak_odd_cycle_order_spectrum_20261209.md) gives singleton padding and the prime/\(7p\) reduction. The [fixed-short fibres](../chanpak_short_fibre_interval_overlap_and_template_rigidity_20261209.md) vary counts at fixed order; the new theorem creates exact overlap at a number of orders growing without bound. The [three-slot reader](../chanpak_two_three_archive_20261115/verify_chan.py) and [permanent gap and delayed read](../chanpak_unit_gap_dyadic_gate_20261128/README.md) motivated keeping an unused coordinate. The [fixed-prefix seams](../chanpak_fixed_prefix_exact_gap_20261209/README.md) give residue placement near a target, which does not imply a fixed-height size lift. Primary sources: [Chan–Pak](https://arxiv.org/abs/2308.10214), [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3).

## 1. Keep exactly the slot counts that the ring reads

Let \(h=H(A)\) count the directed Hamiltonian paths in \(A\), and let
\[
 R_j(A)=\sum_{A=S_1\sqcup\cdots\sqcup S_j}\prod_{i=1}^j H(A[S_i]),\qquad Q=R_2,
\]
with \(H(\varnothing)=1\) and empty slots permitted. \(R_j\) is multiplicative under ordinal sums (all arcs point forward between blocks): each slot path concatenates componentwise, and each ordered partition is obtained independently in every block.

For the **return ring** \(\mathcal F_t(A)\), take \(A\to TT_t\to z\to A\), where \(TT_t\) is transitive, \(t\ge1\), \(z\) a singleton and \(A\ne\varnothing\). All hosts are strong irrespective of \(A\). The return vertex \(z\) plays the role of the common seam of an odd cycle. The cross arcs are pinned, and any Hamiltonian path in \(A\), followed by the order of \(TT_t\), gives a spanning cycle by closing through \(z\).

An odd cycle crossing the blocks must use \(z\) and one nonempty path in each of \(A\) and \(TT_t\). Their sizes have the same parity. At most one such cycle is allowed in an odd-cycle packing. Once its vertices are used the remaining \(TT_t\) is transitive, and the remaining contribution in \(A\) is \(H(A-S)\). The even-minus-odd split of \(\sum_{S}H(S)H(A-S)\) is zero for nonempty \(A\): expand both \(H\)'s by odd-cycle packings. Each covered odd ring can be assigned to either slot with opposite signs, and every uncovered vertex also has two opposite signs. Thus the even and odd **nonempty** contributions from \(A\) are \(Q/2-h\) and \(Q/2\). From \(TT_t\) they are \(2^{t-1}-1\) and \(2^{t-1}\). The weight 2 for the mixed cycle gives
\[
 \boxed{H(\mathcal F_t(A))=(3-2^t)h+(2^t-1)Q.} \tag{1}
\]
In particular \(\mathcal F_1\) reads \(h+Q\), and \(\mathcal F_2\) reads \(3Q-h\), not a product of the individual block counts. \(3Q-h\) is positive: \(Q\ge2h\).

Here is the full read when another layer is needed. Write \(a=(j+1)^t,\ b=(j-1)^t,\ c=j^t\); then
\[
 R_j(\mathcal F_t(A))=j[(a-c)R_{j+1}(A)+(b-c)R_{j-1}(A)+(3c-a-b)R_j(A)]. \tag{2}
\]
Indeed the unsigned sum over the chosen subset \(S\subseteq A\) weighted by \(H(S)R_j(A-S)\) is \(R_{j+1}\). For the signed sum with \((-1)^{|S|}\), each uncovered vertex and each odd cycle in the packing has net color weight \(j-1\) instead of \(j+1\), so it is \(R_{j-1}\). For the selected subset of \(TT_t\) the two weights are \((j+1)^t\) and \((j-1)^t\). Multiply the even-even and odd-odd **nonempty** terms, multiply by \(2j\) for the cycle weight and its color, and add the no-cross-ring term \(j^{t+1}R_j(A)\). This simplifies to (2). In particular a second \(\mathcal F_1\) reads \(-h+5Q+2R_3(A)\): freedom invisible in the first layer can be read by the second without altering the old arcs.

## 2. Two exact size switches, found in the small-core valuation lattice

For an outgoing-mask row, bit \(i\) means that the vertex beats vertex \(i\). The small atoms below all carry the ascending cyclic backbone in their displayed labeling. Their \(H,R_2,R_3\) are certified by subset-path DP and ordered slot convolution, not guessed from valuations.

| Atom | outgoing masks | \(H\) | \(R_2\) | \(R_3\) |
|---|---|---:|---:|---:|
| \(C\) | 2,4,1 | 3 | 12 | 33 |
| \(D\) | 6,12,8,1 | 5 | 32 | 117 |
| \(E\) | 14,20,24,18,1 | 15 | 108 | 477 |
| \(F\) | 30,52,56,50,32,1 | 27 | 288 | 1683 |
| \(J\) | 30,60,56,48,32,1 | 17 | 224 | 1449 |
| \(K\) | 50,124,121,113,96,64,1 | 25 | 548 | 4947 |
| \(L\) | 26,12,185,48,98,195,143,27 | 425 | 6272 | 47817 |
| \(M\) | 154,44,377,464,482,329,387,294,3 | 2125 | 35072 | 297063 |

Only \(H,R_2\) for \(C,D,E,F\) are needed for the first switch. The search step was to factor \(H\) and the odd part of \(R_2\), then seek signed dependencies of the combined valuation vectors with nonzero difference in \(n-v_2(R_2)\). Finally append transitive ballast to match the powers of 2 in \(R_2\). A transitive singleton multiplies \(R_2\) by 2, leaves \(H\) unchanged, and is **inside** the return ring when used as ballast.

**Unit-size switch.** Ordinal multisums
\[
 B_{25}=C^7+D,\qquad B_{24}=F^2+E+TT_7
\]
share \(h=5\cdot3^7=10\,935,\ Q=2^{19}3^7\). Subscripts are the orders, and \(+\) and exponents here denote ordinal composition and repetition, not numeric addition. For any \(m\ge1\), independently choose one of these two packets at each place, concatenate them, and apply \(\mathcal F_1\). The exact same value \(10\,935^m+(2^{19}3^7)^m\) occurs at **every order from \(24m+2\) through \(25m+2\)**, strongly. At each order with \(k\) large packets there are \(\binom mk\) distinct marked tournaments: delete the marked ring terminals and parse the ordered list of strong components, starting each packet by a component of size 3 or 6. These marked witnesses give at least \(\binom mk/[n(n-1)]\) unmarked isomorphism classes, with the obvious ceiling when desired. This is a positive completion count at more than one order for a fixed height.

**Coprime size switch.** The packets
\[
 A_{29}=M+L+TT_{12},\qquad A_{31}=K+J^2+D^3
\]
share
\[
 h=5^5\,17^2=903\,125,\qquad Q=2^{27}\,7^2\,137=901\,003\,608\,064,\qquad (h,Q)=1.
\]
Thus \(N_m=h^m+Q^m\) occurs at orders \(29m+2,29m+4,\ldots,31m+2\). The same \(\binom mk\) marked result follows by parsing the leading size 9 or 7. For any finite set of odd primes take \(m\) a multiple of the lcm of their \(p-1\). A prime dividing neither \(h\) nor \(Q\) sees \(N_m\equiv2\bmod p\); one dividing one factor sees \(N_m\equiv1\bmod p\). Thus the order intervals survive arbitrary prescribed finite-prime exclusions, without a conjecture about primes in the sequence.

This also produces actual prime witnesses. With one coprime packet, one additional interior singleton and \(t=2\), formula (1) reads \(6Q-h=5\,406\,020\,745\,259\), prime by trial division through its square root, at orders **33 and 35**. The ordinary spectrum then includes all orders \(\ge33\); the strong spectrum need not include intervening order 34. The two atoms sizes cannot be swapped by relabeling, but the count does not depend on which is chosen. Their \(R_3\)'s are \(7\,548\,939\,496\,809\,711\) and \(16\,635\,515\,624\,475\,111\), so a second \(\mathcal F_1\) deliberately makes this invisible choice visible, via (2). For \(m\) packets, the retained \(R_3\) is a product of the two values with exponents \(m-k,k\).

**More prime fibres.** Write \(s\) for additional transitive interior singletons, and let \(m\) count coprime packets. Our [replay](replay.cjs) supplies recursive primality certificates using complete factorizations of \(N-1\) and order witnesses; no probabilistic test is used for the claims. The first line instead uses trial division. Every order in each displayed list has an explicit strong witness.

| \(m,s,t\) | prime \(N=(3-2^t)h^m+(2^t-1)2^sQ^m\) | strong orders certified |
|---|---:|---|
| 1,1,2 | 5406020745259 | 33,35 |
| 2,0,2 | 2435422505232222742718663 | 61,63,65 |
| 3,5,1 | 23406127620002490659411008494052794733 | 94,96,98,100 |
| 4,12,6 | 170061739839360949871145091461842079656615424268940243 | 135,137,139,141,143 |

## 3. A truly unused chord that can be switched at every packet independently

The two strong order-eight atoms
\[
 U=(82,108,105,177,38,193,152,23),\qquad
 V=(82,108,73,177,38,197,152,23)
\]
differ only on the chord joining vertices 2 and 5. Both preserve the same ordered ascending Hamiltonian cycle. They are not merely relabelings: \(U\) has 11 induced transitive 4-vertex subtournaments, \(V\) has 10. Nevertheless they have the **same whole slot polynomial**
\[
 R_x=x^8+40x^6+296x^4+320x^2.
\]
Indeed for a tournament of order eight, the odd-cycle formula gives degree eight with leading coefficient 1 and only the remaining exponents 6,4,2; each odd cycle reduces degree by its length minus one. The DP verifies the matching values \(657,8832,62577\) at \(x=1,2,3\), which determine those three coefficients (divide by \(x^2\) and interpolate in \(x^2\)). So the chord remains invisible under **any** sequence of ordinal attachments and return-ring wrappers, by multiplicativity and (2).

In particular one can have both kinds of freedom in one construction: use \(m\) unit-size packets and \(b\) neutral chord packets, then one return. This gives exactly \(10935^m657^b+(2^{19}3^7)^m8832^b\) at *every* order in \([24m+8b+2,25m+8b+2]\). At each of those orders choose the size assignments once and use a Hamiltonian path in each block following the common ascending backbone. The \(b\) named chords are outside the resulting named spanning ring and can be flipped independently; all \(2^b\) completions are strong and have that count. In addition, the ordered strong components after removing the two marked terminals distinguish the \(U,V\) choices up to marked isomorphism. This separates genuinely unused chords from the arcs that control size or height, rather than assuming all unused comparisons are harmless.

## 4. What orders and unused arcs mean

* **Ordinary**: if \(q\) is realizable, the least order exists and every larger order is available by source or sink padding. There is no largest ordinary order. This padding is not counted in the strong intervals above.
* **Strong**: by Busch the minimum of \(H\) at order \(n\equiv0,1,2\pmod3\) is respectively \(3\cdot5^{(n-3)/3},5^{(n-1)/3},9\cdot5^{(n-5)/3}\) (for \(n\ge3\)). Hence a prescribed strong count has a finite order window. For the explicit prime above, this gives an upper order **55**. There is also a lower order **19**: the exact six-vertex maximum is 45 (verify all tournaments, or all strong ones by pinning a spanning cycle and check nonstrong products). Divide 18 ordered positions into three six-vertex groups; for each set partition there are at most \(45^3\) intra-group path choices, even before requiring the group junctions. The resulting bound \(18!/16^3=1\,563\,079\,518\,000\) also rules out all smaller orders by ordinary padding. So its current proved strong extremes lie within \([19,33]\) for the minimum and \([35,55]\) for the maximum, not claimed exact.
* **Actual rings and free arcs**: a fixed Hamiltonian cycle on \(n\) vertices uses \(n\) comparisons, leaving \(\binom n2-n\) chord choices, each physically a binary orientation. Cutting one arc yields a Hamiltonian path and does not require flipping an arc. If a **list** of paths is prescribed, take the union of their ordered comparisons. It extends to a tournament iff no comparison is required both ways; in that case it defines a cube on all remaining arcs. To realize exactly that list, exclude the cylinder corresponding to each additional path compatible with the forced comparisons. This models the literal “arrange \(q\) paths” instruction, but avoiding all extra cylinders is a separate condition. The return-ring construction instead guarantees exactly the **number**, by summing all odd-cycle packs with multiplicity \(2^{\#\text{rings}}\). This is why merely writing down many degree-two rings is not a completion proof.
* **A direct exact-target inverse to work on**: since \(Q\ge2h\), a witness for \(q\) via \(\mathcal F_t\) needs \(h\le q/(2^t+1)\) and \(Q=[q+(2^t-3)h]/(2^t-1)\). For \(t=1\) and odd interior order there is a real obstruction: \(Q\equiv(-1)^{|A|}h\bmod3\), from the two-slot polynomial \(\sum_{\mathcal P}2^{|\mathcal P|}j^{|A|-\sum_{\gamma\in\mathcal P}(|\gamma|-1)}\), whose exponents all have the same parity. Thus odd interior order gives \(3\mid h+Q\); the \(t=2\) reader instead gives \(-h\bmod3\). This repairs the parity-of-order trap without changing \(A\). To get a full Chan–Pak tail one still needs exact intersection of this affine target line with attainable profiles (or another wrapper), at least for every large prime and seven times a prime. Congruence surjectivity and many orders at the same realized value do not supply it.
