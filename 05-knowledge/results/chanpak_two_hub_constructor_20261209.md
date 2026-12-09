# Chan–Pak through two hubs: a construction bank, orders, and free comparisons

This develops a different interface from the [one-apex weighted cut](pointed_fate_tables_and_directional_tournament_probes_20261209.md), [shared-root transfer](chanpak_overlap_transfer_two_switch_20261209.md), [short-fiber capacity](chanpak_vitali_short_fiber_capacity_20261209.md), and [odd-cycle order spectrum](chanpak_odd_cycle_order_spectrum_20261209.md). The [Chan–Pak conjecture](https://arxiv.org/abs/2308.10214) is an exact-positive-integer claim, not an assertion about residues. This session constructs a longer contiguous bank, an all-moduli theorem, and an exact free-edge criterion. It does not yet give eventual exact coverage. The [replay](../../04-computation/chanpak_two_hub_constructor_replay_20261209.js) returns a literal tournament when queried for a covered count.

## 1. What a copy of an odd ring buys, and what the unused arcs can cost

The [Grinberg–Stanley identity](https://arxiv.org/abs/2307.05569) gives \(H(T)=\sum_P2^{|P|}\) over vertex-disjoint collections of directed odd cycles. A ring is a degree-two Moore cycle (as an undirected cycle, it attains its diameter bound); its chords in a tournament are not part of that degree-two picture. Several distinctions matter:

* A directed **Hamiltonian** cycle on \(s\) sites yields \(s\) Hamiltonian paths by deleting an arc from the traversal; no tournament arc is reversed. The opened path determines the closing comparison, so distinct spanning cycles yield disjoint sets of these paths. Exactly \(H(T)=s\,c_{\rm Ham}(T)+N_{\rm nc}(T)\), with \(N_{\rm nc}\) counting paths whose final vertex cannot close to their first. This includes even spanning cycles. If one demands \(q\) edge-disjoint Hamiltonian cycles, their union consumes \(qs\) arcs so \(q\le\lfloor(s-1)/2\rfloor\), and there will already be at least \(qs\) paths, not \(q\).
* Odd rings of smaller lengths enter the packing identity instead. On \(k\) independent rings, **even before any additional cycles**, the empty and nonempty choices give \(3^k\); on rings all sharing one hub they give \(1+2k\) before extra chord cycles. Thus sharing vertices is the right way to aim for additive control, but the path-selection policy is global.
* If an actual arc is flipped, paths not using that comparison as adjacent sites survive. The signed change is gained minus lost paths using the comparison. An unchanged total is **not** a declaration that the arc was unused.

For fixed \(q\) that occurs, unrestricted order has **no maximum**: add arbitrarily many source vertices in transitive order. The minimum order is strong-core order after shedding singleton components. Strong order is bounded by Busch's exact floor, \(h_{\min}(s)=3\cdot5^{(s-3)/3}\), \(5^{(s-1)/3}\), \(9\cdot5^{(s-5)/3}\) for \(s=0,1,2\bmod3\), respectively (for \(s\ge3\)); in particular \(s\le1+3\log_5 q\). The whole nonsingleton core has at most \(3\log_3 q\) vertices by strong-component multiplication. A general lower bound on any realizing order is the least \(s\) with \(s!/2^{\lfloor s/2\rfloor}\ge q\): group consecutive entries of a permutation into unordered pairs; only one orientation per pair could belong to a directed path.

Through \(q=43\), here are exact strong order spectra obtained by the replay for the requested tail start. Camion's theorem lets us normalize every strong witness to have the named spanning cycle, then enumerate precisely the unused chords. Order eight and higher are excluded below 45 by Busch.

| \(q\) | Strong orders |
|---|---|
| 23 | 6 |
| 25, 27, 29, 31, 33, 37, 41, 43 | 6 and 7 |
| 35, 39 | 7 |

For these counts every witness has a single nonsingleton component except possibly at \(25,27,33,39\); for these exceptions only the stated **strong** spectra are being asserted. The actual ordinary minimum for these four is found by taking the smaller of the strong minimum and the sum of minimal factor orders. For \(25\) the factor split \(5\cdot5\) costs 8; \(27\) as \(3\cdot9\) costs at least 8, and \(3^3\) costs 9; \(33\) as \(3\cdot11\) costs at least 8; \(39\) as \(3\cdot13\) costs at least 8. Thus the ordinary minima in this table are its smallest listed orders. Sources: [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf#page=4) and the companion [order ledger](chanpak_odd_cycle_order_spectrum_20261209.md).

## 2. Two hubs produce a small exact machine instead of independent abstract rings

Let \(c_1,\ldots,c_L\) be a transitive spine and add hubs \(A\to B\). Each \(c_i\) receives a letter \(0,1,2,3\) with its low/high bit indicating \(A\to c_i\), \(B\to c_i\). All \(2L\) bits can be chosen independently. Exhausting them is not exhausting all tournaments, but the output is an ordinary tournament each time.

For hub order \(A,B\), a Hamiltonian path assigns each spine vertex to exactly one of three increasing segments: before \(A\), between \(A,B\), after \(B\). All checks are at the first and last members of these segments. Read the letters in the spine order; keep \((x,y,z)\), with \(x\) 0 if the first segment is empty or its last member beats \(A\), 1 otherwise; \(y\) 0 for empty, 1 if its last member beats \(B\), 2 otherwise; \(z\) 0 or 1 for empty/occupied final segment. If the letter has bits \((a,b)\), use the moves
\[
 (x,y,z)\to (a,y,z),\quad
 (x,y,z)\to (x,\,1+b,\,z)\ \text{if } y>0\text{ or }a=1,\quad
 (x,y,z)\to (x,y,1)\ \text{if }z=1\text{ or }b=1.
\]
Accept \(x=0\), \(y\in\{0,1\}\). For hub order \(B,A\) interchange the bits and require \(y=1\) since the empty middle needs the absent arc \(B\to A\). Start each state array with mass one at \((0,0,0)\) and add the two answers. This is a bijective counting proof and an \(O(L)\)-arithmetic evaluator for each contact word. For example the guards \(c_1=3,c_L=0\) guarantee strong connectivity; the enumeration uses all words and checks reachability rather than discarding other strong arrangements.

The reachable and observable rational spans of the 24-state machine both have dimension 20; their pairing has rank **17**. This is the exact minimum dimension of *linear* prefix/suffix representations of this count: every such representation factors the Hankel matrix \(H(uv)\), and quotienting the reachable span by the kernel of all suffix probes gives equality. The replay uses exact fraction-free elimination. Thus an evolving path total alone is not a composable state, and a raw Cartesian product of all perspectives is unnecessary. For example, words \(301013\) and \(130013\) have identical outputs \(51\) and identical outputs \(379,153,305,51\) under each one-letter continuation; suffix \(00\) separates them as \(1543,1581\). These aliases only concern the count interface and need not themselves be strong.

Three is an exact bulk scale, not an inferred digit radix. Backward transfer on functions of flags is simultaneously triangular after filtering by occupancy of the middle and last segments. At fixed occupancies, ignore transitions which increase occupancy. There are \(K=1+1_{\rm middle}+1_{\rm last}\) legal destinations left. In the basis of squarefree monomials in the active last-vertex flags, a reset of one flag lowers its degree, whereas retaining all the flags preserves it. Thus a degree-\(j\) monomial has diagonal \(K-j\), independent of the letter. The four transformations admit a common rational triangular basis with diagonals in \(\{0,1,2,3\}\). In particular repeating any fixed nonempty word gives, after a finite transient, exponential-polynomials in \(3^{|w|k},2^{|w|k},1\) with possible polynomial coefficients in \(k\). The *off-diagonal couplings* are where ternary encoding has to be proved.

## 3. Finite strong coverage and a constructive witness bank

Scan all contact words, retaining a literal strongly connected orientation for every hit. The longest same-order odd run and the covered initial odd interval (union over orders) grow as follows:

| Order | Distinct strong counts in this template | Same-order run | All odds from 23 through |
|---:|---:|---:|---:|
| 7 | 49 | 25–59 | 59 |
| 8 | 179 | 69–295 | 295 |
| 9 | 577 | 233–725 | 725 |
| 10 | 1,893 | 235–2,591 | 2,591 |
| 11 | 6,104 | 423–7,453 | 7,453 |
| 12 | 19,614 | 843–24,105 | 24,105 |
| 13 | 62,639 | 1,341–77,531 | 77,531 |
| 14 | 199,341 | 3,045–230,519 | 230,519 |

For example the one-hub construction had a global counting obstruction; the two-hub interface instead gives a substantial overlap of consecutive odd runs, not merely overlapping extrema. These are finite ranges, not an extrapolated cofinite theorem, and the left edge of a run need not be the smallest count at its order. A witness from the bank, Busch's floor, and the component-product rule give separately a realized size, an upper bound on strong size, and a finite optimization problem for the actual minimum and maximum.

## 4. A complete moduli theorem with one hub

**For every modulus \(m\) and every odd target \(q\), some strongly connected tournament with a transitive one-vertex deletion has \(H\equiv q\bmod m\).** This is a positive construction even though the same family misses a positive fraction of exact counts on some scales, as shown in the [one-hub obstruction](chanpak_odd_cycle_order_spectrum_20261209.md). It gives a clean analogue of the [Pollock local–global break](fermat_bott_simplex_pollock_20261209.md), not an assertion of equal underlying mechanisms.

Write \(m=2^\alpha M\), \(M\) odd. In a one-hub word \(x\) put guard bits 1 and 0 at the two ends so the resulting tournament is strong. The exact output is
\[
H(x)=1+\sum_{i<j} x_i(1-x_j)2^{j-i-1}+\sum_i x_i(1-x_{i+1}).
\]
The second sum is the exceptional adjacency term for triangles; for larger gaps exactly half of the subsets of the interior yield odd cycles. For rapid evaluation modulo \(m\), keep the running binary prefix \(P\); reading a zero adds \(P+\) the preceding bit, and each digit updates \(P\mapsto2P+x_i\).

Insert packages, with \(\max(1,\alpha)\) zeros before and as many ones after the variable part of **each** package. These pads do not create an internal inversion with any variable bit. Any affected cross-package pair has enough distance to be zero mod \(2^\alpha\). First install \(2^{\alpha-1}-1\) dyadic packages if \(\alpha\ge1\): the two interiors are \(01\) and \(10\). The latter adds exactly 2 modulo \(2^\alpha\) and so supplies every odd residue by changing the appropriate number of packages. No dyadic packages are needed for \(\alpha=0\).

Now choose a positive multiple \(r\ge\alpha\) of the order of 2 mod \(M\) if \(M>1\), and install \(M-1\) packages with interiors \(0^r1\) or \(10^r\). The two switched positions are distance \(r\) apart. Inside the package the change is \(2^r\), zero mod \(2^\alpha\) and 1 mod \(M\). For any other package or guard, the weighted crossing contribution is unchanged mod \(M\): interchanging the endpoint bits preserves both forward and backward weighted sums because \(2^r\equiv1\bmod M\). The adjacency correction has no affected cross term due to the pads. These switches independently correct the odd part of the modulus without disturbing the dyadic part. The replay checks 4,095 targets over moduli up to 90. This eliminates an entire class of congruence-only obstructions; a covering proof still needs position and interval control over the actual integers.

## 5. Exact degrees of freedom inside a clone block

If a contiguous run has identical hub incidences, its external arcs are uniform. Contract that run to one marked vertex of a context \(S\), then orient the internal tournament \(U\) arbitrarily. Let \(K_j\) count compatible context words with \(j\) nonadjacent occurrences of the contracted symbol, and \(P_j(U)\) count ordered covers of \(U\) by \(j\) nonempty directed paths. Then \(H=\sum_j K_jP_j(U)\). Each ordered vertex partition contributes the product of its induced Hamiltonian path counts. Each factor is at least 1, so a transitive \(U\) minimizes every \(P_j\), achieving \(j!\left\{{|U|\atop j}\right\}\). A nontransitive \(U\) strictly increases \(P_1\) by the odd-cycle formula; \(K_1=H(S)>0\). Thus **the internal orientations keeping the original transitive-run count are exactly the transitive orientations**. In a labelled run of length \(b\) that gives \(b!\) neutral completions.

At any fixed transitive ordering, the maximum dimension of a cube of **independent** internal flips keeping the count is \(\lfloor b/2\rfloor\). If two free edges share a vertex, orient them to make a triangle with the third edge; this is possible whatever the third edge's status. Also a single free edge skipping a vertex in the reference order creates a triangle when flipped. Conversely flip any matching of adjacent pairs: each flip just swaps consecutive twins, and disjoint swaps independently keep transitivity. Contributions at different uniform clone runs can be combined one at a time using the same positive formula. This answers the question about unused comparisons without treating all unswept chords as free.

## 6. Five marked block choices with a provable arithmetic-width gain

The older one-shared-hub transfer gives an independent second construction, not the finite two-hub scanner. Use the same conventions as the [overlap profile](chanpak_overlap_transfer_two_switch_20261209.md) and take the six-vertex outgoing row masks shown below. Choose the set of neighbors beaten by the common hub by the listed bit masks.

| Core rows | Hub masks | Half the internal increment \(d/2\) |
|---|---|---|
| 14,12,56,48,35,3 | 3,6,9 | 46,43,47 |
| 14,20,40,50,37,3 | 3,12 | 45,42 |

All five choices have common \((h,G(+),L(+),R(+),L(-),R(-))=(45,432,129,258,-15,-30)\), with \(G(-)=0\). Both cores have the same named spanning cycle and each hub has an in- and an out-neighbor, so every pointed block is strong. Join \(k\) such blocks at their common hub with all other cross arcs forward. The transfer shows that changing one block affects no cross term, and its own \(d\)-change is multiplied by the \(h\)'s of the other \(k-1\) blocks, including those before it. Relative to always selecting \(d/2=42\), the increments are
\[
2\cdot45^{k-1}\sum_{i=1}^k e_i,\qquad e_i\in\{0,1,3,4,5\}.
\]
For \(k=2\) the sumset is all integers 0 through 10; induction now gives 0 through \(5k\). This is an explicit strong arithmetic progression with \(5k+1\) sites at order \(6k+1\), all with the same outer interface. It does **not** become an interval of consecutive odds: position choices contribute to a common coefficient because both prefix and suffix factors survive. To convert this kind of freedom into a cofinite proof the constructive target is a family whose offsets can pay for the residue modulo its scale **and** whose normalized runs overlap the next scales, rather than another block with one unscaled thermometer.

**An explicit all-scale target.** For each spine length \(L\ge8\), prove every odd integer in \([2^L+1,\,3^{L-1}]\) is attained by a strong word. The five lengths \(8,9,10,11,12\) pass; it is not established for all \(L\). These proposed windows overlap at successive lengths, so an inductive covering theorem of even this narrower size would settle the tail. Search for a guarded family with a continuation-invariant interval, keeping the two occupancy sectors as the extra marks. The local theorem explains why neither modular rejection nor modular success settles that interval problem.
