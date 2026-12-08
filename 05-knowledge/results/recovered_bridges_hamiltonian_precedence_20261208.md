# Recovering discarded links: precedence gluing, the physical 7-to-21 cover, and stable switch tomography

This is a derivation pass: previous examples are used as inputs, not independently adjudicated. It separates a theorem about marked path packets from a claim about the ordinary Chan–Pak spectrum.

## 1. The local-to-global theorem: directed paths glue iff their precedence DAG is acyclic

Let T be a tournament, and prescribe a directed path in each of any family of vertex cards that cover T. The local paths need not be induced paths, only successive edges must point forward. Put an arc in D for each pair consecutive in one of the prescribed paths. Then:

**There is a Hamiltonian path of T whose restriction as an ordered list to each card is exactly its prescribed path if and only if D is acyclic.**

Necessity is immediate. For sufficiency, take the reachability order of D, choose a linear extension of that partial order, and insert vertices in its order. When inserting v into the Hamiltonian list already built, locate its last predecessor u in the current list, if one exists. All its predecessors are already present. That last predecessor is a cover predecessor: an intervening poset element would still be a predecessor and would be later than u. A cover in reachability must be an actual arc of D, so u→v. Scan after u (or from the front if there is no predecessor), passing vertices that beat v until v beats the next vertex; insert then, or append at the end. Both new path edges are directed forward, and the resulting order still puts v after every predecessor. There are no already-inserted successors. Induction proves the claim. A no-certificate is a directed cycle in D; a yes-certificate is the output path. The proof works for any acyclic subdigraph of a tournament, with its arcs read as order constraints rather than demanded global adjacencies.

Different compatible tuples require different global paths because restriction decodes the entire tuple. Thus their number is a lower bound on ordinary H. This extends the existing [two-card path splice](../../01-canon/theorems/THM-5256-path-splice-hyp-9862-proved-one-shared-vertex-supermultiplicativity-and-the-order-statistics-bound-for-any-overlap.md), not a rediscovery of its already proved one-vertex case.

### Exactly when pairwise agreement suffices for every tuple

Put an undirected edge between vertices coappearing in some card, forming G. On this fixed card system, **pairwise agreement of the orders on all shared vertices always implies a global Hamiltonian extension** (over all compatible host tournaments and local paths) **iff G is chordal and every triangle of G lies entirely in some card**.

For sufficiency, the local lists orient every edge of G consistently by precedence (not necessarily by its tournament arc). If there is a directed cycle, choose a shortest one. A chord in it creates a shorter directed cycle, regardless of the chord's orientation. Three vertices of a triangle cannot be cyclic because some single list orders all three. Hence the precedence is acyclic and the insertion theorem applies.

For necessity take an uncovered triangle, or an induced cycle of length at least four. Orient its edges cyclically and rank all the other vertices after the cycle, using one ordinary order on those other vertices. Every card meets the cycle in at most two adjacent vertices and hence inherits a transitive order. Choose host arcs according to those orders wherever two vertices share a card, otherwise arbitrarily. The cards agree but the cycle prevents extension. Chordless rings of arbitrary length show that no fixed maximum size of checked subfamily suffices. A join tree is enough, but not necessary: the four triple cards on four vertices satisfy the theorem even though the 4-clique lies in no card. This is weaker than full conformality, which appears for arbitrary relation-valued consistency in [Beeri–Fagin–Maier–Yannakakis](https://doi.org/10.1145/800076.802489); the extra leverage is that each chart is a single order.

For a join tree, compatible tuple counts also have a rooted dynamic program: at each card sum over its local paths, multiplying child counts indexed by each shared separator order. If all separators have at most one vertex, the output is exactly the product of the local H values. The formula is for packet counts, not all paths. In particular a tree of one-vertex prime-witness splices cannot be a cheap additive Chan–Pak compiler: the multiplicative floor is structural.

## 2. A physical 7-to-21 covering of marked Hamiltonian packets

Take a ring of cards with two distinct ports in each card, where successive cards share the intervening port and all other vertices are private. Label a path plus or minus by its induced order of the two ports relative to a fixed traversal direction. For card i let the counts be \(a_i^+,a_i^-\). The only globally obstructed tuples are those with all the port directions forward or all backward: a cycle cannot live wholly inside a card, and any cycle crossing cards must traverse the ring through its named ports. Equivalently orient one edge between the ports of each card; the resulting ring has a directed cycle exactly in the two uniform cases. Thus the number of compatible tuples is exactly
\[
 \prod_i(a_i^++a_i^-)-\prod_i a_i^+-\prod_i a_i^-.
\]

At three ports \(0,1,2\) use a cycle on card \(013\) with forward/negative menu \((2,1)\), a cycle on \(124\) with menu \((1,2)\), and the directed edge \(2\to0\), menu \((1,0)\). The answer is \(9-2=7\). Add vertex 5 to replace the last card by \(2\to0\to5\to2\), with menu \((2,1)\). The new answer is \(27-4-2=21\). Every retained tuple is physically realized in *every* tournament completion of the card arcs.

The 3-to-1 cover is explicit. Among the nine choices in the first two cards, let \(F_+\) be the two all-forward choices and \(F_-\) the two all-backward ones. Over each of the two forward paths on the third card, retain the old seven choices unchanged. Over the backward path, the legal set is the complement of \(F_-\), rather than the complement of \(F_+\). Swap \(F_-\) with \(F_+\) by a fixed matching of their two elements, and fix the other five old choices. Thus the third sheet preserves five old addresses and reroutes precisely two. The matched-ring model is a literal 7-to-21 operation, not an assertion that 7 and 21 themselves are ordinary H values.

There is a single nested physical board where no compatible tuple has multiplicity. Specify edges \(01,13,30,21,14,42,20\); among the remaining old pairs set \(40,32,43\). The old board has 11 Hamiltonian paths: seven compatible plus \(01432,30142,32140,40132\). Add edges \(05,52,15,35,45\); this is the entire attachment. The six-vertex board has 25 paths: 21 compatible plus \(321405,352140,401352,430152\). Thus the four-path unmarked excess persists as a count, but its paths are not preserved by naive deletion. Other completions differ. Over all \(2^3\) old completions the minimum ordinary H is 9; over all \(2^6\) new completions the minimum is 25; no nesting attains both minima. These finite minima are not universal minima for unrelated card systems.

Replay procedure: recursively enumerate paths with the rule “append each unused vertex beaten by the current endpoint”; on reaching full size, restrict to each card and check its consecutive arrows; store the tuple. The pair lists of free edges in increasing orientation convention are \((04,23,34)\) for the old board and \((04,15,23,34,35,45)\) for the new. Taking bit 1 to mean increasing direction, the displayed nested witnesses have masks 0 and 50.

## 3. A stable version of the failed unsigned reconstruction

Use the [spanning-cycle packet second moments](spanning_switch_second_moment_geometry_20261205/README.md) as input. Compare two labeled tournaments on n≥4 vertices. Let \(\delta\) be the fraction of spanning cyclic orders on which the packet values differ. They can be made to differ in at most
\[
 \frac{4(n-3)}{n-1}\,\delta\binom{n-1}{2}
\]
arcs after a cut switch and, if useful, a global converse. In particular the failure of exact reconstruction at even order still leaves a dimension-independent stability theorem modulo the two symmetries.

Proof. Record arrow differences by undirected bits \(x_{ij}\) (1 means the arrows differ). In a random cyclic order compare four consecutive labels \(a,b,c,d\) with the order obtained by swapping b and c. Its mod-2 difference is \(x_{ab}+x_{ac}+x_{bd}+x_{cd}\). Each cyclic order is uniform, so a random distinct quadruple fails the zero identity with probability at most \(2\delta\). Choose a root a whose failure rate is at most this average; switch the difference at vertices to put all \(x_{ai}=0\). The left side now tests disagreement on a random pair of incident edges of the remaining \(K_m\), \(m=n-1\). Let p≤1/2 be their minority fraction, after taking the root-normalized converse if necessary. For the line graph on these edges, write A for adjacency and B for the vertex-edge incidence matrix of \(K_m\). Then \(A=B^\mathsf TB-2I\) and \(BB^\mathsf T=(m-2)I+J\); the adjacency degree is \(2(m-2)\), and the normalized spectral gap is \(m/(2(m-2))\). Hence wedge disagreement is at least \(m p(1-p)/(m-2)\) by the variance bound for the indicator of minority edges. Since wedge disagreement is at most \(2\delta\), we get \(p\le4(m-2)\delta/m\), as claimed.

A separate triangle observer recovers the extra converse bit with noise tolerance: a global converse flips every triangle sign; if e is the fraction of erroneous edges in the recovered chart, at most 3e of triangle signs are corrupted. Thus majority triangle alignment chooses the correct sign whenever e<1/6. This recovers a usable form of the even-order failure: long-cycle tests align almost the entire board, and short triangles test the one phase they can forget. It does not say the unregistered aggregate Hamiltonian count or an unindexed covariance can recover this data.

## 4. Aliquot sums really do count a projective cover

For \(q=p^r\) and \(k\ge1\), regard \(\mathbb F_q^k\) as an \(\mathbb F_p\)-space. Sending each \(\mathbb F_p\)-line to its \(\mathbb F_q\)-span gives a covering of projective point sets with constant fiber size:
\[
 \mathrm{PG}(rk-1,p)\longrightarrow\mathrm{PG}(k-1,q),\qquad
 |\text{fiber}|=\frac{q-1}{p-1}.
\]
In the multiplicative field model these are quotients of the same cyclic group, so the map also intertwines actual Singer clocks. The point count in the source is exactly \(s(p^{rk})\), the aliquot sum; this is not generally the base count. For \(r=2,p=2,k=3\), \(\mathrm{PG}(5,2)\) has \(s(64)=63\) points and maps three-to-one to the 21 points of \(\mathrm{PG}(2,4)\). At \(q=2\) the corresponding base count is \(s(8)=7\); **it is the field-restriction fiber that was missing on passing from 7 to 21**, not a hidden equality \(s(64)=21\). This Singer clock cover is different from the previous Hamiltonian-packet cover; the latter supplies its own 3-to-1 map and retains different marks.

## 5. Reuse ledger: discarded or insufficient links surveyed

These are research leads and retained interfaces, not audits or new claims about unrelated conjectures.

| Past route | Link with mathematical content that survives |
|---|---|
| [One-vertex additive gluing and the prime-pair target map](chanpak_gluing_targets_one_vertex_20261116/README.md) | Acyclic compatible tuples rather than additive scalar gluing; the ring method above gives its own exact gaps. |
| [Two-card path splice and Collatz rows](path_splice_rows_continuation_20261116/README.md) | The separator order, not the count; the insertion result extends to arbitrary covers. |
| [A000568 count versus support](session283_grammar_20261112/BRIDGE.md) | Preserve overlap orders as part of a target address; enumeration at y=1 cannot supply a selector. |
| [Even-odd splitting vs full odd-cycle formula](../../03-artifacts/drafts/even-odd-split-lemma.md) | A closed endpoint seam must keep the first and last vertices, not parity alone. |
| [Ordinary path count and feedback-arc strata](../../07-reflections/blindspot-triads.md) | Distinguish the statistic counting outputs from the statistic locating comparators that change them. |
| [Unshifted path second moments and converse](spanning_switch_second_moment_geometry_20261205/README.md) | Recover the missing sign by a short probe; stability theorem above permits errors. |
| [Sinc vs Gaussian NC2/LRC](../../07-reflections/can-nc2-prove-lrc14-the-implication-landscape-macmini-S157.md) | Transfer the relation lattice, not the weights; add a signed marked correlation per resonance before using positivity. |
| [Pairwise-only Lonely Runner certification](../../07-reflections/the-pairwise-information-barrier-klein-S159.md) | Select tests where cycles are not already contained in a recorded chart. The graph theorem here gives a literal sufficient set for path orders, not for LRC event distributions. |
| [Gaussian minorant absolute-envelope failure](../hypotheses/HYP-3130-lrc14-gaussian-beurling-selberg-minorant.md) | Keep the Fourier signs without reusing the Gaussian nonvanishing claim. |
| [Mahler vs LRC rational-base prefix](../../01-canon/theorems/THM-3848-rational-base-prefix-atom-tree-and-lonely-runner-separation.md) | Same finite atoms, different quantifiers and observables; the appropriate marked data are surviving lifts, not local maximum heights. |
| [Modular cusps vs CRT fiber products](../../07-reflections/crt-fiber-products-not-modular-cusps-the-exact-clock-carrier-codex-20260721.md) | Use actual compatible histograms. Unlike order constraints, ordinary two-way congruences have a complete CRT compatibility theorem. |
| [Planar Jacobian dephasing](../../07-reflections/planar-jacobian-dephasing-conductance-counterexample-pincer-boxeph-20260818.md) | Quadrilateral and closed-route phases are the side information, not conductance alone. The tournament result above is a stability model, not a Keller proof. |
| [Aliquot untouchables vs 7/21](aliquot_table_untouchable_primes_chains_seven_twentyone_20261026.md) | Use the exact projective fibers, not a bijection of exceptional sets. |
| [F=U+S vs Goldbach vs tournament addition](chanpak_moonshine_prime_blocks_20261118/DIVISOR_GOLDBACH_BRIDGE.md) | Exponent folds carry squarefree incidence. Additive gluing still needs an actual compatible named interface. |
| [Collatz return rank](collatz_return_rank_obstruction_20261019.md) | A vertical return constraint alone is not integral descent; retain the order/depth side of a would-be gluing. |
| [Frankl hidden-union decks](micro_macro_descent_atlas_20261205/GOLDEN-OR-FIBONACCI-DEFECT-AND-HIDDEN-UNION-CLOSURE.md) | A minimal missing comparison may occur on a whole ring even when all smaller views are legal. This is a precise order analogue, not a transfer of union closure. |
| [Fermat, Moore and figurate closures](figurate_fibonacci_fermat_quadruples_20261208/README.md) | Keep the projective carrier and its fiber; no collapse of planar constructibility into a three-dimensional existence claim. |
| [MRB mirror and polar phases](session31_mirror_mrb_20261022/categories/CATEGORICAL-HONEYCOMB-MRB-AUDIT.md) | Arrangement/phase sidecar remains separate from the scalar value. |
| [Conway refinement](https://github.com/gaearon/conway-refinement) | The marked gluing philosophy transfers, not the surreal proof. Over ordinary positive integers, valuation makes each multiplicative refinement a transportation matrix: prescribe row/column sums prime-by-prime; allowed cells give Hall inequalities, and cycle circulations account for nonuniqueness. For path order it is *directed precedence* cycles that obstruct existence. Both cases say what the cycle does, without identifying the algebra. |

Strongest next problem: find a completion whose **ordinary** Hamiltonian excess is an explicitly controlled correction for a freely variable ring packet address. This session proves packet realizability and one synchronized four-excess witness. It does not prove a uniform correction or Chan–Pak.

## 6. Growing the same physical cards: projective orders, a binary carry, and exact ordinary counts

Replace private vertices 3 and 4 by transitive modules of sizes a,b≥1, respectively, with identical outside contacts as before. The directed-triangle card \(u\to v\to X\to u\) then has exactly \(2^{|X|}\) paths inducing u before v: choose the subset of X before the consecutive block uv; both runs of X are in transitive order. It has exactly one path inducing v before u, namely vXu. Write \(q=2^a,r=2^b\). The first two cards now have menus \((q,1),(1,r)\), so with the last edge intact there are \(qr+r+1\) compatible tuples.

With equal modules let \(q=r=2^a\). The tuple set is literally a projective coordinate chart: the two menus are each \(\mathbb F_q\sqcup\{\infty\}\) after a choice of field basis, with the one exceptional path mapped to infinity. The deleted choices are \(\mathbb F_q\times\{\infty\}\). The kept choices split as \(\mathbb F_q^2\), \(\{\infty\}\times\mathbb F_q\), and one point, just the usual \(q^2+q+1\) projective point addresses. If 5 becomes a third transitive module of size c≥1, the extra menu is \((2^c,1)\). The forbidden two sets among the first two cards have equal size q, so the same sheet-repair rule yields a physical \((2^c+1)\)-sheet cover of the projective point addresses. This realizes **every \(2^{2a}+2^a+1\)** as a count of marked packets, not by asserting these integers are all tournament gaps.

For \(a=1,c=1\) this is 7→21; for \(a=2,c=1\) it is 21→63. The 21 middle addresses can also be organized geometrically into three Fano subplanes: \(\mathbb F_{64}^\times/\mathbb F_4^\times\) has order 21, the image of \(\mathbb F_8^\times\) is a Fano subplane of seven points (the fields of degrees 2 and 3 are linearly disjoint), and its three scalar cosets are disjoint Fano subplanes. The next lift is the actual field-restriction map from Section 4. Mark the two three-way choices separately: in the 3-primary part of the Singer clock the pair of digits is \(i+3j\bmod9\), not \(C_3\times C_3\). The second gluing genuinely carries. The indicated correspondences use labels and field bases; no claim is made that the arbitrary tournament completion carries Singer automorphisms.

On the particular nested orientation in Section 2, the **unmarked** counts of the growing boards have simple exact formulas too:
\[
 H_{\rm edge}=3\,2^{a+b}-1,\qquad H_{\rm triangle}=3\,2^{a+b+c}+1.
\]
The three modular shelves have transitive mutual arrows \(4\to3\to5\), \(4\to5\). Collapse each maximal run of a module to a symbol. Any symbol can recur at most four times because successive visits require a different fixed port. In a run word of the quotient skeleton, the multiplicity of a module with size d and j nonempty runs is \(j!S(d,j)\), with \(S\) a Stirling number. Enumerating only the fixed skeleton gives no word with over two runs per symbol. For two modules the number of words with both counts one is 11, with just one count two is 6 per choice, and with both counts two is 3. For three modules the corresponding coefficients are 25, 12, 6, 3 per choice of which modules occur twice. Inserting \(2!S(d,2)=2^d-2\) gives the displayed formulas. Here is a minimal reproducible certificate for the word coefficients:
 
    from collections import Counter
    edges = [(0,1),(1,3),(3,0),(2,1),(1,4),(4,2),(2,0),
             (4,0),(3,2),(4,3),(0,5),(5,2),(1,5),(3,5),(4,5)]
    def words(n):
        E = set(edges)
        total = Counter()
        def walk(last, used, runs):
            if used == 7 and all(runs): total[runs] += 1
            for z in range(n):
                if last >= 0 and (last,z) not in E: continue
                if z < 3:
                    if not (used >> z & 1): walk(z, used | (1 << z), runs)
                elif runs[z-3] < 4:
                    rr = list(runs); rr[z-3] += 1
                    walk(z, used, tuple(rr))
        walk(-1, 0, (0,)*(n-3))
        return total

Taking c=1 gives a reusable physical edit \(H\mapsto 2H+3\) on this specific growing family, with projective packets tracking a different \(P\mapsto3P\) output when a=b. The four-path excess of the smallest example does not persist: at q=r=4 the nested ordinary counts are 47→97, while the marked counts are 21→63. And no pair of these two growing signed rays is separated by exact multiplication by 7: writing \(7(3\cdot2^u+\epsilon)=3\cdot2^v+\epsilon'\), mod 3 forces \(\epsilon=\epsilon'\); division gives \(2^v-7\cdot2^u=2\epsilon\), impossible mod 4 for u,v≥2. Thus a projective cover really is present, but the placement mechanism for p and 7p must alter more than these transitive module sizes.
