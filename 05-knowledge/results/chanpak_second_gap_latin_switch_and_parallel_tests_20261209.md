# The second Chan–Pak gap: Latin contacts, cycle compatibility, and two parallel transfer tests

The first gap, 7, is already forced by the smallest strong orders and the first extra odd ring. The second, 21, adds a distinct obstruction: six vertices are the first place **two selected odd rings can be used together**. This note replaces the all-six-vertex census by a structural theorem in that packing sector and an eight-necklace cut certificate for the remaining finite check. It also records new Collatz and absolute-shtuka-lane deductions, which neither imply nor depend on spectrum completeness. [Replay](../../04-computation/chanpak_second_gap_latin_switch_replay_20261209.js).

## 1. The six-site Latin contact theorem

Use the [Grinberg–Stanley odd-cycle packing formula](https://arxiv.org/abs/2307.05569):
\[
 H(T)=\sum_{\mathcal P}2^{|\mathcal P|}
\]
over collections of vertex-disjoint directed odd cycles, including the empty collection. On six sites, writing \(c_3,c_5\) for individual cycle counts and \(D\) for unordered pairs of disjoint directed triangles,
\[
 H=1+2(c_3+c_5)+4D.
\]
On four sites no two odd cycles can coexist in the same packing. Six is the first size where the **compatibility** between two local choices contributes its own count.

**Theorem.** If a six-vertex tournament has two disjoint directed triangles, it has \(H=9\) for a one-way interface, \(H=17\) for exactly one exception to a one-way interface, and \(H\ge23\) for any other interface. The last bound is sharp.

**Proof.** Write the two directed triangles as \(A_i,B_j\), both indexed with forward step \(+1\) in \(\mathbb Z/3\). Mark the cross contacts \(X=\{(i,j):A_i\to B_j\}\). Under converse and a reversal of both indexings assume \(r=|X|\le4\). The three Latin classes are the diagonals \(j-i\bmod3\). A mixed odd cycle using exactly two cross edges starts with a selected contact and ends its B-run at a contact not in \(X\). The four possibilities for the two internal run lengths are \((0,1),(1,0),(1,2),(2,1)\). Thus such cycles are exactly the outgoing cut of \(X\) in the directed contact torus with shifts
\[
 (0,1),\quad(-1,0),\quad(-1,-1),\quad(1,1).
\]
If \(I\) is the number of its internal arcs, the number of these mixed cycles is \(4r-I\). Within the same Latin diagonal every pair is bidirected; between distinct diagonals there is at most one direction. The two original triangles and their joint packing supply 9, and each mixed odd cycle supplies at least two more.

For \(r=1\), \(4r-I=4\) and no four-crossing cycle or extra disjoint pack can occur (all mixed cycles use the single exceptional contact). Thus \(H=17\). For \(r=2,3\), unless all selected cells lie on one Latin diagonal, \(4r-I\ge7\). For \(r=4\), a largest diagonal occupancy partition is \(3+1\), so \(I\le\binom42+\binom32=9\), again giving \(4r-I\ge7\). In the remaining cases \(r=2,3\) on one diagonal, the cut alone is 6, which would give 21. But two selected cells can be labelled \((0,0),(1,1)\), and
\[
 A_0\to B_0\to A_1\to B_1\to B_2\to A_0
\]
is a legal four-crossing pentagon. It sits outside the cut ledger and lifts the lower bound to 23. For sharpness, select two contacts in the same row. There are seven cut cycles, but both selected contacts have the same A-source, so a four-crossing simple odd cycle cannot occur. Every mixed cycle uses this source, so there is no extra disjoint packing. Thus \(H=9+14=23\). The zero-contact case is the direct product of the two local counts. This is the physical reason the formal six-contact weight 21 is not saturated.

This is a Latin contact table in the sense of the archive's [matching rows and rooted holonomies](chanpak_midpoint61_latin_20261125/LATIN-CYCLES.md). The earlier [cycle-type detector](chanpak_switching_divided_powers_20261122/LATIN-CYCLE-TYPE.md) also showed that cover compatibility can differ with the same one-cycle statistics. The present proof keeps contact directions and tests whether the two tours share a site.

There is an immediate multi-block bound. Given \(k\) disjoint directed triangles, choose any matching of their block labels into pairs. For each mixed pair use its exact six-site ledger and choose packings independently on disjoint matched supports. If \(u\) pairs have one exceptional contact and \(v\) have more, the full count is at least
\[
 17^u\,23^v\,3^{k-2u-2v}.
\]
A one-way pair merely contributes \(3^2\). This is a global lower bound from disjoint certificates, not an interval constructor.

## 2. Recover all of the 21 gap with eight cards, and show the physical jump

The Latin theorem covers exactly the six-site sector with two disjoint triangles. For the complementary sector (or indeed any strong six-site tournament), use [Moon's deletion theorem](https://doi.org/10.4153/CMB-1966-038-7) to choose a strong five-site card, and choose a directed Hamiltonian pentagon on it by Camion's theorem. Only the five pentagon chords remain; binary necklace rotation gives the representatives \(0,1,3,5,7,11,15,31\). Bit \(i\) means the chord \(i\to i+2\) in the marked pentagon.

Here is the weighted cut check rather than enumeration of six-site tournaments. On the five-site card \(S\), give ordered endpoints \(i,j\) the weight
\[
 w_{ij}=\mathbf1_{i\to j}H(S-\{i,j\})+
       \#\{\text{directed four-vertex paths from }i\text{ to }j\}.
\]
If the new apex beats the shore \(U\), then
\[
 H(T)=H(S)+2w(U,S\setminus U).
\]
Proof: a packing uses at most one odd cycle through the apex. Its length is 3 or 5, so the remaining two-site or four-site path and the residual path count give exactly these endpoint weights. A cut is calculated from its row or column sums by subtracting its internal ordered weights. Only singleton and pair cuts in both directions are needed. The table lists all costs at most the requested cost; a dash means none.

| chord mask | \(H(S)\) | cost required for 21 | actual nontrivial costs no greater than required |
|---:|---:|---:|---|
| 0 | 15 | 3 | – |
| 1 | 13 | 4 | – |
| 3 | 9 | 6 | 3, 4, 5 |
| 5 | 15 | 3 | – |
| 7 | 9 | 6 | 3, 4, 5 |
| 11 | 13 | 4 | – |
| 15 | 11 | 5 | 4 |
| 31 | 15 | 3 | – |

This replaces the [older full small-spectrum proof](../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) by a compact endpoint calculation; it is still a finite check in the single-ring sector, not an all-order floor formula. [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) is at least 25 for every strong tournament from order seven on. Order five has strong counts 9, 11, 13, 15; order six starts at 15; and a nonstrong \(H=21\) would need a strong factor 21 or 7 (since the only nontrivial factorization is \(3\cdot7\)). The earlier [proof of the first gap](prime_ending_braid_wheel_magic_ghost_20261209.md) excludes 7. Thus the **floor** crosses 21 between \(15\) and \(25\), while within order six the actual local interval crosses it from **19 to 23**.

Starting at the same six-site \(H=19\) tournament, outgoing masks \((40,1,3,6,15,30)\), there are two physical single flips to 23:
- flip \(\{0,4\}\): \((c_3,c_5,D)\) changes from \((5,4,0)\) to \((6,5,0)\);
- flip \(\{1,3\}\): it changes from \((5,4,0)\) to \((5,4,1)\).

The second retains the triangle and pentagon **totals**. It replaces the triangle \((0,3,1)\) by \((1,3,2)\), which can now coexist with \((0,5,4)\). This is an actual macro gain of four paths with unchanged single-cycle marginals, in contrast to the micro five-path tournament where no two disjoint rings fit.

### Why a formal Fibonacci selector can spell 21 but not make a tournament

On the conflict graph of directed odd cycles, packing means choosing independent sites with weight 2. A two-site conflict path gives \(I(P_2;2)=5\), realized by the two conflicting triangles of a strong four-tournament. The tempting four-site path gives \(I(P_4;2)=21\), while the six unweighted Zeckendorf slots give the separate count \(I(P_6;1)=21\). But any actual four odd cycles with conflict graph \(P_4\) have a strong union on at least seven vertices. If there were only six, each cycle would be a triangle; cycles 2 and 4 partition the six sites, and cycle 1 avoids 4, so it would be the same triangle as 2. On exactly seven sites, each cycle is still a triangle since every cycle has a nonconflicting partner. Consecutive intersections must have sizes \(2,1,2\), because there is no triple overlap and each triangle has three sites. This forces the footprint \((0,1,2),(0,1,3),(3,4,5),(4,5,6)\) up to relabeling and the swaps of the two shared pairs that fix their arc orientations. Its \(2^{11}\) completions have exact minimum \(H=31\), certified by subset DP, with witness outgoing masks \((114,124,121,81,32,72,16)\). At least eight sites already give a larger bound by Busch. So the formal macro footprint costs **31, not 21**, even as an induced substructure; adding vertices cannot decrease the odd-cycle packing count. This is an explicit failure of saturating selected cycles, not a defect of Fibonacci coding.

### An exact route beyond the gap

Use the [rooted two-port tail formula](chanpak_even_odd_order_metagraph_20261209.md): appending \(k\ge1\) transitive sites, beaten by all old non-hub sites and beating the marked hub, gives
\[
 H_k=H+(2^k-1)L_+-L_-.
\]
The six-site seeds \((26,60,57,48,32,1)\) and \((18,52,57,51,32,1)\), with hub 5 (zero based), have \(H=15,17\) and the same port \((L_+,L_-)=(12,0)\). Thus \(12\cdot2^k+3\) and \(12\cdot2^k+5\) are both strong values for every \(k\ge1\). This is a true infinite pair of consecutive odds, not merely a congruence match. It does not provide intervals of the exponential width required to close the general Chan–Pak problem.

## 3. Collatz: the two-sided ballot interface and a sharper worst carry

Use the [half-slope packets](collatz_count_neutral_tournament_packets_20261209.md) for the shortcut map, and let \(\alpha=\log_3 2\). A length-\(J\) word survives the half-slope test iff \(o_i-\alpha i\ge-\alpha\) at every prefix. There are, in **each full dyadic block of \(2^J\) seeds**, exactly
\[
 \Theta\!\left(2^{J H_2(\alpha)}J^{-3/2}\right)
\]
such words, with constants independent of \(J\). This improves a terminal-only binomial upper bound by one power of \(J\).

Sketch of a self-contained bound: tilt to Bernoulli \(\alpha\), so the height is a centered bounded-step walk. One-sided survival from height \(x\ge0\) is \(O((x+1)/\sqrt n)\): the stopped martingale bounds its terminal first moment on surviving paths by \(x+O(1)\), so the height above \(\epsilon\sqrt n\) has the desired probability; below it, binomial anticoncentration on the second half bounds the probability by \(O(\epsilon+n^{-1/2})\) times the survival probability through the first half. Take small fixed \(\epsilon\) and induct. For a prescribed final excess \(h=o_J-\alpha J\), use that bound on the first third, on the reversed last third from height \(h+\alpha\), and impose the exact endpoint by binomial anticoncentration on the middle third. This yields \(O((h+\alpha+1)/J^{3/2})\) tilted mass. Undo the tilt: the endpoint word probability is \(2^{-JH_2(\alpha)}(\alpha/(1-\alpha))^h\), whose relative weights give a convergent geometric moment when counting words. For the lower bound take \(o_J=\lceil\alpha J\rceil\), rotate each fixed-count word after a prefix minimum (at least a \(1/J\) fraction are legal), then apply Stirling. This is the same forward/reverse boundary matching idea that is lost by a single marginal count; for general ballot background see [Caravenna](https://arxiv.org/abs/math/0406182).

The same bound holds for the exact terminal book at every admissible horizon \(J\). The final even step is fixed; its prefix endpoint is in \([-\alpha,0)\), so the same upper bound applies. Rotating that prefix after a minimum puts every prefix height at least its total \(\ge-\alpha\), giving the lower bound with \(J-1\) rotations. It follows that at most \(O(X^{H_2(\alpha)}/(\log X)^{3/2})\) positive seeds up to \(X\) fail to actually descend within \(\lfloor\log_2 X\rfloor\) shortcut steps: at most two dyadic blocks, plus the \(O(J)\) small carry exceptions from the first-half test.

The carry can itself be optimized exactly. For the \(k\)-th odd step, its latest zero-based position is \(i_k=\lfloor(k-1)/\alpha\rfloor+1\); all these positions are simultaneously feasible (the lower envelope of the survivor inequality). Thus for a terminal word with \(o\) odd steps, the maximum normalized carry is
\[
 \max\sum_{k=1}^o \frac{2^{i_k}}{3^k}
 =\frac13\sum_{j=0}^{o-1}2^{1-\{j/\alpha\}}
 =\left(\frac1{3\ln2}+o(1)\right)o .
\]
The first equality is termwise optimization; the second is uniform distribution of an irrational rotation. Since the terminal slope is \(<1/2\), this bounds the critical source height. Along arbitrarily large admissible horizons the terminal slope tends to \(1/2\), so the asymptotic worst-word constant is sharp. In particular an unbounded sequence of seeds **still failing at a finite first-half crossing** must have \(J\ge(3\ln3-o(1))n\), a tighter obstruction than the previous linear budget. Neither count nor maximization excludes a single infinite surviving integer address.

## 4. Absolute shtuka: a mixed-characteristic two-leg torus test

Start from a cyclic Latin-square torus and place a rank-one unit on each horizontal or vertical contact with commuting faces. Gauge along a tree. The two **named** wrap products \(U,V\) remain; local commuting squares alone do not determine them. The reduced cellular complex is the Koszul complex on \((U-1,V-1)\). There is a literal geometric model over \(\mathbb Z\): take the derived intersection of sections \((1,1),(U,V)\) of \(\mathbb G_m^2\), resolving the first section by its two coordinate equations. This is a mixed-characteristic test object, not an absolute shtuka or the proposed absolute base.

Over a DVR, if one of \(U,V\) differs from 1 and \(h=\min(v(U-1),v(V-1))\), a unimodular basis change reduces the pair to \((\pi^h,0)\). The homological degrees 0 and 1 are both \(R/(\pi^h)\); degree 2 is zero. Thus the common defect is supported where **both** leg equations degenerate, not the product of separate norms. For instance over \(\mathbb Z[\zeta_3]\) the pair \((-1,\zeta_3)\) has zero integral derived intersection (the ideals at 2 and 3 are comaximal), although each leg alone contributes a nonunit.

Conversely the three sign choices \((-1,1),(1,-1),(-1,-1)\) all give the same rationally acyclic complex and the same Tor groups over \(\mathbb Z\) (\(\mathbb Z/2\) in degrees 0 and 1), yet retain different named legs. On the derived special fibre at 2 each has \(\Lambda_{\mathbb F_2}(e_x,e_y)\). The partial square in \(x\) kills \(e_x\) via \(x^2-1=(x-1)(x+1)\) and fixes \(e_y\); the partial square in \(y\) does the opposite. The resulting maps are genuine Frobenius on the named torus factor over \(\mathbb F_2\). Thus neither ordinary rational positivity nor even unmarked integral Tor is enough to recover independent leg transport. This strengthens the [grounded signed determinant test](signed_divisor_frobenius_and_grounded_three_plus_one_20261209.md): the integral complex with its two marked actions is the object to preserve on an overlap. A construction supplying this at all places, a common base, and the global slope estimate remain independent obligations.
