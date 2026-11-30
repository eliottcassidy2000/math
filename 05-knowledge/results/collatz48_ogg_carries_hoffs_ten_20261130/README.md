# Four-bit Collatz blocks, the Ogg carry, and a ten-vertex Hoffman–Singleton decoder

**Proved:** an exact recursive lift of the four-bit Collatz table; the precise collision in the Ogg-prime tree; and a ten-vertex tournament decoder with a rigidity and symmetry test for its five-sheet matchings. Each is a result about retained data and legal lifts. None implies Collatz convergence, Chan–Pak, or a degree-57 construction.

## 1. A reusable finite rule, not a finite orbit predictor

Use the shortcut map \(T(x)=x/2\) for even \(x\), \(T(x)=(3x+1)/2\) for odd \(x\). For \(0\le r<48\), store the first four parity bits \(w_r\), their number \(s_r\) of ones, and \(b_r=T^4(r)\). The exact update on the entire fibre is
\[
 x=r+48h\quad\Longrightarrow\quad T^4(x)=b_r+3^{s_r+1}h .
\]
Indeed the four-step affine numerator has slope \(3^{s_r}\) and denominator 16. Consequently \(T^4(x)\bmod3\) is already known inside this fibre, and its **next four parity bits** run through all sixteen words exactly once as \(h\bmod16\) runs through its sixteen values. The residue \(T^4(x)\bmod48\) is then available to reuse the same table. This proves by induction that the initial tag mod 3 and \(k\) four-bit words specify exactly one residue class modulo \(3\cdot16^k\). Four new bits are both sufficient and necessary for an arbitrary next block; for just the fifth parity one new bit suffices. The mod-3 tag after a block with an odd step has lost its original value: the last odd update sends every input to \(2\bmod3\), and each subsequent even update multiplies that tag by 2. The all-even block retains the tag.

This extends the [prior mod-48 collision chart](../collatz48_branch_nemenyi_probe_20261130/README.md) and is a block implementation of the [Bernstein–Lagarias parity conjugacy](https://doi.org/10.4153/CJM-1996-060-x). A finite table generates the *rules*, not arbitrary withheld bits or a proof that positive integers reach 1.

The tournament labels \(\{3,10\},\{4,11\}\) have two actual readings in the [prior reciprocity chart](../f1_reciprocity_petersen_paley_20261130/README.md). They are the two shifted addresses of the holes 7 and 21, and also the orders in the nested marked Paley chart. For the minus version of the shortcut map, \(4\to2\to1\to1\to1\) but \(11\to16\to8\to4\to2\). Thus even where there is a relation on a greedy inverse branch, it is not equality of the forward four-bit states. Section 4 extends the **tournament order** reading literally.

## 2. The six Ogg contacts: two aliases resolved by one fresh bit

Use the [6+5+4 prime-support tree](../ogg25_moser_marked_zeta_20261130/README.md). Exactly four edges from the first block go to the second and two to the third. Writing the endpoints followed by their square roots, they are
\[
\begin{array}{c|c}
\text{second block}&(2,23;5),\ (2,47;7),\ (5,31;6),\ (13,23;6)\\
\text{third block}&(5,59;8),\ (7,29;6).
\end{array}
\]
The **same mod-48 table** from section 1 fails to distinguish exactly two pairs of Ogg primes: \(11,59\) and \(23,71\). The fifth Collatz parity distinguishes both pairs, since two inputs 48 apart with the same initial word have outputs \(T^4\) differing by the odd number \(3^{s_r+1}\). The cut loses a physical distinction that matters: \(5-11\) is internal, and \(5-59\) leaves it, but both project to the same mod-48 edge. Keeping the two labels \(4,8\) disambiguates which square was used. There is an even sharper loss: \(29-71\) is an edge, \(29-23\) is not, yet both tests have the same residues on their endpoints.

Here is a way to reconstruct both carries without using the prime magnitudes as vertex IDs. An edge of root label \(j\) is the reflection \(x\mapsto j^2-x\). Composing an even closed walk of root-reflections yields the translation by the alternating sum of their squared labels. In the mod-48 multigraph the two independent cycles come from identifying endpoints of the paths
\[
 11-5-59,\qquad 23-2-7-29-71 .
\]
They have translations \(64-16=48\) and \(100-36+9-25=48\), respectively. The first cycle becomes a single edge if parallel edges are suppressed; the second remains a four-cycle. The original tree is recovered by adding one higher residue bit mod 96 and retaining the actual labels. More generally a labelled connected multigraph of square reflections has a lift from a fixed base integer precisely when every based cycle fixes that integer; for the even cycles this simply requires translation zero. Positivity and distinctness of the lifted sites must still be tested. This isolates the information carried by the two missing distinctions, not a new relation between primality and Collatz parity.

### Why 24 is the scale where the sum labels still fit

For \(Q_{24}\), the square-sum graph on the integers \(1,\dots,24\), the possible endpoint sums occupy \(3,\dots,47\), so mod 48 loses **no sum label**. The [block convention \(12,4,3,4,1,1\)](../square_sum_345_leech_divisor_balance_20261130/README.md) includes the next site 25: those sizes describe 25 sites, or 24 independent directions after removing the constant. In natural labels the growth bands \(13\!:\!16,\ 17\!:\!19,\ 20\!:\!23,\ 24,\ 25\) have birth-degree strings \(2221,\ 112,\ 2222,\ 2,\ 2\). The last three *single*-edge births really are \(16,17,18\).

The edge predicate can actually be fitted by a dictionary of sum residues through \(Q_{26}\), whose possible sums \(3,\dots,51\) are still distinct mod 48. The **exact first alias** of a square against a nonsquare is in \(Q_{27}\): \(1+3=4\) but \(25+27=52\), with \(52-4=48\). Choosing residues that are squares somewhere modulo 48 is not the same as choosing this finite dictionary: for example \(33\equiv9^2\bmod48\) but 33 is not itself square. This is why the finite 24-direction Leech chart can keep an exact arithmetic labelling without providing an infinite graph rule on a 48-symbol alphabet.

## 3. A literal 3→5 split/inert test

Mark \(0,+1,-1\) and take their preimages under squaring over an odd prime field. The zero stays one site. The \(+1\) mark always splits into two, and the \(-1\) mark splits exactly when \(p\equiv1\bmod4\), i.e. when \(p\) splits in \(\mathbb Q(i)\). So this is **3→5 on rational sites at a split prime**, but only **3→3 by headcount at an inert prime**: the two missing sites have moved to a conjugate pair over \(\mathbb F_{p^2}\). Simply counting 3 at an inert prime does not say the old three sites remained pointwise fixed.

At depth \(j\) the set is \(0\) together with the roots of \(z^{2^{j+1}}=1\), hence has \(1+2^{\min(j+1,v_2(p-1))}\) rational sites. On the Ogg list the five split primes are \(5,13,17,29,41\), nine are inert, and 2 is exceptional. Of those five, exactly \(17,41\) have at least nine sites, and only 17 has at least seventeen. Between odd prime vertices, any square-sum edge must actually connect the split and inert sides: the sum is a square divisible by 4. Edges incident with 2 use odd squares and require \(p\equiv7\bmod8\); thus 2 can be placed on the split side for **coloring**, without calling it a split prime. Of the six cut edges, two are the exceptional edges from 2, three go split-to-inert, and one goes inert-to-split. This is a structural link between the actual cut and the arithmetic split, not a universal four-versus-two law for cuts in prime graphs.

For the signed shortcut branch \((3x+\epsilon)/2\), \(\epsilon=\pm1\), put \(z=x+\epsilon\). An odd step scales \(z\) by \(3/2\) and the square coordinate by \(9/4\). Away from \(p=2,3\), a **legal prescribed run of odd steps** transports the zero mark and the split/inert distinction exactly, after scaling the two parent marks by the same squared multiplier. This is a second model of the [fixed-center 3→5](../fixed_center_fractal_hyperelliptic_20261130/README.md), not a hard-coded parity test for integer orbits over \(\mathbb F_p\).

## 4. One ten-vertex tournament, two different graph decoders

Use the **same** puncture \(U=\mathrm{Paley}(11)-0\) as in the [nested 3/4 and 10/11 chart](../f1_reciprocity_petersen_paley_20261130/README.md). Its two five-sets of outdegrees 5 and 4 are exactly the residues and nonresidues. Within each is a cyclic regular tournament on five sites; the cyclic successor is the outneighbor beating the other outneighbor. Thus **the unlabelled tournament determines two ordered shores and a cyclic order on each**. Choose an origin arbitrarily on each, and write their indices \(i,j\in\mathbb F_5\). The two sets are also obtained by replacing the deleted root and reading its outgoing and incoming arcs. The older Petersen decoder lives on ten vertices; the following decoder puts one fibre of five sites on each of those ten **same addresses**.

Above shore I use internal steps \(\pm1\) on fibre coordinates \(x\), and above shore II use \(\pm2\) on \(y\). Put one cross matching between every pair of opposite cells, by \(y=x+ij\). This is the [pentagon–pentagram Hoffman–Singleton construction](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77). Every pair of opposite cells induces a Petersen: the two steps differ and the cross matching is a translation. Changing the chosen origins by \(i'=i+a,\ j'=j+b\) is absorbed by
\[
 x'=x-bi,\qquad y'=y+aj+ab.
\]
This preserves each local step and yields \(y'-x'=i'j'\). Thus the Hoffman–Singleton output is defined up to isomorphism without marking origins. The first decoder is a ten-site graph; the second uses ten sites as addresses for fifty. The tournament's Hamilton total is still 15,745, not the graph's Hamilton total or a new Chan–Pak relation. The expansion rule (five sheets with affine crossings) must be stated.

**Rigidity within the translation grammar.** Replace \(ij\) by \(c_{ij}\in\mathbb F_5\) in the matching. A necessary and sufficient condition for the Moore radius-two rule is that every difference of distinct rows of \(c\) takes each element exactly once. Indeed, these differences are exactly the five two-step links between same-shore cells. The column condition follows since any repeated column difference would also repeat a row difference. In opposite shores the direct link and the two possible internal step types exhaust the fiber; within a cell, the two-step test is the ordinary pentagon one. Gauge away the first row and column by translating fibre coordinates. Permute columns so one nonzero row reads \(j\). Every other nonzero row must then be a permutation fixing 0 whose difference with \(j\) is a permutation. Checking the 24 permutations fixing 0 gives exactly \(2j,3j,4j\). So the Moore property itself forces \(c_{ij}=ij\) up to these gauges and cell permutations. This classification is for the stated translation grammar, not for all tournament representations or candidate degree-57 lifts.

**Which symmetry actually lifts?** The independent origin shifts have unit generators \(R,S\); their graph lifts satisfy \(RS=ZSR\), with \(Z\) the simultaneous translation of all fiber coordinates by one. For example take \(R\) sending \(i\to i+1\) and \(y\to y+j\), and \(S\) sending \(j\to j+1\) and \(x\to x-i\). Thus the commuting moves in the two address registers lift to a group of order 125, the Heisenberg group over \(\mathbb F_5\). This is a graph lift of address changes, not a claim that \(R,S\) independently preserve the Paley arrows.

There is no involution of this graph that exchanges the two shores **and preserves the ten-cell system**. More strongly every such shore exchange has order eight. Each restriction to a cell is affine because a cycle automorphism or cycle isomorphism is fixed by one site and an orientation. To exchange the steps \(\pm1,\pm2\), its fibre multiplier must be \(\kappa\in\{2,-2\}\), the square roots of \(-1\) in \(\mathbb F_5\). Cross-edge preservation forces the same multiplier on all cells. If the address permutations sending \(i\) to the opposite shore and \(j\) back are \(f,g\), the rectangle equation gives
\[
 (f(i)-f(i'))(g(j)-g(j'))=-\kappa(i-i')(j-j').
\]
Hence \(f,g\) are affine and their slopes multiply to \(-\kappa\), of order 4. The square of the shore exchange has order 4 on the addresses. A graph map fixing all ten cells has fibre slope \(+1\): the same rectangle equation without the shore swap would force multiplier 1, and then the cross equations give one common translation. The eighth power is therefore a common translation; it commutes with the shore exchange, which conjugates translations by multiplication by \(\kappa\ne1\). That forces the eighth power to be trivial. An explicit example is \(I(i,x)\mapsto II(i,2x)\), \(II(j,y)\mapsto I(-2j,2y)\). This gives a new reason the evident order-two converse \(x\mapsto-x\) on Paley(11) is **not** a ten-cell symmetry of its decoded graph. Compare the [different order-four lift for Niemeier paired glue](../monster_24_pairing_20261125/MONSTER-NIEMEIER-PAIRED-GLUE.md).

Finally, on a four-cell rectangle the fibre translation of the lift is \((i-i')(j-j')\ne0\), up to choice of direction. Hence every such rectangle lifts to a 20-cycle rather than a 4-cycle, since a nonzero translation in \(\mathbb F_5\) has order five. This is the counterpart to the square-sum carry of 48: a loop in the compressed picture need not close upstairs. Here nonzero translation is **required** to avoid a square. The [degree-57 pentagon grammar](../moore_recursive_tournament_encodings_20261130/README.md) already excludes copying this bipartite scaffold outright; the rectangle test explains which transport feature, not which size, has to be generalized.

## 5. Which ten-vertex host is special? An 88-class finite atlas

The decoder has slack: keep the two internally cyclic shores and vary the cross arrows. They preserve the degree partition \(5,4\) precisely when the \(5\times5\) 0–1 matrix for I→II has every row and column sum 3. Every such host decodes to the same Hoffman–Singleton graph. The complement cross matrix is an ordinary 2-regular bipartite graph, hence is a 10-cycle or a 6-cycle plus a 4-cycle. There are \((5!)^2/10=1440\) of the former and \(\binom53^2(3!)^2/6=600\) of the latter on the fixed orders, giving 2040 boards. When forgetting the orders but keeping the tournament, isomorphisms must respect scores and cyclic successors, so act by independent rotations. The eight group elements with precisely one nonzero shift fix no board (row/column sum 3); each of the sixteen with both shifts nonzero fixes \(\binom53=10\) boards (the translation has five orbits meeting each row and column once). Burnside gives **88 unlabelled tournament hosts**.

The finite replay counts **43 distinct Hamilton-path totals**, from **15,313** to **15,745**, with both extrema unique as classes. The upper endpoint is the old punctured Paley class. Thus within this entire decoding family, the unweighted Hamilton statistic detects the maximal host even though the Hoffman–Singleton output is constant. This is not the spectrum of *all* ten-vertex tournaments or a proof of global maximality.

## Replay

Run node verify.js. It checks the 48-state recursion, the Ogg cut and both carry cycles, the first square-sum alias, the quadratic split counts, the score-split Paley chart, the affine rigidity step, the full Moore matrix condition on the 50-site output, and the 88-class host path census.
