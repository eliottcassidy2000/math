# Reflected square selectors and the two-sheet metagraph

**PROVED.** With a transitive exterior, every unit arc crossing whose flipped arc is the diagonal of exactly one shared directed square has the binary grammar below. This gives a complete exact search in \(O(\sqrt X)\) candidate words through midpoint \(X\), rather than a residue-only selector. It also shows this grammar cannot prove Chan–Pak alone. Separately, reversal of the reference path gives precisely the proposed size-five quotient of 12 black lines. At size six the quotient has loops that travel from a class to its distinct converse, so the two sheets matter.

## 1. The complete single-square grammar

Use the [positive subset-sum gain formula and the original reflected construction](../pfaffian_pentagon_boundary_20261129/PORTS.md). With ports \(a,b\) and an exterior in transitive order, a 1 is an outgoing edge from the port. There is exactly one shared directed square having the port seam as diagonal if and only if the ports disagree in precisely two places, one of each direction. Let those places be \(i<j\), put \(r=j-i\), and name the ports so that \(a_i=0,a_j=1\). The gain from reversing \(a\to b\), divided by two, is \(w_j(a)-w_i(a)\). We need only consider gain \(+1\): for gain \(-1\), take converse and read the exterior in reverse order. The first disagreement still has \(a_i=0\), but the signed gain is negated.

Write \(a=p\xi 0t1\eta q\), and let \(b\) exchange the displayed 0 and 1. If a neighbor before \(i\) or after \(j\) is missing, add an initial common 0 or final common 1. These are ordered padding and leave both heights unchanged. Let \(q^*\) denote reversed complement, put \(P=[p]_2,\ Q=[q^*]_2\), and strip initial zeros from \(p\) and final ones from \(q\). Each of \(P,Q\) now has its unique binary word with no leading zero (empty for zero).

For \(r=1\), the weight difference is \(P-Q+\xi+\eta-1\). For \(r\ge2\), substitution in the binary weight formula gives
\[
 w_j-w_i=(2^r-1)(P-Q)+2^{r-1}(\xi+\eta-1)+K(t),
 \qquad K(t)=[t_1\cdots t_{r-2}]_2-[(1-t_{r-1})\cdots(1-t_2)]_2.
\]
Both inner expressions are empty at \(r=2\). Here is the exact grammar for unit gain:

| Gap \(r\) | Outer bits \((\xi,\eta)\) | Interior \(t\) | \(P-Q\) |
| --- | --- | --- | --- |
| 1 | arbitrary | empty | \(2-\xi-\eta\) |
| 2 | \(00\) | 0 or 1 | 1 |
| 3 | \(01\) or \(10\) | 11 | 0 |
| 4 | \(01\) or \(10\) | 011, 101, 110 | 0 |
| \(r\ge5\) | \(01\) or \(10\) | \(1\,0^{r-3}\,1\) | 0 |

For \(r=2\), check the three possible outer-bit sums modulo 3. For \(r\ge3\), the nonmultiple term has absolute value at most \(3\cdot2^{r-2}-1<2^r-2\), so it must equal 1, forcing mixed outer bits and \(K(t)=1\). Expand the latter equality to get
\[
2^{r-3}(t_1+t_{r-1})+[v]_2+[\operatorname{rev}v]_2=2^{r-2},
\qquad v=t_2\cdots t_{r-2}.
\]
The outside-bit sum cannot be zero. If it is two, \(v\) is all-zero. If it is one, the two \(v\)-values must sum to \(2^{|v|}\). This is possible only for \(v=1\): for length at least two the end bits must agree by parity. Both zero give a sum strictly below \(2^{|v|}\), both one strictly above. The empty word does not work. The earlier exact reflection \(p1011p^*,p1101p^*\) is the first row with outer bits 11. Changing the outer bits introduces a bounded binary carry, not a free second flank.

### Exact integer inversion and the density obstruction

Write \(N\) for the midpoint and \(k=\max(\ell(P),\ell(Q))\). Put \(B=1\) for \(r\le4\) and \(B=3^{r-3}\) otherwise. Every normalized word satisfies
\[
                       N\ge B\max(1,2^{2k-4}).
\]
For nonempty flanks, count common Hamiltonian paths in the order left run, \(a\), middle run, \(b\), right run. If \(\xi=0\), reserve its site before \(a\) and \(i\) after \(b\); if \(\xi=1\), reserve \(i\) before \(a\) and the \(\xi\)-site after \(b\). The first bit of \(p\) is 1 and the last bit of \(q\) is 0, so fix both sites in the middle run. Each remaining \(p\)-site goes independently left or middle, each remaining \(q\)-site middle or right. When \(r\ge5\), each of the \(r-3\) interior zeros may go into any of the three runs. The right start precedes all of them, and any zero at the end of the left run still beats \(a\). Put all other sites in the middle run, then read each run in exterior order. The middle starts at the first \(p\)-site and ends at the last \(q\)-site. This gives \(B2^{\ell(P)+\ell(Q)-2}\) common paths.

For \(k\ge3\), the difference \(0\le P-Q\le2\) gives two nonempty flanks, the shorter at least \(k-1\). For smaller \(k\) it suffices to show \(N\ge B\). When \(B>1\) and the flanks are empty they are both empty by the table. Use the same left and right anchors, start the middle at \(t_1=1\), end it at \(j\) (bit 0 at \(b\)), and put \(\eta\) on the right. The same three-way choices for zeros work. For \(B=1\) the bound is trivial.

Since \(P,Q<2^k\le4\sqrt{X/B}\), each choice of central word allows \(O(\sqrt{X/B})\) first flanks, and the second is determined. Summing over \(r\) gives \(O(\sqrt X)\) words and midpoints. Each word has length \(O(\log X)\). A three-run transfer counts its exact height in \(O(\log X)\) arithmetic operations, reading each run in exterior order and retaining its boundary bits. This gives an exact yes/no in the grammar at any prescribed midpoint.

**FINITE-EXACT.** At \(N=1000\equiv1\pmod3\), the search selects \(a=10011110,\ b=10111010\), giving \(999\to1001\). It finds no word at \(6,28,496,8128,33550336,8589869056\), the even perfect numbers at exponents \(2,3,5,7,13,17\). There are respectively 0, 3, 15, 46, 767 and 4494 distinct grammar midpoints up to those bounds. This does **not** exclude general flips (even at 28), nor certify the exponent-61 target. Beyond the density bound, either use nontransitive exteriors (the weights cease to be binary), or use multiple shared squares (the subset sum cancels more than two weights).

## 2. Quotient the lines, not just the nodes

Fix the directed path \(0\to1\to\cdots\to n-1\). A tiling \(u\) is the word on its nonpath arcs in lexicographic order, 1 for backward. Let \(\phi\) complement those bits, and \(\tau\) reverse the labels and take converse, i.e. reflect tile positions. They commute. An original line is \(\{u,\phi u\}\), blue when \(\tau u=u\), black otherwise. The equation \(\tau u=\phi u\) is impossible for \(n\ge3\): the tile \(\{0,n-1\}\) is fixed by reflection, but would have to complement. Thus every blue line survives and every black line has a distinct reflected partner. First form these line orbits, then assign their endpoints to converse-merged isomorphism classes, retaining multiplicities and loops.

For a self-converse class \(C\) let \(s(C)=|C|\) count tilings, and let \(f(C)\) count reflected-fixed tilings there. The class size is \(H(T)/|\mathrm{Aut}(T)|\), odd because \(H(T)\) is odd and the action on labeled paths is free. Thus \(f(C)\) is odd by the involution. It is zero on classes paired with a distinct converse. Counting incidences (each loop contributes two), a self-converse node has
\[
              d_{\mathrm{blue}}(C)=f(C),\qquad
              d_{\mathrm{black}}(C)=(s(C)-f(C))/2 .
\]
At a node for distinct \(C,C^{op}\), the degrees are \(0,s(C)\), respectively. In particular paired nodes have odd black degree, and every black component has an even total number of odd-degree nodes. Paired nodes are not simply even-weight versions of unpaired ones.

### Size five, then size six and beyond

Use \(9_a,9_b\) for minimal tiling masks 4 and 5, respectively (little-endian free-arc bits); they have one and three blue incidences. The black lines are exactly:

* Mixed to paired: \(2-9_a\), and \(10-9_a,\ 10-9_b,\ 10-11,\ 10-13,\ 10-5\).
* Mixed to mixed: loops at 11 and 13, and \(11-13,\ 13-9_a,\ 9_a-9_b,\ 9_b-5\).

These labels count **tilings**, not paths. The mixed node with 5 tilings has 15 Hamiltonian paths and automorphism order 3. The paired node labeled 2 has two classes of one tiling each, and each class has 3 paths. The odd black-degree self-converse nodes are \(9_b,13\).

When both ends are paired, choose one of the original classes as the local sheet 0 at each node. A black line gets a sign for preserving vs. exchanging sheets. Changing a node's local choice toggles signs on edges to other nodes, so the product along a closed walk is invariant. A negative loop lifts to lines between distinct converse classes; a positive loop lifts to one loop on each. At size five there are no paired–paired lines; at six, there are already 157.

| \(n\) | Blue | Black | Black paired–paired | Black with one paired end | Black self–self | Sheet-exchanging loops | Odd black-degree self-converse nodes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 8 | 12 | 0 | 6 | 6 | 0 | 2 |
| 6 | 32 | 240 | 157 | 78 | 5 | 9 | 6 |
| 7 | 256 | 8064 | 5104 | 2522 | 438 | 35 | 40 |
| 8 | 2048 | 523264 | 496342 | 26536 | 386 | 208 | 84 |

The census re-encodes every Hamiltonian path of a yet-unclassified representative as a tiling. Each distinct mask occurs as often as the order of the automorphism group. No labeling library is required.

There is also an exact size recursion **before** the isomorphism projection. Add one site at each end of the fixed path, keeping the middle \(n\)-site tiling. There are \(2n-1\) fresh bits, with one fixed bit and \(n-1\) mirror pairs. Restriction commutes with both involutions. Over a blue line there are \(2^n\) blue and \(2^{2n-2}-2^{n-1}\) compressed black lines. Over a compressed black line there are \(2^{2n-1}\) compressed black lines. Choose the fresh bits at one endpoint of one input line: over a blue parent the lift is blue exactly when those bits are fixed, and over a black parent reflection exchanges the two original lines, so picking one suffices. Restriction removes endpoints of a **particular** path and need not descend to a single parent on bare classes. The replay supplies an order-five class with both order-three parents.

## 3. Even and odd packs restrict unit crossings on the blue sheet

For a self-converse tournament choose an anti-automorphism involution \(\alpha\). It exists by Cauchy's theorem applied to the group of automorphisms and anti-automorphisms, which has twice the odd automorphism order. It fixes at most one vertex, as two fixed vertices would have their arc reversed. Let \(Z_T(z)\) count vertex-disjoint packs of directed odd cycles by number of cycles. The [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569) gives \(H(T)=Z_T(2)\).

Send a cycle to its reversed image under \(\alpha\). On its cyclic list, a fixed odd cycle sees a reflection, with exactly one fixed vertex. Thus at even order there are **no fixed odd cycles**, and at odd order every fixed cycle passes through the same central vertex. For a mod-2 reduction of \(Z_T(z)\), form a graph \(G\) on valid twin pairs \(\{D,\alpha(D)\}\) of distinct cycles with disjoint supports. Two vertices of \(G\) are adjacent if their unions intersect. Let \(I_G\) be the independent-set polynomial. For each fixed cycle \(C\), let \(G_C\) keep only twin pairs disjoint from \(C\). Then
\[
         Z_T(z)\equiv I_G(z^2)+z\sum_{C\text{ fixed}}I_{G_C}(z^2)\pmod2.
\]
Nonfixed packs cancel in twos. A fixed pack is a choice of valid twin pairs and at most one fixed cycle. Thus at even order every odd-degree coefficient is even. More concretely, if \(g_1\) counts fixed single cycles, \(u_1\) counts two-element orbits on single cycles, and \(g_2\) counts fixed two-cycle packs, then
\[
                       H(T)\equiv1+2g_1+4(u_1+g_2)\pmod8.
\]
At even order \(H(T)\equiv1\pmod4\): **an even-order unit crossing cannot connect two self-converse classes**. In particular a one-tile edit of a reflected tiling cannot be a unit crossing if the tile itself is fixed by reflection. An edit at a nonfixed tile gives two mirror edits identified in the quotient. A black line is a complement of all free tiles, not itself a physical one-arc edit.

## Replay

    python3 -B metagraph.py 8
    python3 -B verify_selector.py
    g++ -O3 -std=c++17 selector.cpp -o /tmp/square-select
    for N in 6 28 496 8128 1000 33550336 8589869056; do /tmp/square-select "$N"; done
