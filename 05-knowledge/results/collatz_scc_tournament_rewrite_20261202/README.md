# Collatz as a rewrite system on unlabelled tournaments

Earlier work used [SCCs as carriers for certified Collatz routes](../collatz_atom_route_memory_20261003.md) and [ordered carries as a compositional interface](../collatz_carry_interfaces_20261004.md). Here the state at **each** Collatz node is a tournament, and the arrow is executed by a finite set of local tournament rules. This gives a proof strategy and two precise obstructions to oversimplifying it. It is not a termination proof.

**Results.** A directed triangle and a singleton are enough to encode every positive integer canonically as an unlabelled tournament. Three further strongly connected blocks implement the carry, without external vertex labels. For every fixed order \(r\ge2\), two encoded tournaments can agree on the entire induced-subtournament census through \(r\) and yet require opposite branches and have different successor orders. Also one shortcut move can require \(\Omega(\log n)\) individual graph edits even though its rewrite rules have bounded size.

## 1. Canonical tournament nodes and honest graph moves

Put \(B_0=K_1\) and \(B_1=\vec C_3\). For the canonical binary digits \(b_0,\ldots,b_{\ell-1}\) of a positive integer (least significant first), let
\[
 {\cal T}(n)=B_{b_0}\oplus\cdots\oplus B_{b_{\ell-1}} .
\]
Here every arc between earlier and later blocks points forward. These are exactly its strongly connected components, and their condensation is a totally ordered tournament. Thus the first and last components and all the bits between are intrinsic to the unlabelled tournament. In particular \({\cal T}(n)\) uses \(\ell+2s_2(n)\) vertices and has exactly \(s_2(n)\) directed triangles. Its Hamiltonian path count is \(3^{s_2(n)}\): a path traverses the strongly connected blocks in their prescribed order, and each triangle gives three choices. Neither the vertex count nor this path count substitutes for the SCC order.

Use the shortcut \(T(n)=n/2\) for even n and \(T(n)=(3n+1)/2\) for odd n. Halt at the single triangle \({\cal T}(1)\). If the first block is a singleton, delete it. Otherwise delete the first triangle and insert a carry marker \(M_2\) at the front. For \(c=0,1,2\), let \(M_c\) be the ordered transitive tournament of size \(4+c\) with its first–last arc reversed. This is strongly connected (the natural order with the last-to-first arc forms a spanning directed cycle), and the three markers have distinct sizes. The carry is now part of the unlabelled graph, not an outside annotation.

Apply the bounded rule
\[
 M_c\oplus B_b\ \longrightarrow\
 B_{(3b+c)\bmod2}\oplus M_{\lfloor(3b+c)/2\rfloor}
\]
at the adjacent SCCs at the marker, maintaining their ordinal join with all untouched components. When the marker is last, replace it by the LSB-first word of its carry (empty, \(B_1\), or \(B_0\oplus B_1\)). These are literal deletion/insertion rules involving bounded numbers of vertices in adjacent SCCs. The initial carry of 2 is correct because the odd least-significant bit under \(3n+1\) emits zero with carry 2, and the following division by two discards exactly that output zero. All remaining steps are the ordinary one-digit carry identity \(3b+c=o+2c'\). For an odd input greater than 1 the last true digit is 1, so the final carry is positive and the output has no extra most-significant zero. Each carry rule consumes one still-unprocessed block to the right. Thus a single macrostep cannot hide a nonterminating cursor sweep, and its resulting unmarked board is exactly \({\cal T}(T(n))\).

This is a tournament presentation of digit transduction, not a new claim that Collatz can be written as an automaton. Compare the explicit [transducer construction](https://www-igm.univ-mlv.fr/~caucal/Accepte.pdf) and the [Collatz base-conversion automaton](https://arxiv.org/abs/2007.06979). The point of the tournament form is that it lets us test what graph invariants can see, and whether bounded local rules can be combined into a global descent.

## 2. Full bounded-size subtournament data do not even determine the next order

Let \(U_0=0,V_0=1\) and recursively set \(U_{r+1}=U_rV_r,\ V_{r+1}=V_rU_r\). Read these words LSB first and append the same final 1 to both so that both are canonical positive words. They are the paired Thue–Morse blocks. They start with opposite bits.

For a word w use the noncommutative subsequence polynomial
\[
 P(w)=\prod_i(1+X_{w_i}).
\]
Each coefficient counts occurrences of the corresponding ordered subsequence, not necessarily contiguous. If \(P_r=P(U_r)\) and \(Q_r=P(V_r)\), then
\[
 P_{r+1}-Q_{r+1}
 =(P_r-Q_r)(Q_r-1)-(Q_r-1)(P_r-Q_r).
\]
Since \(Q_r-1\) has no constant term, the first possible degree of disagreement increases at each stage. Starting at degree one, the two words agree in every subsequence count through degree r. Multiplying both by \(1+X_1\) to append the final digit preserves that agreement.

Now select a vertex set of size at most r from an encoded tournament. The SCC blocks it uses form an ordered subsequence of bit types of length at most r. For a chosen block the nonempty internal selections depend only on its type: a triangle provides three singletons, three ordered-arc subtournaments on subsets of size two, or its entire triangle; a singleton provides one singleton. The cross-arcs of the selected induced tournament are determined by block order alone. Therefore the two encoded tournaments agree on the induced-subtournament count of **every** unlabelled tournament of order at most r, although their first blocks differ. This also makes every counting polynomial involving only that finite bank identical.

For these examples even the **order of the next board** differs. \(U_r1\) begins with 0, so its successor deletes one vertex. For \(r\ge2\), \(V_r\) is a concatenation of the two length-four words \(0110,1001\). In the full multiplication by 3 with initial carry 1 (before discarding the first output zero), these words send carry 1 back to carry 1, emitting respectively \(1100,0011\). Both retain two ones. The final appended 1 emits 0 and carry 2, which flushes as 01 and contributes one one. The first discarded output digit is zero. Thus the odd shortcut preserves the number of ones and adds one digit, making its board grow by one vertex. The starting orders agree and equal \(2^{r+1}+3\); the successor orders differ by two. The bounded-order induced census cannot be an exact deterministic state quotient, even with its own order statistic included. In particular, checking larger but fixed banks of triangle, four-vertex, or similar local counts does not address this issue.

A separate simple obstruction is to **any** strictly decreasing rank on cyclically unmarked SCC words (even allowing the complete word up to rotation). For \(k\ge3\), take \(n=2^k-1\). The odd shortcut has MSB-first word \(10\,1^{k-1}\), whereas \(2n\) has word \(1^k0\). They are cyclic rotations. But there is a real edge \(n\to T(n)\) and a real edge \(2n\to n\). Any rotation-invariant rank would have to decrease in both directions between these two observed states. This rules out rotation-blind strict ranks, not ranks using a marked end or more than one step at a time.

## 3. Why a shortcut is not one metagraph edge

Consider \(n_k=\sum_{i=0}^{k-1}2^{3i}\). Its separated ones mean that \(3n_k\) has two ones in each three-bit block. Adding one replaces only the lowest pair of ones by a single one; dividing by two then discards a zero. Hence \(s_2(T(n_k))=2k-1\), compared with \(k\) initially.

In each stable encoded board every vertex or arc lies in **at most one** directed triangle, because triangles occur only inside the triangle SCCs. To edit one board into another, keep track of the surviving vertices up to relabelling. Each triangle present finally but not initially either touches an inserted vertex or has a flipped arc between surviving vertices. Each insertion or flip can account for at most one target triangle, regardless of the structure of intermediate boards. Thus at least \(k-1\) individual vertex insertions or arc flips are necessary, even if vertex deletion and arbitrary relabelling are allowed. The bit length of \(n_k\) is \(3k-2\). A carry sweep, or simply replacing the whole board, uses \(O(\log n_k)\) operations. Therefore the worst-case edit scale of this tournament encoding is logarithmic, not a uniform one-arc move. The bounded rules describe the sweep, not a bound on its length.

## 4. A concrete descent target

A sufficient next theorem would say that every nonterminal **ordered** SCC word has a finite legal sequence of sweeps reaching a smaller number of SCCs. The SCC count is the bit length, hence well-founded. This statement is also necessary if Collatz is true, but the graph form suggests a precise way to try proving it: certify families of sweeps acting on an arbitrary untouched tail, with the end markers and all carries retained. A rotation-blind rank and a fixed induced census cannot certify that, for the reasons above.

One family shows what a useful certificate looks like. An initial run of exactly r triangles means \(n=2^r q-1\) with q odd. The first r shortcuts are odd, and after j of them the value is \(3^j2^{r-j}q-1\). If the upper word is chosen in the residue class \(q\equiv3^{-r}\pmod{2^\ell}\), the ensuing even run deletes at least \(\ell\) singleton SCCs. For \(\ell\ge\lceil r\log_2(3/2)\rceil+2\), the resulting value is strictly below \(n/2\), since \(3^rq/2^\ell\le 2^{r-2}q\le n/2\). It therefore has fewer SCCs. These are explicit infinite classes for each r, including arbitrarily long initial growth runs. What remains is coverage of the other upper words, not verification that the finite rules implement the map.

Run `node replay.js` for the exact checks.
