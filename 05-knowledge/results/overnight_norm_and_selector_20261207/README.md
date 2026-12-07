# Overnight synthesis: moving witnesses and exact carries

December 7, 2026. The [Pell pass](NORM-ADDRESS-SIEVE.md) reduced the third circle's exact norm question to a moving prime-index sieve and proved density zero for its successful indices. The [tournament pass](APEX-ORDINAL-PORTS.md) identified four necessary and sufficient response coordinates for port-neutral changes under all ordinal exteriors, built physical coprime switches, and showed why stacking a fixed bank of factors locks the residue. This final pass adds an exact carry criterion and a physical signed cancellation.

## 1. What it takes to fill an actual interval

In the shared-apex ordinal model, fix the physical layout (including its guards), a baseline, and pairwise coprime active ordinary block counts \(b_i>1\). Write \(P=\prod b_i,\ w_i=P/b_i\), and let \(D_i\) be the finite set of local half-count changes from the baseline in a *single* four-port fibre of block \(i\). The attainable global half-shifts are \(\sum w_i D_i\). Assume for this theorem that \(D_i\subseteq[-b_i+1,b_i-1]\). Then
\[
 [-P+1,P-1]\subseteq\sum_i w_iD_i
 \quad\Longleftrightarrow\quad
 D_i=[-b_i+1,b_i-1]\quad\text{for every }i.
\]
Here intervals mean integer intervals. This is equivalence for the fixed centered box, not a necessary condition for every shorter or shifted window.

For sufficiency, write the unique mixed-radix residues \(t_i\in[0,b_i-1]\) with \(w_it_i\equiv r\bmod b_i\). Put \(S=\sum w_it_i\) and let \(j\) count the nonzero \(t_i\). For each such digit one may choose \(t_i\) or \(t_i-b_i\), independently, so the attainable lifts of that residue are \(S-jP,S-(j-1)P,\dots,S\). They bracket zero because \(0\le S\le jP\). Their progression contains every representative \(r\) with \(|r|<P\), since its most negative term is negative if \(j>0\) and its most positive term is then positive. If \(j=0\), only 0 is available; in particular the two endpoints \(\pm P\) are missing. For necessity, take the single-coordinate residues represented by \(w_it\) and \(w_it-P\) for \(1\le t<b_i\). All other coordinates have residue zero and, under the size bound, are truly zero. Thus both \(t\) and \(t-b_i\) must be available in \(D_i\); the target 0 forces the zero digits.

In general finite fibres one can still keep a true carry register. For a specified target \(r\), compute its \(t_i\) as above. The exact test is
\[
 (r-S)/P\in \sum_i \{k\in\mathbb Z:t_i+b_i k\in D_i\}.
\]
This separates a local admissibility check from an absolute carry test. A sparse fibre may fail the latter even if all local digits exist. This is the precise analogue of the Catalan-type cube gate and of keeping a prime's rank and multiplicity separately in the Pell sieve: recording the trigger is not the same as supplying its exact correction. The lemma does not supply such thick physical fibres.

## 2. A repeatable cancellation using two physical blocks

A different route avoids requiring thick local fibres at the outset. Use the following actual circulant blocks and outward apex masks. Bits are again zero-based.

| Ordinary \(b_i\) | Outgoing masks of the block | Apex mask (before → after) | Common \((L_0,L_1,R_0,R_1)\) | Local \(H(B_i+a)\) |
|---:|---|---|---|---|
| 175 | 112,97,67,7,14,28,56 | \(5\to3\) | 234,284,585,710 | \(559\to561\) |
| 93467 | 1736,1425,803,1606,1165,283,566,1132,217,434,868 | \(31\to295\) | 358545,401030,430254,481236 | \(522505\to521437\) |

Assemble an ordinal remainder with a leading singleton beaten by the shared apex, then the two blocks, then a terminal singleton beating the apex. The larger block has signed half-step \(-534\) while the smaller has \(+1\). Their exact simultaneous half-shift is
\[
 93467-534\cdot175=17.
\]
The four absolute counts (none, second only, first only, both) are \(7109073575,7108886675,7109260509,7109073609\). Both apex endpoint counts are \(16356725\). These numbers were verified by a direct partition at the apex, independently of the odd-cycle port formula: in each ordinal block partition its vertices between the before-apex and after-apex paths and count their ends/starts by subset DP. Each path is a concatenation in block order. Track whether the before path is empty or has a legal/illegal end, and analogously whether the after path is empty or has a legal/illegal start. A new nonempty before segment overrides its end; a new after segment sets its start only if the accumulated path is empty. This reproduces all four counts exactly.

This is an infinite physical \(+34\) family, with strongness and both apex endpoint counts preserved. Replace the leading singleton with a transitive \(k\)-vertex guard entirely beaten by the apex, \(k\ge1\). Let \(R=5440971501\) denote the total right-port sum of the unchanged-length tail (the two marked blocks followed by the terminal singleton), the same in all four settings. To calculate it from the known ports, if \(J_i=\sum_{S\subseteq B_i}H(S)H(B_i\setminus S)\), then
\[
 R=(R_{1,0}+R_{1,1})b_2+J_1(R_{2,0}+R_{2,1})+J_1J_2,\qquad
 (J_1,J_2)=(1988,1764532).
\]
The last two numbers follow by transitivity from the total left-port entry per marked vertex, summed over all vertices and then including the empty subset. A path from the leading guard to the tail may select \(2^{k-1}\) odd subsets of the guard or \(2^{k-1}-1\) nonempty even subsets, so the exact start values for the modest simultaneous jump are
\[
 H_k=7109073575+(2^k-2)R,\qquad H'_k=H_k+34.
\]
The count progression grows rapidly; it does not approximate arbitrary odd centers closely. The striking part is the signed cancellation of \(186934\) against \(186900\) without losing continuation.

The next targets are concrete. For two blocks, find a physical signed solution to \(b_2d_1+b_1d_2=1\) in actual four-port fibres, or find three blocks with counts \(b,2b-1,2b+1\) each admitting a local unit half-step: setting the latter two positive and the first negative produces the exact half-shift \(b(2b-1)+b(2b+1)-(2b-1)(2b+1)=1\). Neither this triple nor the universal baseline placement is established here. Chan–Pak remains open in this work.

## Verified checkpoints

- [Two norm exclusions and finite-prime escape](TRACE-NORMS.md).
- [Dyadic success in the third plane and the exact obstruction at 239](MACHIN-239-AND-DYADIC-NORMS.md).
- [Prime-index reduction and density-zero sieve](NORM-ADDRESS-SIEVE.md).
- [Exact four ports and coprime physical switches](APEX-ORDINAL-PORTS.md).
