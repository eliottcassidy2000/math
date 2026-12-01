# 161 to 343: the sevenfold pair needs two moves, even after recompilation

The earlier [four-state packet](../chanpak_7_23_49_four_state_20261201/README.md) found a 49-path tournament with two reversals to 23 and 47, but its induced extensions to 343 support neither sevenfold reversal. It left open a completely recompiled pair. The stronger conclusion is negative: **no 343-path tournament can reach 161 by one arc reversal or one vertex deletion**, even if no old vertices are prescribed. Moreover, **the exact move distance is two** between the fibres of 161 and 343, with the monotone route
\[
161 \xrightarrow{\{0,2\}}329\xrightarrow{\{1,6\}}343.
\]
Starting from the high endpoint, the nine outgoing bitmasks are \((326,164,504,499,483,449,386,257,2)\). Reverse pair \(\{1,6\}\) to get 329, then \(\{0,2\}\) to get 161. An independent literal spanning-path traversal checks the three counts.

## Why a small census proves the all-order result

A Hamiltonian path visits each component in the ordered strongly connected decomposition as one block, so path counts multiply over the components. Each nonsingleton strong component contains a triangle and thus has at least three paths by the [Grinberg–Stanley packing formula](https://arxiv.org/abs/2307.05569). At height \(343=7^3\), the [exclusion of height 7](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) forces a unique nonsingleton component. If the reversed edge went between components, all existing directed odd cycles and their disjoint packings would survive, and the height could not decrease. Singleton pads are neutral for reversals and deletions inside the strong core. A deleted singleton leaves 343 unchanged. In the direction 161 to 343 a deletion cannot increase height, by the same packing formula. Hence checking the 343 cores suffices for the one-move exclusion.

Every strong tournament of order at least four has a strong induced subtournament of order one less. Choose a maximal proper strong subset \(S\) containing a triangle. If at least two outsiders remain, a mixed outsider could be adjoined to enlarge \(S\) properly, violating maximality. Thus outsiders are each uniform toward \(S\), and strong connectivity requires an arc \(l\to u\) where \(l\) is dominated by \(S\) and \(u\) dominates \(S\). Then \(S\cup\{l,u\}\) is strong, so maximality makes it the whole tournament. Deleting any vertex of \(S\) leaves a strong board because the remaining vertices form three nonempty blocks in a directed cycle, \(S-\{s\}\to l\to u\to S-\{s\}\).

Consequently grow all strong boards of height at most 343 from the directed triangle, taking all mixed win masks on each representative. Discard heights over 343 by monotonicity, and do not grow past a board exactly at 343: a mixed newcomer lies in a triangle with the old strong subset (find a first win-to-loss edge on a return path through the old subset), which increases height. To canonicalize a child, encode its comparisons in each directed Hamiltonian-path order and keep the least mask on the nonconsecutive pairs. The adjacent pairs are automatically forward and the rest determine the labelled representative, so this is an exact isomorphism key.

For a base \(T\) and new win mask \(M\), the new height is \(H(T)+2\sum_{i\in M,\,j\notin M}W_{ij}\). Here \(W_{ij}\) sums \(H(T-V(Q))\) over directed paths \(Q\) from \(i\) to \(j\) on an even number of vertices. Closing \(Q\) through the newcomer forms one odd cycle, and the complementary pack is free. This is the existing weighted-cut calculation from the four-state packet. The replay independently checks each decoded representative's height by ordinary subset DP.

| Strong order | Classes with height ≤343 | Classes at height 343 | Those with a reversal to 329 | Those with a reversal or deletion to 161 |
|---:|---:|---:|---:|---:|
| 3 | 1 | 0 | 0 | 0 |
| 4 | 1 | 0 | 0 | 0 |
| 5 | 6 | 0 | 0 | 0 |
| 6 | 35 | 0 | 0 | 0 |
| 7 | 353 | 0 | 0 | 0 |
| 8 | 3017 | 12 | 0 | 0 |
| 9 | 2727 | 67 | 12 | 0 |
| 10 | 1236 | 16 | 0 | 0 |
| 11 | 260 | 8 | 0 | 0 |
| 12 | 0 | 0 | 0 | 0 |

The empty order-12 row excludes all larger strong cores by the deletion lemma. There are 103 strong classes at 343, and four successful ordered two-reversal histories through 329 on the canonical representatives. A two-reversal witness is not a uniform sevenfold switch, and this obstruction does not exclude an exact-coverage argument based on a different move alphabet.

## One two-flip route has two complementary 7-adic selectors

The displayed witness has a homogeneous chain on sites 3 and 4. This stays homogeneous in both marked flips, and site 2 is its only exterior in-neighbour. Replace the chain by any nonempty tournament with Hamiltonian count \(h\) and ordered nonempty two-path-cover count \(P_2\). Any spanning path has at most two runs through this module, since only a first run can lack an entering arc and all other runs must be entered from the same site 2. Therefore each of the three counts has the form \(c_1h+c_2P_2\). Exact singleton and two-chain tests give coefficients \((183,80),(175,77),(95,33)\) in the order high, middle, low. For a chain of length \(k\ge1\), this becomes
\[
U_k=80\cdot2^k+23,\qquad M_k=77\cdot2^k+21,\qquad L_k=33\cdot2^k+29.
\]
The differences \(U_k-M_k=3\cdot2^k+2\) and \(M_k-L_k=44\cdot2^k-8\) are positive, so the same two flips give a monotone route at every chain length.

Both outer heights are divisible by 7 exactly when \(k\equiv2\bmod3\), by the three residues of \(2^k\) mod 7. In that residue class \(M_k/7\equiv5\bmod7\). The identity
\[
33U_k-80L_k=-1561=-7\cdot223
\]
implies the two outer heights cannot both be divisible by 49. For \(k=2+3t\) the heights are \(320\cdot8^t+23\) and \(132\cdot8^t+29\). In each case the coefficient of \(8^t\) is a unit mod 7 and its required target is congruent to 1 mod 7. The powers of \(8=1+7\) run bijectively through the subgroup \(1+7\mathbb Z\bmod 7^j\) for \(t\bmod7^{j-1}\), by \(v_7(8^s-1)=1+v_7(s)\). So each outer height can be given any prescribed positive exact 7-adic valuation infinitely often, with the opposite height necessarily at exact valuation one when the prescribed valuation exceeds one. The first lifted exponent classes are \(k\equiv2\bmod21\) for \(U_k\) and \(k\equiv8\bmod21\) for \(L_k\); in either the middle still has valuation one. This separates tuning the 7-adic height of one endpoint from simultaneously tuning both, even when both marked flips are retained.

Replay: **c++ -O3 -std=c++17 chan343.cpp -o /tmp/chan343 && /tmp/chan343**.

