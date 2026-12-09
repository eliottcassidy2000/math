# Collatz packets in count-neutral tournaments

A certificate need not label one vertex per natural number, or store every intermediate height. The source and target of a packet are **arithmetic progressions**, and a one-bit tournament switch can record the packet without changing any Hamiltonian count seen through a uniform boundary. This extends [dyadic-phase stopping](collatz_stopping_phase_subtree_20261209.md), [the height budget and carry envelope](collatz_tensor_resolution_and_height_budget_20261209.md), [the routed observer](tournament_routed_observer_target_selective_20261209.md), [triangle repair](tournament_cube_routing_and_triangle_flux_20261209.md), [the two-hub Chan–Pak bank](chanpak_two_hub_constructor_20261209.md), and [the 8–9 square-sum clock](square_sum_15_eight_phase_clock_and_two_pell_closures_20261209.md). [Exact JS replay](../../04-computation/collatz_count_neutral_packet_replay_20261209.js).

## 1. A half-slope packet has at most one live micro exception

Use \(T(x)=x/2\) for even \(x\), \((3x+1)/2\) for odd \(x\). In a fixed parity prefix let \(o_i\) be the odd count through \(i\) steps, \(L_i=3^{o_i}/2^i\). On its positive cylinder,
\[
 T^j(n)=L_j\left(n+\sum_{\substack{0\le i<j\\T^i(n)\ {\rm odd}}}\frac{1}{3L_i}\right).
\]
Each odd step adds \(1/2\) after applying the slope \(3/2\); dividing by the accumulated slope gives the term displayed. This keeps order-sensitive carry instead of treating affine intercept as an uncontrolled error.

Stop at the **first** \(j\) with \(L_j<1/2\). Every earlier \(L_i\ge1/2\), so
\[
 T^j(n)<\frac n2+\frac{o_j}{3}.
\]
Thus \(3n\ge2o_j\) already guarantees strict descent. More generally, for first \(L_j<\rho<1\), the same proof gives \(T^j(n)<\rho n+o_j/3\). The half packet also gives \(T^j(n)<2n/3\) whenever \(n\ge2o_j\). These are sufficient tests; the exact test uses the integral affine intercept. The bound is different from identifying the first coefficient stopping time with the first actual descent.

As in [Terras's remainder representation](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers), every \(j\)-letter word fixes a unique residue \(r\bmod2^j\). The terminal word admits at most one positive seed with \(3n<2o_j\), since \(2o_j/3\le 2j/3<2^j\); if present it must be its least positive representative. At depth \(J\) the exceptional micro candidates from **all** terminal cylinders lie below \(2\log_3(2)(J-1)/3\), since \(3^{o_j}<2^{j-1}\). One table for the small seeds therefore supplies all the fallback answers; there is no need to enlarge every cylinder certificate.

The first-half terminal words of length \(j\) all have a final even step and the same possible odd count: it is the integer, if any, in \([(j-2)\log_3(2),(j-1)\log_3(2))\). This follows by comparing \(L_{j-1}\ge1/2>L_j\). Whether such a count occurs in a word also requires the earlier prefix barriers. A two-integer dynamic program in \((i,o_i)\) counts completions and ranks/unranks these words lexicographically; it needs \(O(j^2)\) states. Store the horizon and only \(\lceil\log_2 B_j\rceil\) rank bits, where \(B_j\) is the exact number of terminal words at that horizon. In the depth-65 book there are 12,178,940,876,552,944 words; the 27 packet has zero-based rank 5,672,627,306,124,076 and takes 54 rank bits instead of 65 raw parity slots (given the horizon). For a stand-alone version use a self-delimiting horizon header of \(O(\log j)\) bits, or send the horizon out of band. Trivial drops such as \(n\mapsto n/2\) may use a fixed short certificate instead.

## 2. The gluing rule: ask the next packet for exactly its live low bits

A word is the progression map
\[
 (r+2^jt)\longmapsto(s+3^{o_j}t), \qquad s=T^j(r).
\]
The 0 representative is legitimate arithmetic (a positive lift is used for descent). Appending a parity bit requires only choosing one new bit of \(t\): \(3^{o_j}\) is odd, so the two options flip the parity of the endpoint. For a whole next packet with source \(r'\bmod2^{j'}\), read
\[
 t_0\equiv 3^{-o_j}(r'-s)\pmod{2^{j'}}.
\]
Set \(t=t_0+2^{j'}t_1\). The composite has source \(r+2^jt_0\bmod 2^{j+j'}\), destination base \(T^{j'}(s+3^{o_j}t_0)\), and destination stride \(3^{o_j+o_{j'}}\). This is exact substitution, independent of how packets are bracketed. Actual descent certificates compose by attaching a certificate for the lower endpoint; the compressed affine chart alone does not license descending where its guard fails. Different seeds can reference the same tail certificate as soon as their endpoints coincide.

For 27, the replay gives packets \(27\to10\to4\to1\) with \((j,o)=(65,40),(3,1),(2,0)\). Storing the first word certifies every positive seed \(27+2^{65}t\) with endpoint \(10+3^{40}t\), not just 27. The charts do not assert that all those endpoints are already certified.

There is an effective scale bound on what is left: in any full dyadic block of \(2^J\) consecutive seeds, the surviving prefixes (no terminal half packet by \(J\)) number at most
\[
 \sum_{o\ge \lceil(J-1)\log_3 2\rceil}\binom Jo=O\!\left(2^{J H_2(\log_3 2)}/\sqrt J\right).
\]
The first inequality just uses \(L_J\ge1/2\); Stirling and the geometric upper-tail ratio give the second. Here \(H_2(\log_3 2)=0.9499555\ldots\). This bounds non-descent through that horizon after including the small-core table. Depth 16 has 1,540 terminal cylinders, covering 58,431 residues, leaving 7,105 in the genuine prefix survivor tree (the one flagged micro candidate is the base seed 1). Direct replay separately verifies that all seeds \(2\) through \(65,536\) do descend at their first half packet; the largest observed horizon is 154, first attained at 60,975. These are finite tests, not a uniform height bound. A sufficient universal next target is \(j-1\le 3n/(2\log_3 2)\) for the first half crossing on all sufficiently large positive seeds, together with a base check. Its role is exact: \(o_j<(j-1)\log_3 2\), so the linear carry budget then forces descent.

## 3. Two five-vertex registers seen identically from outside

For a tournament \(M\) let
\[
 C_M(k)=\sum_{f:V(M)\to[k]}\prod_{i=1}^{k}H(M[f^{-1}(i)]),
 \quad H(\varnothing)=1.
\]
This counts assignments to \(k\) ordered path runs, with empty runs permitted. Write \(P_M(i)\) for the analogous count when all \(i\) runs are nonempty, so \(C_M(k)=\sum_i\binom{k}{i}P_M(i)\). Equality of \(C\) means equality of all the \(P\)'s. In a surrounding tournament whose outside vertices each beat every vertex of \(M\), or lose to every vertex of \(M\), split any Hamiltonian path into outside vertices and maximal nonempty \(M\)-runs. For each fixed outside arrangement with \(i\) genuine slots, its extensions are counted by \(P_M(i)\); cross-edge legality is independent of which member of \(M\) is at the slot boundary. Hence substituting two modules with the same \(C\) preserves \(H\) in **every** such context. This applies repeatedly to disjoint modules. It does not apply to a probe pinned to an internal vertex.

More explicitly, the [odd-cycle expansion](https://arxiv.org/abs/2307.05569) gives
\[
 C_M(k)=\sum_{\mathcal C}2^{|\mathcal C|}
 k^{|V(M)|-\sum_{C\in\mathcal C}(|C|-1)},
\]
summing over unordered vertex-disjoint directed odd-cycle packs. For any particular pack each cycle must be monochromatic; its residual uncovered vertices choose their colors independently. For an ordered sum \(M_1\to M_2\) every color path traverses the components in order, and \(C_{M_1\to M_2}=C_{M_1}C_{M_2}\).

The following **strong, nonisomorphic** tournaments differ by exactly the edge \(0\leftrightarrow2\). Lists give the outgoing neighbors, in vertex order 0 through 4:
\[
\begin{array}{c|ccccc}
0\text{-register}&\{4\}&\{0\}&\{0,1\}&\{0,1,2\}&\{1,2,3\}\\
1\text{-register}&\{2,4\}&\{0\}&\{1\}&\{0,1,2\}&\{1,2,3\}
\end{array}
\]
Both have degrees \((1,1,2,3,3)\). To distinguish them use the **score-two vertex**: in the first it beats both degree-one vertices, in the second it beats exactly one. Both have three directed triangles and exactly one directed 5-cycle, verified in the replay (or by enumerating cycles once from their least vertex). Their common polynomial is \(k^5+6k^3+2k\); \(H=9,\ C(2)=84\). No smaller pair fits this *strong nonisomorphic equal-order* carrier criterion: orders 3 and 4 each have a unique strong tournament up to isomorphism, and orders 1 and 2 provide no pair. This is a concrete payload at the first possible size for this design, not a general optimal-density theorem.

For a string of \(\ell\) register bits, arrange the modules in the bit order to form \(M\), and add two connectors \(a\to M\to b\to a\). Closing this way makes the whole tournament strong. If the connecting arc \(b\to a\) is unused, a path is \(a,M,b\), counted by \(H(M)\). If it is used, the path is \(M_1,b,a,M_2\), counted by all two-color assignments, \(C_M(2)\). Thus the \(2^\ell\) different bit strings all give
\[
 n=5\ell+2,\qquad H=9^\ell+84^\ell.
\]
They are nonisomorphic because \(a,b\) are the unique vertices of outdegrees \(n-2,1\), and after removing them the ordered strong components recover the bits. A transitive padding of \(p\) singleton components *inside* \(M\) changes the count in a controlled way: \(H=9^\ell+2^p84^\ell\). Keep anchors marked if padding compromises their unique degrees. The length can be inferred from order in the unpadded case, and there is no payload before order seven with these unpadded strong connectors. Concrete charts: the one-bit orders 7, 8, 9 give counts 93, 177, 345; the two-bit order 15 with three singleton components gives count 56,529. These examples were checked by direct endpoint subset DP.

This gives a way to decorate an existing Chan–Pak witness **provided** it has uniform modules of these types: all independent payload flips leave its exact \(q\) unchanged. In the two-hub bank, use the \(P_M(i)\) coefficients to substitute a neutral register wherever the outside rows agree uniformly on its five sites. A marked nonuniform exit needs its own response coefficient, not an assertion of neutrality. The closed family gives sparse exact ordinates, not all large odd ordinates. The direct next enumeration is to match transfer-polynomial classes against large banks of realizable \(q\)'s and measure neutral capacity by \(q\), rather than merely tabulating unpointed counts.

## 4. The exact 8–9 voltage connection

The [square-sum path at order 15](square_sum_15_eight_phase_clock_and_two_pell_closures_20261209.md) moves by \(+7\) or \(-9\) on its eight phase sites. The two moves agree modulo 8, yet their difference \(16\) is nonzero modulo 7. On a Collatz packet's quotient coordinate, hold \(t\bmod8\) fixed but retain \(t\bmod56\). Changing \(t\) to \(t+8\) changes the next value by \(8\cdot3^o\): invisible modulo 8 and of order seven modulo 56. Consequently, over each of the eight coarse phases all seven output sheets occur exactly once. The shift seen modulo 7 depends on \(o\bmod6\), through the unit \(3^o\). For the 27 chart the step on the seven sheets is \(+4\bmod7\); its seven lifts read \(10,42,18,50,26,2,34\bmod56\). This is a genuine common finite affine rule, not a claim that the 56 addresses form a legal square-sum path or control the orbit of any particular positive seed.

The physical closure has a second exact matching feature. Write \(R_s(x)=s-x\). The earliest closure \(8\to41\to40\to9\) uses square labels \(49,81,49\). In both Pell rails, \(R_{A^2}R_{B^2}R_{A^2}=R_{2A^2-B^2}=R_{17}\), no matter which internal heights the rail uses. The macro transport thus forgets the interior exactly, while the micro certificate stores it to verify that every intermediate vertex is positive, fresh and legal. For Collatz the role of that check is played by the terminal affine guard and the shared exceptional-seed table; for Chan–Pak the independent exterior invariant is \(C_M\). Keeping these separate is what lets a certificate be useful without altering the count it is attached to.
