# Move the protected port: a crossed Paley fibre lift and a three-edit seven lane

2026-11-30. **PROVED with exact finite host certificates.** The universal operation below works for arbitrary nonempty payload tournaments. The three-edit lane gives explicit values \(7p\) when the quotient is prime; neither prime infinitude on this lane nor full Chan–Pak coverage is claimed.

## 1. The history routes and the design decision

The [previous result](../presentation_to_path_matching_guard_20261130/README.md) rules out replacing Paley7 by one tournament at **its old port** while preserving the normalized read in every two-visit exterior. We do not retest that failure. The construction changes which part of the graph gets reused.

| Archived source | What moved into the construction | What did not |
|---|---|---|
| [May lonely runner first doubling](../../../07-reflections/lrc-tournament-first-doubling-seam-s453.md) | Preserve the witness on a chosen sheet; allow everything outside it to change. Here that sheet is the payload's ordered run list, not the seven marked vertices. | No lonely-runner covering claim. |
| [June history miner, topology/path cuts and quotient guards](../repo_history_niche_topic_miner_codex_20260629.out) | The seam cuts define the correct interface; record ordered runs before collapsing the rest of the history. | Equal path counts are not an isomorphism or identification of all tiling wires. |
| [October Zeckendorf guard](../zeckendorf_guard_automaton_20261003.md) | Compare both retained registers, not a sequence of isolated scalar matches. Here the two registers are \(H\) and the named-two-slot path count. | No Fibonacci carry rule on tournament vertices. |
| [October 105 archive](../number_105_mechanism_atlas_20261018q.md) and [its March and June threads](../../../07-reflections/seven-twenty-one-forty-two.md) | Treat 105 as a typed measurement and insist that the second coordinate match too. The host below needs exactly \((105,87)\), not an arbitrary height-105 tournament. | \(105=7\cdot15\) by itself predicts neither the host nor its path count. |
| [November Moore routing](../moore57_thirteen_20261125/README.md) and [golden triangle incidence archive](../five_core_web_20261111/history/INCIDENCE_AND_HISTORY.md) | Count disjoint routes rather than raw arrow incidence. The crossing matching gives the guard while the ordered cover gives the count. | No assumption about, or existence result for, the degree-57 graph. |
| [November exact response transport](../center_126_new_interface_20261116/README.md) | Keep the coefficient of the growing part and alter only the other coefficient. This produces the same three physical edits at every expansion. | No claim of a one-arc flip. |

The synthesis is: **change the exterior, hold the payload fixed, and match the coefficients reader-by-reader.** The matrix of the old construction has two inputs. The local no-go only blocks replacement in one of those two inputs; the other one can be kept and reused in a different graph.

## 2. Crossed lift, valid for every payload

Write \(h=H(O)\) and \(P=P_O(2)\), where \(P_O(2)\) counts two named path slots, either slot allowed empty. Then \(c_2(O)=P-2h\) counts ordered covers with both slots nonempty. For Paley7 \(B\), put \(T=C_3[B,O,1]\), with the cycle going from \(B\) to \(O\) to the singleton and back to \(B\).

If \(u=H(B)\) and \(v=c_2(B)\), each of the two modules can be used at most twice. At the skeleton level there are three possibilities when each is used once and one possibility for each of the other combinations of one or two runs. More explicitly the three ordinary block orders are the cyclic shifts of \(B,O,1\); the other words are \(B,O,1,B\), \(O,1,B,O\), and \(B,O,1,B,O\). Thus
\[
 H(T)=(3u+v)h+(u+v)c_2(O).
\]
For Paley7 the independently replayed ordinary profile is \(u=189,\ v=1638\), and the affine group has order 21. Therefore
\[
 \frac{H(T)}{21}=105h+87c_2(O)=87P-69h.
\]
The division can also be made on the sets being counted: the group on \(B\) freely permutes the path addresses after the \(O\) run list is fixed.

An ordinary rooted eight-vertex tournament \(F\), with outgoing adjacency bitmasks
\[
 (210,124,249,241,224,193,128,2)
\]
and root 7, has \((H(F),H(F[7\leftarrow \mathrm{Tr}_2]))=(105,279)\). The root beats only vertex 1, so each nonempty segment between successive root-module visits must use that vertex; this guarantees at most two visits for **arbitrary** nonempty \(O\). The two test counts read off the first two coefficients: the transitive pair has \(c_1=1,c_2=2\), giving \((105,(279-105)/2)=(105,87)\). Therefore
\[
 \boxed{H(F[7\leftarrow O])=H(C_3[B,O,1])/21}
\]
for every payload \(O\). This changes the external structure and treats the entire payload \(O\) as the retained port. It does not realize the normalized Paley profile as an intact module.

There is even a set-level lift: group the paths on each side by the full ordered run list on \(O\), a group-invariant label on the left. Each fixed run list has equally many external addresses after division, so taking the rank of that address in any fixed order gives an explicit bijection from Paley-group path orbits to ordinary paths preserving the entire \(O\) run list. This does not impose an edge-preserving map on the two entire tournaments.

### When it lifts the entire presentation count

A proper module of \(C_3[B,O,1]\) cannot meet two of the three blocks: meeting two forces every vertex in the third into the module, and then every remaining vertex sees two of its sites oppositely. Thus the three top blocks are the maximal proper modules. Automorphisms can only rotate their cyclic order, and their sizes are not all equal, so each block is fixed. The full group has size \(21|\operatorname{Aut}(O)|\). In particular for rigid \(O\) the boxed identity lifts the full presentation count.

More generally, replace any directed triangle factor of an ordered-join payload by a transitive pair and any regular five-tournament factor by a triangle followed by a singleton; leave other rigid factors unchanged. The [two-visit replacement table](../presentation_to_path_matching_guard_20261130/README.md) gives equality of \(h\) and \(P\) **after division by the factor's group order**. Both coordinates multiply under ordered join, as do group orders. The adjusted payload \(O'\) then satisfies
\[
H(F[7\leftarrow O'])=\nu(C_3[B,O,1]).
\]
This gives an actual presentation-to-path construction for an unbounded family of strong symmetry-bearing tournaments, including payloads that are not rigid. With other payload automorphisms the boxed identity still removes the Paley factor, but not necessarily the remainder.

## 3. Keep the slope, pay four paths, enter the seven lane

On the same fixed host, reverse the three arcs on \(\{0,2\},\{0,5\},\{2,4\}\). The resulting \(F'\) has rows
\[
 (246,124,232,241,228,192,128,2)
\]
and its root and contacts are unchanged. Its one-site and two-site tests give \(101,275\); hence its two coefficients are \(101,87\). For every nonempty \(O\),
\[
 H(F'[7\leftarrow O])=87P-73h,\qquad
 H(F[7\leftarrow O])-H(F'[7\leftarrow O])=4h.
\]
The Paley division always lands on a multiple of three; it cannot supply an outstanding prime or \(7p\) by itself. The repair lands at \(-h\bmod3\), and at \(3(P-h)\bmod7\). If \(O=\mathrm{Tr}_{3j}\) then \(P=8^j,\ h=1\), so all repaired heights lie on the exact lane
\[
 87\cdot8^j-73=7p_j,\qquad j\ge1.
\]
For \(j=1,3,5\) the quotients are the verified primes \(89,6353,407249\). At \(j=2,4\) the quotients are composite. The witness at each index has \(3j+7\) vertices and all three reversals stay on the same exterior sites. An absolute target \(7p\) on the unrestricted-payload branch would need the concrete two-register witness
\[
 h\equiv44p\pmod{87},\qquad
 P=(7p+73h)/87,\qquad
 h\le7p/101.
\]
The bound uses \(P\ge2h\), one choice of occupied slot per whole path. This is a smaller-count inverse with a compulsory exact second register, not a residue-only selector. The chain examples satisfy it but are sparse.

## 4. The other seven-sector diagnostic

For the carousel \((u,v)=(175,1638)\), the same crossed calculation after division by 7 gives the target rooted coefficients
\[
 (a_1,a_2)=(309,259),\qquad\text{equivalently}\quad
 H(Q)=309,\quad H(Q[q\leftarrow\mathrm{Tr}_2])=827
\]
with a two-visit guard. This is an exact test for an alternative host, not a claimed host. No guarded host with both coordinates was found in the order-eight search or in the larger sampled searches. The Paley result is already a positive instance of the mechanism even with that second profile unresolved.

## Replay

Run python3 replay.py or python3 -O replay.py. The code checks the two local coefficients by ordinary subset DP, independently checks the Paley and carousel path and cover counts, compares substitutions directly on thirteen literal payloads, and checks the five displayed prime-lane arithmetic cases. The symbolic path-skeleton proof, not extrapolation of the table, handles all payloads. The exploratory host discovery scan is retained as search8.py; it only covers rooted isomorphism representatives obtained from ordinary Hamilton paths and tests the exact two-visit guard.
