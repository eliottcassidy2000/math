# Even and odd tournament orders: the count metagraph with its ports left on

This continues the [two-hub constructor](chanpak_two_hub_constructor_20261209.md), [shared-root transfer](chanpak_overlap_transfer_two_switch_20261209.md), [cycle and order spectrum](chanpak_odd_cycle_order_spectrum_20261209.md), and [pointed metagraph](tournament_routed_observer_target_selective_20261209.md). “Even” means number of vertices; Hamiltonian-path counts are always odd. The companion [replay](../../04-computation/chanpak_parity_metagraph_replay_20261209.js) checks exact certificates and can rescan the large buckets with the `--full` option.

## 1. Split by genuine size, then quotient out exactly the free motion

For a tournament \(T\) let \(H(T)\) count directed Hamiltonian paths. Use two coordinates in the metagraph: columns are odd values \(q\), and rows are orders split into even and odd lanes. Keep orientations as fibers over cells. Horizontal edges reverse one comparison; vertical edges delete or add one vertex. An edge between cells means an edge exists between **some** representatives, not that any arriving representative can walk out along it.

**Zero-height vertical edges are exactly singleton-component padding.** By [Grinberg–Stanley](https://arxiv.org/abs/2307.05569),
\[
H(T)-H(T-v)=2\sum_{C\ni v \ {\rm odd\ cycle}}H(T-C).
\]
A directed cycle cannot cross strong components. In a nonsingleton strong component, each vertex \(v\) lies on a directed triangle: otherwise every in-neighbor of \(v\) would beat every out-neighbor, so \(v\) could not reach an in-neighbor. Thus deleting such a vertex strictly decreases \(H\), by at least two. Deleting a singleton component leaves \(H\) unchanged.

Consequently the connected components of the **equal-count vertical-only** graph, up to isomorphism, are indexed by the ordered list of nonsingleton strong components. If there are \(k\) such components, each state in the component is specified by a pad vector in \(\mathbb Z_{\ge0}^{k+1}\): one number of consecutive singletons in each gap. Each edit changes exactly one coordinate by one, and size parity alternates with the sum. Remove this Cartesian grid before asking which values intrinsically have both parities. Horizontal neutral flips need not be discarded; they can change the internal arrangement even when the height matches.

## 2. The parity distinction in the actual packing ledger

Let \(a_m(T)\) be the total weight \(2^{|P|}\) of odd-cycle packings occupying \(m\) sites. The parity of the number of rings is exactly the parity of \(m\), not of the ambient size unless they span. Define \(a_0=1\). Then:

| Occupied sites | First possible nonempty contribution | First informative modulus |
|---|---|---|
| odd \(m\) | one odd ring, weight 2 | \(a_m\equiv 2\,c_m\bmod 8\); the next allowed number of rings is 3 |
| positive even \(m\) | two disjoint odd rings, weight 4 | \(a_m\equiv4\cdot\#(\text{two rings on }m\text{ sites})\bmod16\); the next allowed number is 4 |

In particular an odd-order top layer can be occupied by one ring (including at order 5); the even-order top layer cannot, and starts with a **compatibility test** between rings (even order 4 cannot have a spanning odd-cycle packing at all). This is the exact parity distinction in the degree-two Moore dictionary. It is not a parity statement about *all* Hamiltonian cycles or about the arrows unused by a ring.

The complete size-aggregated deletion ledger \(B_k=\sum_{|S|=k}H(T[S])\) is exactly the binomial transform
\[
B_k=\sum_{m=0}^k\binom{n-m}{k-m}a_m.
\]
Indeed each fixed packing appears in precisely that many induced \(k\)-sets. The transform is triangular with unit diagonal, so recover every \(a_m\) without enumerating cycles. In particular
\(\sum_v(H-H(T-v))=\sum_m m a_m\ge3(H-1)\). A more pointed ledger is the vector of individual losses and their incidence with arcs. The unpointed transform cannot reconstruct it.

**Physical example.** Two strong seven-vertex tournaments have the same \(H=49\) and even the same entire \(a\)-ledger \((1,0,0,16,0,28,0,4)\). This is eight triangles, fourteen pentagons and two heptagons, with no packings of two disjoint odd cycles. Their one-deletion buckets are
\[
(3,9,17,23,25,25,25),\qquad (5,5,17,25,25,25,25).
\]
Use outgoing row masks \(10,116,121,114,97,65,1\) and \(18,108,121,113,98,65,1\). Both have the same total deletion sum 127, as required by the ledger, but only the first provides a direct deletion to 23. Its 23 deletion is strong (check by reachability); both the numeric obstruction and the actual arrangement are visible in the replay. Thus neither \((n,H)\) nor the entire unpointed odd-cycle profile is a strong metagraph quotient for vertical edits. Keeping the rooted contact is not optional once we intend to compose edits.

## 3. Exact parity-switch repairs across the first common cells

The full strong spectra for \(23\le q\le43\) are as in the previous note: \(23\) only even (order 6), \(35,39\) only odd (order 7), and \(25,27,29,31,33,37,41,43\) at **both**. These are global strong spectra in this range: [Busch's floor](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf#page=4) excludes order 8 or larger below 45; a spanning directed cycle normalizes the exact smaller enumeration.

For seven of the eight common values, an optimal parity switch uses a deletion and one compensating arc reversal. For \(41\) no such pair exists; **two** reversals suffice, and are necessary among paths using exactly one size change. All eight start and end at strong witnesses. The intermediate count after deletion is not required to stay at the target.

| Target | Intermediate count after a usable deletion | Minimum extra flips with one size change |
|---:|---:|---:|
| 25 | 15 | 1 |
| 27 | 17 | 1 |
| 29 | 15 | 1 |
| 31 | 9 | 1 |
| 33 | 19 | 1 |
| 37 | 19 | 1 |
| 41 | 9 (then 33) | 2 |
| 43 | 25 | 1 |

For \(41\), start at row masks \(58,116,121,114,96,64,1\); delete vertex 1, number surviving vertices in order from zero, then flip \(\{1,4\}\) and \(\{1,5\}\). The target masks are \(28,13,56,48,34,3\). The nonexistence of a one-flip bridge exhausts all strong order-seven boards containing the fixed spanning cycle, their seven deletions and every remaining arc. Reversing before deleting gives the same child as reversing afterwards if the arc survives, and does not change the child at all otherwise. A singleton pad cannot substitute for these repairs. The remaining positive examples are reproduced by the same search.

## 4. The two-hub buckets, read in separate lanes

Exhausting all contact words through order 14 gives distinct parity support, not counts of unlabeled objects:

| Targets | Both strong parities | Even only in the bank | Odd only in the bank | Neither |
|---|---:|---:|---:|---:|
| odd \(23\)–\(295\) | 127 | 5 | 5 | 0 |
| odd \(23\)–\(24,105\) | 12,032 | 5 | 5 | 0 |
| odd \(23\)–\(77,531\) | 38,745 | 5 | 5 | 0 |
| odd \(23\)–\(230,519\) | 63,094 | 52,150 | 5 | 0 |

The ten one-lane targets through 77,531 are exactly \(23,61,63,199,231\) in even and \(35,39,47,55,67\) in odd. The bank asserts only its own hits and misses; apart from the proven small global spectra, a miss here does not exclude general witnesses. The even lane contains the whole odd run \([69,230519]\); the odd lane contains \([233,77531]\); their longest common run is \([233,77531]\). Compare even orders 12 and 14 and odd orders 11 and 13 separately: the observed run starts and ends scale differently. This avoids mistaking a new frontier in one lane for coverage of the other.

The two-step transfer has diagonal scales \(0,1,4,9\), squares of the one-step scales. In the **strong-guarded** subfamily (first letter 3, last letter 0) the exact reachable row span and observable column span have dimension 20 for either prefix or suffix parity. The four corresponding Hankel ranks are all 17. The replay computes these by closing the initial vector or terminal covector under all two-letter transfers, separately with zero- and one-letter seeds, then using rational rank. Thus the parity clock here does not cause a smaller linear interface when restricted to one phase, even though the *integer images* differ. A same-parity induction would advance by two; the proposed odd intervals \([2^L+1,3^{L-1}]\) would overlap even along \(L,L+2\) from \(L\ge8\). Proving them for all lengths would therefore settle both strong parities eventually, a stronger statement than ordinary tail coverage.

## 5. Infinite overlap by matching only the necessary port

There is an exact composition making opposite-parity witnesses travel together. Mark a hub \(v\). Let \(L_+\) sum \(H((T-v)-P)\) over nonempty directed paths in \(T-v\) starting at a vertex beaten by \(v\); let \(L_-\) be the same sum with sign \((-1)^{|V(P)|}\). Append \(k\) transitive vertices beaten by the old non-hub vertices, all beating \(v\). This keeps the tournament strong if the old one is. The first append adds \(L_+-L_-\), doubles the unsigned open weight, and resets the signed open weight to zero. Later appends add the open weight and double it. Thus for \(k\ge1\)
\[
H_k=H+(2^k-1)L_+-L_- .
\]
For this continuation, matching just \((H,L_+,L_-)\) suffices; matching the full rooted profile is unnecessary. Here are three physical matches with \(v\) always the last vertex:

| \(H,L_+,L_-\) | Even-order masks | Odd-order masks | Common family, \(k\ge1\) |
|---|---|---|---|
| \(27,24,0\) | 30,52,56,50,32,1 | 58,124,121,112,96,64,1 | \(24\cdot2^k+3\) |
| \(29,30,0\) | 54,28,24,49,32,6 | 118,124,120,49,32,64,24 | \(30\cdot2^k-1\) |
| \(31,74,-12\) | 14,20,24,50,1,23 | 82,124,121,49,32,1,56 | \(74\cdot2^k-31\) |

The order stays one apart for the entire continuation; it is not a padded singleton. In particular \(30\cdot2^{3j+2}-1\) is divisible by 7 and has both strong parities, starting at 119. Primality of the cofactor is not asserted. This is an infinite exact parity bridge, though not a dense interval.

## 6. There is no size-parity obstruction at any fixed modulus, even with one hub

Strengthen the earlier all-moduli theorem to: **for every modulus \(m\), all odd residue classes are realized by strong one-hub tournaments at every sufficiently large fixed order**. Choose the dyadic and odd packages of the previous construction, with guards first bit 1 and last bit 0. Let \(n_0\) be the length of this base spine plus one hub. Add any demanded number of fixed zeros immediately after the initial 1. The initial and terminal guards remain valid. Every dyadic switch still has increment 2 in its dyadic modulus because all affected cross distances are at least as large. Every odd switch still has increment 1 in its odd modulus, because the two switched positions inside the same package are still separated by the same multiple of the order of 2. The new fixed zeros can change the initial residue only; solve for it again. This works for each \(n\ge n_0\), not just both parity classes attained at some unspecified sizes. It draws a clean line between genuine parity structure at the top packing layer and a putative congruence obstruction to a parity-specific covering theorem.
