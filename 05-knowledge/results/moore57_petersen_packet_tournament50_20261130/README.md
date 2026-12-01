# A 50-vertex tournament host for a new degree-57 Moore quotient

**Built:** a literal tournament on 50 vertices, which decodes an exact 50-address equitable *quotient candidate*, with 65 sites per address. Also built a 650-site partial block containing 4,550 actual edges and no triangles or squares. **Not built:** a full 3,250-site Moore lift. The new quotient passes every entry of the integer quotient identity, unlike the earlier freely translated address charts.

## 1. Five ten-vertex tournaments encode the 50 addresses

Label ten sites by the two-subsets of five symbols in lexicographic order. Orient the ordered tournament forward except on disjoint pairs of two-subsets, which are reversed. Call the result Q. Take an ordered join of five copies of Q: all arrows between copies point forward. The JSON file gives the actual host; the decoder also works after arbitrary relabeling.

Q is strong, as checked by reachability. Its local scores in the displayed order are 6,5,4,3,6,5,4,5,4,3. The two score blocks of size two are fixed pointwise by any automorphism (a tournament has odd-order automorphism group, since an involution swaps an arrow). Directions toward those four anchors then distinguish the three vertices in each remaining score block. So each copy is rigid and admits a unique identification with the specified Q; the five copies are the strong components. No arbitrary labelling of an unlabelled host is needed to read its Petersen supports.

Decode neighbor counts B from the host as follows: the diagonal is 2; addresses in different copies have valency 1; within a copy the reversed pairs have valency 5 and the forward pairs have valency 0, relative to the recovered lexicographic order. Let P denote Petersen adjacency. Within a copy the block is 2I+5P, and each off-copy block is all ones. It has row sum 17+40=57. Since the Petersen graph satisfies P²+P=2I+J, the diagonal blocks of B²+B are
$$
(2I+5P)^2+(2I+5P)+40J=6I+25(P^2+P)+40J=56I+65J.
$$
Each off-copy block is (17+17+30+1)J=65J. Thus the quotient passes the exact Moore equation B²+B=56I+65J. Five ten-packets with diagonal 2, internal valencies 0/5 and external valency 1 would in fact *force* Petersen in each packet, by the same block identity read in reverse. This is an address construction, not an assertion about any automorphism of a lift. It sidesteps the [regular-address obstruction](../120_symmetry_and_fifty_moore_addresses_20261130/README.md) rather than contradicting it. The [Hoffman–Singleton construction of order 50](https://doi.org/10.37236/1830) gives the useful precedent for separating coordinate types and actual contacts.

## 2. What a site lift must build

Each packet is a 650-site internal graph R_g of degree 17: each 65-site address induces a 2-regular graph, and each Petersen edge carries a 5-regular bipartite interface between the two address fibres. Every interface to any address in a different packet is a perfect matching. No neighbourhood lists can be replaced by the single values of B.

For two sites in the **same** address, no external packet can contribute a common neighbor: every external site has just one contact into the address. Accordingly the internal 2-regular graph and the three 5-regular interfaces must cover the pairs exactly once, except direct internal edges. At any one site the accounting is
$$
2\text{ direct}+2\text{ internal two-step}+3\cdot5\cdot4=64.
$$
Distinct routes must not collide. Across two **different** addresses in a packet, the number of targets reached from a fixed site internally in one or two steps is exactly 25 if the packet has girth at least five: for Petersen-adjacent addresses it is 5 direct plus 10 through each end; for nonadjacent addresses it is 25 through their unique intermediate address.

Consequently, letting D_g=16I+J−R_g−R_g², the remaining off-diagonal pairs of sites inside packet g form a Boolean graph, with no edges within an address and valency 40 into every other address. It must decompose into **40 parallel classes of transversal ten-cliques**. An external address supplies a parallel class: its 65 sites each choose one contact per internal address, so the 65 cliques partition all 650 sites. This must happen simultaneously in all five packets, using reciprocal matchings, not separately chosen clique covers. For K_gh denoting the 650-by-650 cross adjacency, the essential constraints are
$$
D_g=\sum_{h\ne g}(K_{gh}K_{gh}^{\mathsf T}-10I),\qquad
K_{gh}+R_gK_{gh}+K_{gh}R_h+\sum_{k\notin\{g,h\}}K_{gk}K_{kh}=J .
$$
These are exactly the diagonal and off-diagonal block tests for the Moore equation, with K_hg=K_ghᵀ and every address-to-address K-subblock a permutation matrix. They give a precise lift target without an assertion that the clique resolutions exist.

## 3. Why the natural affine lift fails before any external matches

In a common Z/65 chart, give an address internal edges x↔x±s. Permit the whole five-band interface on any Petersen edge i,j to have arbitrary unit slope y=a x+d, where d ranges in a five-set S. A necessary saturated same-address profile has three disjoint ten-element masks of unordered difference classes {±d} from the three interface supports, exhausting the 32 classes except ±s and ±2s. A support must have ten distinct difference classes, or it itself creates a square. Unit rescalings chosen independently at the addresses normalize s to 1, 5 or 13.

**Exhaustive finite result:** there are respectively 8, 4, 2 possible unordered triples of support masks for these normalized steps. To validate a seam, the masks must map by multiplication by a from the left address to the right. The step classes at its ends must differ after transport, or the two internal detours are identical. Also the right-hand support difference mask cannot contain t+as or t−as: any such overlap creates the two-detour square. The two individual step exclusions already follow from the two profiles. The exact census has 72 directed compatible seam types (slopes modulo sign), and every one crosses between the *two distinct* step-13 profiles. Hence a fully affine block would 2-color Petersen, impossible. This is stronger than a symmetry obstruction on the whole 3,250-site lift: slopes are arbitrary units, no deck action on the full graph is assumed, and the contradiction occurs in one packet. Removing a defective address whenever its internal contacts are noncyclic or an incident interface is nonaffine leaves a bipartite induced subgraph of Petersen. At least three addresses per packet must therefore be defective (the verifier checks the vertex-deletion bound).

For the census, translate each candidate support to contain 0, try all four additional sites, and keep one representative per ten-bit difference mask. There are 27,596 such masks. For each step, pair disjoint masks and check membership of their 30-bit complement. No search over 3,250-site boards is used in this obstruction.

## 4. Actual 650-site contact panel, and why three local patches are insufficient

Choose the Petersen cut that places the four labels containing symbol 0 on one side and the other six on the other. The cut has 12 edges, the maximum in Petersen. Use step 13 at the four addresses and step 26 at the six. Properly 3-edge-color the retained bipartite network and use the three supports below for its three colors, in translation interfaces:
```
0 2 5 42 61
0 8 20 38 49
0 1 15 22 32
```
This builds 650 sites with 4,550 edges: 260 sites already have all 17 internal neighbors and the other 390 have 12. All site pairs pass the girth-five check. The omissions are precisely (4,9), (5,8), (6,7), using zero-based lexicographic addresses. These are actual partial contacts, not a rolled-up degree vector.

**No one of those three missing interfaces can be filled even by an arbitrary nonaffine 5-regular bipartite graph while keeping all built contacts.** Each of its endpoints has one unused difference mask. Every new five-neighbor set in one endpoint must form a 5-clique in the unused-distance graph there. Moreover these blocks must cover every edge of the unused-distance graph exactly once, by the 64-route identity. For each of the three masks the verifier enumerates the 5-cliques: they are precisely the 130 translates of S and −S, in two disjoint orbits. Each unused pair lies in one clique of each orbit, and the graph joining candidate cliques that compete for a pair is connected and bipartite. An exact cover must therefore take one whole orbit. Thus the right vertex y is matched to a translate S+g(y), with a fixed sign on S and g a bijection of the 65 sites.

The common-neighbor graph on the right forces g to be an isomorphism between the two unused-distance graphs. Their origin-fixed automorphisms and inter-mask multipliers are checked separately: each isomorphism, after subtracting g(0), is multiplication by a unit congruent to ±1 mod 5. In particular it preserves step 26 up to sign. For any neighboring right sites with difference 26, choose the same d in their two translated five-sets. The corresponding two left sites then also differ by ±26, creating a square. The frozen-contact panel therefore cannot be repaired only at its missing interfaces. Because the three omitted pairs are disjoint, and a retained interface touches at most one of their endpoints, fixing the internal cycles requires unfreezing at least three retained interfaces. This last bound concerns the displayed panel, not a general lift.

A [subsequent product construction](../moore_three_tournament_orders_20261130/README.md) puts the quotient and a Hoffman–Singleton graph on the same fifty sites. Its improved internal packet and inter-packet matchings give an explicit 39,065-edge partial lift containing that graph as an induced transversal.

## Replay

```sh
python3 tournament.py
g++ -O3 -std=c++17 enumerate_profiles.cpp -o profiles
./profiles | python3 verify.py
python3 repair.py
```

The full lift remains open. The concrete remaining problem is to build a nonaffine girth-five internal packet with the three prescribed five-bands per address, then match the five packets subject to the simultaneous transversal constraints. An integer quotient, a tournament decoder, and a full site lift are separate milestones.
