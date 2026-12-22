# Fourteen-edge singleton phase packets have exact guarded flip metric

2026-12-22. [Littlewood's cyclic singleton-receiver construction](https://github.com/eliottcassidy2000/math/blob/b28387e961e937e91d2ad0984decb7473895b50c/research/littlewood-erdos151-cyclic-singleton-receiver-locks-fourteen-edge-phase-packets.md) gives 2^n legal palettes P(c), c in {0,1}^n, on a literal K4-free Delta9/page4 graph. Let S={i:c_i differs from c'_i}, k=|S| and b=number of cyclic transitions from an index in S to one outside S (the number of nontrivial cyclic runs; zero for empty or full S). Then the **exact unrestricted shortest legal single-edge flip distance** is

    d(P(c),P(c')) = 14k + 4b.

In particular one phase flip costs exactly 18 individual legal flips: 14 final changes and two borrowed private guards restored afterward. No intermediate palette of the phase family is required. All 2^n phases lie in one single-edge reconfiguration component, and the metric is not merely Hamming distance times fourteen. The proof is an explicit repair on the physical carrier, not a proof about an anchored #151 obstruction.

## Local anatomy of a packet

Index the 14 edges controlled by c_i in the following order, using cyclic subscripts:

0 Z_i A_(i−3);
1 Z_i A_(i−1);
2 Z_i A_(i−2);
3 Z_i B_(i−1);
4 Z_i Z_(i+1);
5 Z_i A_i;
6 Z_i B_i;
7 Z_i I_i;
8 A_(i−3) A_i;
9 B_(i−1) I_i;
10 B_(i−2) A_(i−1);
11 B_(i−2) B_(i−1);
12 A_(i−2) I_(i−1);
13 A_(i−3) I_(i−1).

Littlewood's declarations give two triangles wholly in the packet: (3,7,9) and (5,0,8). Their original colors are (1,1,0) and (0,1,0) for c_i=0, and their complements for c_i=1. All other triangles contain two edges of one packet and one edge of its successor. In each of the eight two-edge triangles of packet i the two packet edges are of opposite initial colors; its third edge belongs to packet i+1 and is distinct across those eight triangles. With that third edge frozen, a monotone flip implication says the minority edge can change only after the majority edge. The eight implications, for equal successive phases, are

    1→7→2→4→1 and 4→5→3→6→4.

If successive phases differ all eight reverse. The two directed squares meet exactly at 4. The first square has private third-edge guards A_(i−1)I_i and A_(i−2)I_i on edges (1,7) and (7,2); the second square has private guards B_(i−1)A_i and B_(i−1)B_i on (5,3) and (3,6) respectively. These four guards belong to packet i+1 as bits 10–13. They are globally private, so a guard can flip while its two packet-i triangle edges have opposite colors. Reversing a guard reverses that particular implication.

This also gives the exact constrained single-packet reconfiguration: freeze all other packets. The two directed squares force the seven sites 1..7 to flip together. Triangle (3,7,9) forces 9 to have the same flip status, since flipping only its original minority or only its two majority edges is forbidden. This makes one eight-bit lock. Triangle (5,0,8) leaves three possibilities for bits 0,8 in each lock sheet; four independent bits 10..13 are free. Hence exactly 2*3*16=96 legal intermediate words. Each lock sheet is connected by singleton flips (P3 times Q4), and the minimum simultaneous batch needed to toggle the phase with external edges frozen is eight. For example bit mask 766=(1..7 plus 9) is a legal first batch; the remaining six bits complete it.

## Global lower bound

Consider any legal single-edge flip path, including paths outside the phase family and paths that change target edges repeatedly. Each of the 14k target-changing edges must flip at least once. For any i in S with i+1 not in S, each directed square above must be broken at some time by changing at least one of its original frozen third-edge guards. Otherwise all four flip bits in that square remain equal forever, and no single-edge move can change any of them. The two squares have disjoint third-edge sets; all these edges lie in unchanged packet i+1, so at least two distinct non-target edges must each flip at least twice. Distinct run ends have distinct successor packets: these requirements never double-count an edge. Thus distance >=14k+4b. This lower bound does not restrict intermediate moves to a neighborhood of the changed packets.

## Matching upper bound

For a packet i to be changed, select the two private guards A_(i−1)I_i and B_(i−1)A_i, one per square. If the successor packet has not yet been processed, flip these guards before processing the core. Their triangles have opposite packet-i edges initially, and privacy means this creates no other violations. All frozen third-edge bits now agree with one coherent successor phase except these two reversed guards. The implication graph on the seven core sites is the union of two reverse-oriented-at-one-edge directed squares sharing one vertex; it is acyclic. Choose a reverse topological order so every target core bit is flipped after its required partners. In triangle (3,7,9), flip the private minority 9 BETWEEN the flips of 3 and 7. In triangle (5,0,8), flip 8 then 0 before flipping 5. This makes both internal triangles legal throughout. These are all internal restrictions: four bits 10..13 are private guards for the predecessor, so when that predecessor is coherently original or final, its two edges are opposite and any such isolated guard may be changed.

If S is not the entire phase cycle, process each cyclic run in successor order. At each nonterminal phase, the two borrowed guards are target edges of its unprocessed successor: leave them flipped and do not charge them again when processing that successor. At a run end the successor is not in S; restore both guards once the core has changed, which again is possible because its two edges are opposite. All other target edges flip exactly once. This costs exactly 14k+4b.

If S is the full cycle, start at any i and process in successor order. During the first packet's repair, leave its two designated incoming private guards unflipped until the last packet's repair. These two bits are isolated in the first's internal constraints. When the last packet is processed, its successor (the first packet) is otherwise in its FINAL phase, with exactly those two guards still opposite to it. Thus the same two-square cut is valid without changing any non-target edge. Restore the delayed guards to their final target bits after the last packet, once each. This gives distance 14n, as required when b=0. Empty S costs zero.

All operations described change one physical edge, never two at once. The phase chart geometry ensures there are no additional triangles involving altered guards.

## Finite independent checks

- At n=10 each of the eight successive phase triples around one packet gives exactly 96 legal local words, and a BFS with allowed batch size k finds its first lock-sheet crossing at k=8, with mask path 0→766→16383.
- At n=12 each of the 32 relevant five-phase local assignments was checked for all 15 external incident guard choices, and all 105 unordered guard pairs. No single guard works. Exactly FOUR pairs of guards work at each phase assignment: choose either of the first square's two private guards and either of the second square's two private guards. Distances for these single-phase repairs attain 18, with both borrowed bits renewed and restored.
- All-height constructive greedy legal replay on 2,163 arbitrary/random phase-pair cases over n=10..30, explicitly including whole-cycle complements, attained the stated number and never violated any physical triangle.

## Three archival splices

- [Closed thin triangle complexes exact Hamming geodesics and two-spare repair](https://github.com/eliottcassidy2000/math/commit/c00789702c8ace4f943da4890e59e7dceaa7d28c) proves true Hamming-geodesic repair in a matching-based model. Here a run end introduces a real positive seam toll, because its two directed squares do require edits outside the target difference; the two models must not be conflated.
- [October THM-4809 restored named guards](https://github.com/eliottcassidy2000/math/commit/682ffc38174b803305389296cc9fa03501c6faa6) distinguishes restoring specified physical guards from merely returning a scalar response. The two restored private guards here cost four flips, while guards in the next target packet can instead be left at their final value.
- [Adaptive guard-cycle signed digit trades](https://github.com/eliottcassidy2000/math/commit/b319ea7a54a442be8d36d15bfb97a3961a821fad) keeps actual support of two cycle witnesses, not aggregated signs. Here the two implication cycles share a hub but have disjoint guard sets, which makes their costs additive at a run end.

This is a genuine phase-packet switch defeating the singleton setting's frozen-boundary lock, consistent with the global closed-rail reduction. It does not establish that arbitrary multivalued terminal escape collars or the unrestricted problem can be repaired.
