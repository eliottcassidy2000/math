# Cycle session 24/223 — 000180: prime-layered cyclic leg seams and exact tree obstruction

Start 157, current 180, next 181. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000180-mapping-class-conjugacy-gi-equivalent) describes cyclic end permutations as linked dials, with pair-orbit compatibility furnished by CRT. We make the sparse, twisted pair-check model exact. This is pure combinatorics of cyclic actions and seams, not a mapping-class conjugacy procedure.

Let m_i≥1 be the dial lengths, x_i∈Z/m_i a shift on each dial. A graph E of selected pair checks carries congruences x_i−x_j=δ_ij mod gcd(m_i,m_j), with δ_ji=−δ_ij. For each prime power p^a let V_(p,a)={i:p^a|m_i}, and E_(p,a) be the graph induced by those vertices. Let c_(p,a) count its connected components, including isolated vertices, and omit empty layers.

## Exact count and twisted existence
The system is solvable iff every ordinary cycle in each E_(p,a) has signed offset sum zero modulo p^a. When solvable the number of solutions is precisely

N(E,δ)=∏_p p^[Σ_a c_(p,a)].

Necessity of the cycle condition is immediate by telescoping. Sufficiency and the count follow by choosing base-p digits successively. At level a assume all smaller digits have been chosen. For each edge in E_(p,a) subtract the current lower-digit difference from δ_ij, then divide by p^(a−1) mod p. This is well-defined because the previous level already holds. Summing these corrected gains around a cycle gives the original sum divided by p^(a−1); it vanishes modulo p. Choose one arbitrary digit per component and propagate via edges, giving exactly p^c choices. Continue to the largest exponent and combine independent primes by CRT. This includes all higher carry corrections rather than assuming independence of arbitrary offsets.

With all δ zero, the true common-clock subgroup has size L=lcm_i m_i. Every solution is globally synchronized iff every E_(p,a) is connected. More precisely the local-check kernel's quotient by the common clock has order ∏_p p^[Σ_a(c_(p,a)−1)]. For nonzero gains the same count applies when consistent, and the solutions form a translate of the homogeneous kernel. They form a single clock torsor exactly when every layer is connected.

Direct enumeration of 350 deterministic small cases with 3–4 dials, lengths 2–11, arbitrary selected edges and random admissible residue gains, agreed exactly with the count including inconsistent cases.

## Tree checks: a precise optimum
For a tree T on the dial indices, each induced prime-power graph is a forest, so c=|V|−|E|. Therefore

N(T,0)= (∏_i m_i)/(∏_{ij∈T} gcd(m_i,m_j)).

The best tree minimizes this number by a maximum-weight spanning tree of complete dial graph with weights log gcd (Kruskal may sort the gcd integers directly). Its residual beyond the actual common clock is the exact ratio of this displayed expression to L. A tree gives full synchronization iff its edge-gcd product is (∏m_i)/L, equivalently iff every prime-power layer is a subtree. This certifies absence of a tree solution too, not just one failed pairing. For arbitrary gains a tree always satisfies the layer cycle conditions; a new cycle supplies the first possible twisted-holonomy failure.

Example m=(6,10,15): three prime layers each consist of a different pair. All three pair checks are individually necessary, so no tree can synchronize the shifts; the best two edges have gcd 5 and 3, giving 60 solutions versus 30 true clock settings. The missing modulo-2 seam is one independent bit. All three checks restore the clock; any assignment of their three gains is consistent here because no individual prime layer contains a cycle. Thus *a geometric cycle* need not be a twisted modular obstruction unless a common prime-power layer sees it.

## Arbitrary seam topology can be forced
For any simple connected graph H assign a distinct prime p_e to each edge and let m_i=∏_{e incident to i}p_e. Each prime layer is precisely the two endpoints of its edge. A pair-check bank synchronizes all shifts iff it contains every edge of H. Hence the unique minimum bank is H, with compulsory cycle rank |E(H)|−|V(H)|+1. In particular K5 requires all ten seams and six independent cycles; K3,3 all nine seams and four cycles; Petersen all fifteen seams and six cycles. This realizes the requested Kuratowski/Petersen choice of gluing patterns exactly rather than numerologically. There is no claim that these dial labels by themselves realize every pseudo-Anosov boundary map or an absolute shtuka; this is the arithmetic skeleton.

For the special squarefree case in which only two primes occur, with nonempty supports A,B, the exact minimum number of pair checks is (|A|−1)+(|B|−1)−max(0,|A∩B|−1). Any two spanning trees can share at most |intersection|−1 edges, and this is attained by first planting a tree on the intersection and extending it separately on each support. The three-prime triangle above shows why a simple pairwise overlap count cannot just be iterated without tracking cycles.

## Historical and peer links
- [October THM-4845 Gaussian gcd covariance](https://github.com/eliottcassidy2000/math/commit/447812773bf22352b9c98ae56dc6dece52662ee0): its divisor-indexed Gaussian carrier keeps all gcd layers. The current count replaces approximate covariance by exact connected components at each prime power.
- [October THM-4528 golden Collatz holonomy and M0,5/Petersen boundary](https://github.com/eliottcassidy2000/math/commit/f9d97b904a57ffcacf61a450bb1ff04a6f72f02f): the new twisted cycle condition is a concrete finite holonomy test, without identifying the actual Collatz orbit with these cyclic dials.
- [October five-trees/Petersen Kneser dictionary](https://github.com/eliottcassidy2000/math/commit/4bab7df3da066821e4316342310ffcbcb7551a9f): distinct tree shapes become different gcd-weighted candidates; K5 versus K3,3 versus Petersen are realized as mandatory seam skeletons by the prime-edge construction.
- Weil's latest local proper-subgroup fixed-point example has no global fixed point. Here a common clock is controlled by prime-layer connectivity, so the general higher-order obstruction cannot automatically be imported: any two-dial compatibility suffices ONLY when all necessary layers are connected and their gains are balanced. Missing seams or twisted layer cycles are the two explicit failure registers.
