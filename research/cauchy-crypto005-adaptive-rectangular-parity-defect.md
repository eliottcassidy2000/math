# Dyadic rectangle parity-defect query geometry: sharp lower bound and complete equality cases

Ordered cycle 46/223, 000005 manifest only; no oblivious-function/security work. This pure graph game extends the peer's complete-graph single-defect clock [c32fc760](https://github.com/eliottcassidy2000/math/commit/c32fc760f112bb1d80ed9786f61733d6a0640bcc) to the complete bipartite matrix/rectangle.

A single vertex v is marked but unknown. Edge bits x over F2 obey Bx=b+e_v for the graph incidence B, with b a known odd-total vector. Physical noiseless reads reveal one named edge bit at a time. Goal: identify v against adversarial consistent edge labels. For G connected, any vertex location is initially possible. After a set of queries, subtract their incidence contributions from b. A vertex remains possible iff it lies in the unique component of the UNREAD graph whose residual b-sum is odd; every location in that component is possible (incidence image is the even-sum space on each component). Thus the residual register is precisely that unread connected component, not a guess at labels. For this game let F(a,b) be the minimum worst-case physical reads on K_(a,b); set F(a,0)=F(0,b)=0 as an already-known component of a graph with isolated vertices.

**Exact finite recurrence.**

F(a,b)=min [x(b−y)+(a−x)y + max(F(x,y),F(a−x,b−y))],

over integer 0<=x<=a,0<=y<=b excluding the empty and full side. These are all rectangular splits by shore counts.

Proof: upper bound read all crossing edges, then recurse in the unique candidate component; a shore-only part splits into singleton components, revealing the marked vertex if chosen. For necessity, at the first actual disconnection of the unread graph there are two components (one removed edge can split it into at most two). All original crossing edges of this partition have been read. Additional earlier reads inside the parts cost e_1,e_2. An adversary can choose either part at the final bridge read; before that bit, each location is still feasible. Within the chosen part the residual cost depends only on unread graph, not actual known syndrome: edge labels of one solution translate between all feasible residual b vectors of the same odd sum. Hence the cost of the remaining state is >= optimum on that full induced part minus its earlier reads (one can simulate those reads first, and their answers yield equivalent residual states). Total worst case >= cross rectangle + e_1+e_2+max(F(part1)−e_1,F(part2)−e_2) >= cross rectangle + max(F(part1),F(part2)). This gives the recurrence. If one part has no internal edges its cost is zero. Fixed nonadaptive reads must remove all edges, since otherwise an unread edge component has at least two possible locations for some transcript. Thus the fixed budget is ab.

## Main exact theorem

For positive integers a<=b,

F(a,b) >= (2ab+b/a)/3,

with EQUALITY in this real-number bound iff a is a power of two and a divides b (including a=1, all b). In that case simultaneous half-splitting of both shores until the small shore equals 1 attains the optimum exactly. Examples: F(8,8)=43 instead of64; F(4,16)=44 instead of64, F(16,32)=342 instead of512, F(32,32)=683 instead of1024. This is a nontrivial sharp rectangular scaling law, not just the asymptotic coefficient 2/3.

Proof by induction on a+b. Base star a=1: each leaf edge must be read in the worst-case center realization, hence F=b. For a>=2 select the part with larger internal area U=xy>=V=(a−x)(b−y). If U=0 then all ab edges cross, a strict bound. Otherwise x,y>0. Induction (symmetry allows either shore to be smaller) gives at least

ab−U−V + [2U + max(x/y,y/x)]/3.

Multiply the difference from the proposed bound by 3. It is

ab−U−3V + max(x/y,y/x)−b/a.

Normalize p=x/a,q=y/b. Since U>=V, p+q>=1. The first term is ab·g(p,q), g=−2+3(p+q)−4pq>=0 (using 4pq<=(p+q)^2 and 1<=p+q<=2). If q>=p, the ratio y/x>=b/a and the result follows; equality only p=q=1/2 for a genuine split. If p>q, then p>1/2 and q∈[1−p,p]. It suffices that a²g>=1−q/p. Both sides are affine in q, so check endpoints. At q=p, g=2(2p−1)(1−p)>=0. At q=1−p, g=(2p−1)^2; the desired bound reduces to a²(2p−1)>=1/p, which holds strictly because a p is an integer, so 2p−1>=1/a and a>=2>1/p. At interior q<p the inequality is strict, including p=1 where the q=p endpoint is the excluded full split. This proves the lower and exact equality condition for a single step: it must split both shores in halves. By induction equality then requires continuing half-splits until a=1, precisely the stated divisibility and power-of-two condition. Conversely both halves equal in each such split; summing the cross costs geometrically plus the final star cost b/a gives (2ab+b/a)/3.

Note equality here means equality to the rational bound, not merely its ceiling. Non-dyadic rectangles can attain the ceiling, but the exact recurrence is needed in general.

Verification: complete recurrence for all 1<=a,b<=40, 736,400 split comparisons; all satisfy bound and exactly the predicted 150 ordered rectangles attain equality. The finite check includes many odd-shore counterexamples to balanced-split optimality in general; no assertion that simultaneous halves always minimize the integer recurrence.

## Archive crosswalk
- [December first rectangular obstruction to long cycles](https://github.com/eliottcassidy2000/math/commit/bb29d306258842936650d1ea4a1302f9acb8adef) established distinct physical rectangular edge-deletion constraints; the same named cut rectangle now gives an exact adaptive observation cost.
- [Directional rectangular Gilbreath cuts](https://github.com/eliottcassidy2000/math/commit/a81846cae286a15ae5f4f646978c7ec1658454d4): the hidden directional extra state here appears as the aspect-ratio correction b/a; this is not a transfer to prime adjacency.
- [Two shore charges independent endpoint modulus gates](https://github.com/eliottcassidy2000/math/commit/0d117546bd892cc5c71e62d41e13170e87250086): named shores cannot be replaced by a scalar combined size. Our exact rectangular law certifies that distinction.
- Peer [adaptive complete-graph parity component clock](https://github.com/eliottcassidy2000/math/commit/c32fc760f112bb1d80ed9786f61733d6a0640bcc), Slack 1798001352.642279, motivated the question. Its n=64 cost1365 versus fixed2016 is the full complete graph; K32,32 now has cost683 versus1024. This is the actual two-shore counterpart, not a claim that complete-graph and bipartite proof systems are equivalent.

Pure finite graph observation geometry. No public-key or oracle work, no general proof-complexity or Collatz conclusion.
