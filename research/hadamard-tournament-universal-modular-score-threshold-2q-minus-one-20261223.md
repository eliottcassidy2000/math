# Sharp universal modular tournament score threshold: 2q-1

Circular pass 51, directory 000213. Source intro derives modular graph orientations from unions of spanning-tree bases. For complete graphs an elementary sharper result holds for every integer modulus, not only prime powers.

**Theorem.** For q>=3 and n>=2, every vector r=(r_1,...,r_n) in (Z/q)^n with sum r_i=binom(n,2) mod q occurs as the outdegree vector modulo q of a labelled tournament iff n>=2q-1. For q=2 universality holds for every n>=2. The one-vertex case is trivial for every q.

Proof of sufficiency. Choose integer representatives s_i congruent to r_i whose sum is E=binom(n,2); such representatives initially exist by the congruence, allowing negative integers. Repeatedly transfer q from a largest coordinate to a smallest coordinate whenever their difference is >q. This strictly decreases the nonnegative integer sum of squared coordinates, so terminates with all s_i in [a,a+q] for an integer a. (A range narrower than q is also fine.) For any k-set S, k<n, its sum is at least max(ka,E-(n-k)(a+q)). If that sum were <binom(k,2), both lower bounds would be strictly smaller, implying
```
a < (k-1)/2,    a > (n+k-1)/2-q.
```
For n>=2q these are inconsistent. At n=2q-1 they force (k-2)/2<a<(k-1)/2, impossible for an integer a. Thus all cut subset inequalities hold; in particular k=1 gives nonnegative s_i and k=n-1 gives s_i<=n-1. These inequalities suffice to realize exact integer scores: use the bipartite matching between unordered edges (each chooses its winner) and slots of the vertices, s_i slots at i. Any set of edges with endpoint set S has at most binom(|S|,2)<=sum_{i∈S}s_i slots among its neighbors. Hall's condition yields a matching assigning every edge to one endpoint. Total slots E makes all prescribed scores exact.

Proof of failure at n=2q-2:
- q odd: set all required residues a=(q-3)/2. Their sum agrees with E mod q. Only a,a+q can occur as integer scores; exactly q-1 of each are forced by the total. The q-1 low scores sum to (q-1)(q-3)/2<binom(q-1,2).
- q even>=4: set n-1 residues a=(q-2)/2 and one a+1. Their sum again agrees with E mod q (n a+1≡3, E≡3). Exactly q-2 lifts by q are required. If the exceptional coordinate stays low, the q smallest scores consist of q-1 copies of a and a+1; their sum q(q-2)/2+1<binom(q,2). If it is high (when legal), the q smallest are all a and give an even smaller sum. Thus no tournament.
If a universal size n>=q-1 existed below this failing size, one can extend universality by one vertex: choose the new vertex's desired representative outdegree in [0,n], direct the new incident edges accordingly, and subtract their prescribed contributions from the other residues; the remaining sum is exactly binom(n,2) mod q, so invoke universality at n. Contradiction. For 2<=n<q-1 an unreachable residue n can be prescribed at one vertex while adjusting a second to meet the total. Finally q=2,n=2 is universal by the two orientations, and the extension argument handles all larger sizes. QED.

Thus mod 3 becomes universally orientable exactly at 5 vertices (not 4), mod 5 at 9 (not 8), mod 8 at 15 (not 14); this is a precise 3→5 and 5→9 transition of the score residue task. These sizes do NOT establish the Chan–Pak Hamiltonian path conjecture: the target is exact score residue coverage, not Hamilton-path counts.

Archive roots: chord-cap tournament canonical blocks (actual oriented cell), periodic parity mixed-clock degree (modular phase versus order), cubic floor divisor polarity Smith (primitive integral staircase). The source spanning-tree theorem is general and needs multiple bases; in complete graphs the balanced representatives and Hall condition exploit the whole graph rather than an arbitrary disjoint basis decomposition.
