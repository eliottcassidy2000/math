# Erdős #151: exact simultaneous legal-move budget for frozen-link port opening

Extends [Euler's single-spoke reachability theorem](https://github.com/eliottcassidy2000/math/commit/77b4dd36126fb85c54b80e430145167428560028) in the frozen-shore monotone 2-SAT setting. A link graph has an edge color c(e); a spoke word x is legal iff no edge has both endpoints equal to c(e). A legal batch flips any set of spoke bits simultaneously, leaving the frozen colors fixed.

## The legal interval is a poset of actual flip blocks

Take any two legal words x,y and let D be the coordinates where they differ. Every link edge with both endpoints in D must have opposite bits in x: if the bits were equal, either x or y would be forbidden. On an edge within D, precisely one order of the two flips is forbidden (the intermediate equal word would be the frozen edge color). Orient a precedence arrow from the bit that must flip first to the bit that must flip second. Edges with one endpoint outside D impose no intermediate restriction because both endpoint words are legal and the unchanged bit stays fixed.

Consequently a subset of D can be flipped from x with a legal resulting word **iff it is a downward-closed set of this actual precedence digraph**. Equivalently it is a union of strongly connected components forming an ideal of the condensation DAG. This identifies the entire legal monotone interval, not only one shortest route. Any monotone schedule of batches consists of such nested ideals. In particular:
- The optimal maximum batch size is the maximum size of a strongly connected component in this difference digraph.
- It is attained with precisely Hamming distance total individual bit flips: process components in topological order.
- The lower bound also holds for nonmonotone schedules, since a precedence edge within D is an implication between the actual literals, so all variables in a strongly connected component have a fixed relative phase in every legal word. They must change together even if additional coordinates flip temporarily.
- Weighted total individual flip cost with nonnegative per-bit costs is likewise attained by this monotone schedule. The count of legal monotone intermediate words is the number of order ideals of the weighted component poset (component sizes give the Hamming layer).

This is the sharp k-batch generalization of single-flip reachability. It does not assert that changing the frozen link edges is free.

## Sharp all-size port-reset batch bound on triangle-free degree-four links

Let P be an independent port of size at least two. Start at a legal word x that is nonconstant on P; assume some legal constant-on-P word y exists. Then an optimal reset never needs a batch larger than n−1 for an n-site link: y cannot be the global complement of x (which is also nonconstant on P), so Hamming distance is <=n−1. For n<=4, every nonconstant reset is reachable by single-spoke flips: a nontrivial precedence SCC contains a directed cycle, and the triangle-free underlying graph is simple with no 2-cycle; its size is at least four, impossible within D of size <=n−1.

For **every n>=5 the n−1 maximum is attained**, even with max link degree <=4 and port size two. Construct a connected bipartite core on m=n−1 sites admitting a strongly connected orientation and a shore with two vertices:
- If m is even, use a directed even cycle.
- If m is odd, use a directed even cycle on m−1 vertices, choose two sites in one bipartition shore, and attach a new vertex by a two-edge directed path between them. The orientation remains strongly connected, and max degree <=3.

Choose two distinct vertices w,v on one shore and an initial proper core word with their bits both 0. For each core edge set its frozen color so that the specified orientation is exactly the required flip precedence: if the tail is old 0 and head old 1, choose color 0; if tail old 1 and head old 0, choose color 1. The two legal core words are exactly its initial proper word and complement, because any legal flip subset relative to the proper word is an ideal of the strongly connected core. Attach one extra leaf z to w with frozen color 0, and initial z=1. Choose the port {z,v}, independent because the leaf meets only w. The initial port is split. Keeping the core phase unchanged cannot make the port constant 0 (edge wz would be monochromatic with frozen color 0). Flipping the core makes both v and z equal to 1 and leaves the attachment triangle safe. Thus every reset must flip the entire m-site core in one batch; the n−1 bound is sharp. The leaf adds at most one to the degree, preserving max degree four.

This proves a physical frozen-link obstruction to a bounded single-spoke repair scheme at arbitrary size, and identifies precisely the extra action that resolves it. In degree-nine collar charts with at most eight residual sites, the worst abstract reachable reset can need a simultaneous seven-spoke batch, despite existence of a legal constant word. It does not imply a seven-flip minimum for every actual #151 port or any impossibility of exterior recoloring.

## Exact small replay summary

I also enumerated triangle-free unlabeled links of maximum degree four, all edge signs, all legal old words and independent ports of size two through four. Among signings with at least one nontrivial implication SCC, for n=8 the resettable nonconstant old-word/port rows by minimal maximum batch size were 1:10,754,076; 4:1,006,672; 5:314,376; 6:220,428; 7:66,440. These counts exclude signings with no locks and include all sorted marked ports. In a concrete seven-batch witness on eight sites the adjacency bit rows are [64,12,130,130,192,192,49,60], edge color mask 204 in increasing lexicographic edge order, port {0,1}, old word 61, and reset word 195. The only other legal word is 194. The seven-site SCC is mask 254, so the old and reset words cannot be connected by smaller batches. This finite check illustrates, but is not needed for, the all-size sharp construction.
