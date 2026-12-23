# Sharp physical span-length tariff for one erroneous Gilbreath block read

2026-12-23. Continue 86fbb0f6 and the independent polynomial decoder f9028171. We now minimize the *sum of the physical lengths* of the distinct parity-read intervals, not their number. This models the cost of crossing the actual raw tape rather than treating any long span as free.

## Hypotheses and answer

There are B pairwise disjoint parity-gauge blocks of lengths >=2, separated by at least one known fixed raw position and with a fixed raw position at each outside end. All original coarse exact integer measurements are correct. Each block's first parity bit may vary independently. Retain the full row parity, not merely a single apex.

Let S be the number of length-two blocks. Make a graph on these S blocks by joining two iff they are consecutive blocks of the entire selection, with exactly one fixed position between them. Its components are paths; let nu be its maximum matching size.

For three-edge connectivity (one erroneous parity read, no announced erasure), the exact minimum summed physical interval length is

                     3B + S - nu.

A bank attaining this has 3B-nu distinct physical reads. This is not the read-count optimum, which is ceil(3(B+1)/2) for B>=4; the objectives are separate.

For the two leading 16,384-half-gap selections of 5ee6996e, exact replay gives:
* count-optimized B=1246: S=452, nu=3, minimum length 4187, attained with 3735 reads.
* ambiguity-optimized B=948: S=100, nu=1, minimum length 2943, attained with 2843 reads.

The matched pairs are identified by zero-based starting indices (1484,1487), (5892,5895), (11817,11820) for the first; (11817,11820) for the second. This prices the parity lane only; the integer coarse reads are unchanged.

## Proof

As in 86fbb0f6, the known affine offsets leave a prefix coefficient walk on a tree with B edges, one for each independent block bit. Every raw position in a block traverses that block's edge; every known position stays at the same vertex. For any physical interval the tree distance of its two endpoint states is the number of tree-edge cuts it crosses, and its physical length is that distance plus nonnegative *waste*. Waste comes from stationary steps and pairs of backtracking steps. Add over all interval reads. A valid error-tolerant bank has at least three crossings of every tree-edge cut, hence total tree-distance contribution >=3B.

Each short (length-two) block has a pendant vertex occurring at exactly one physical prefix index. At that vertex only two unit-length intervals exist, the two adjacent raw positions. A valid bank needs at least three incident non-loop edges, so mark ONE of its selected nonunit incident intervals. Because a fixed raw position separates every block from its neighbors, every such marked interval contains at least one stationary step. If two marked short blocks choose the very same interval, it connects their two unique pendant positions. Except when they are consecutive with exactly one fixed raw position between them, there are at least two stationary steps between those positions. Thus one interval can charge two marks to its waste except possibly in the specified special pair. The exceptional shared intervals form a matching since each short block marks just one interval. Even if the bank has additional shared intervals, only the marked ones matter. Total waste is >= S-nu. Combined with 3B this gives the lower bound, including arbitrary physical intervals and multiple distinct intervals representing the same abstract edge.

For the upper bound choose two distinct unit reads inside every block. This is the doubled quotient tree. Add a third distinct unit read in every block of length >=3. In each unmatched length-two block add a length-two span through its center and the adjacent fixed position, realizing a third copy of its pendant tree edge. For every matched special pair use instead the length-three span between the two centers, covering both pendant edge cuts at once. They have a common parent because they are consecutive even-length blocks. All reads are distinct.

Each single-tree-edge cut now has at least three crossings. Every cut crossing two or more tree edges already has at least four crossings from the doubled tree. Thus the graph is three-edge-connected and the one-error decoder applies. Added length is (B-S)+2(S-2nu)+3nu=B+S-nu, exactly the required total. Distinct read count is 2B+(B-S)+(S-2nu)+nu=3B-nu.

For m=1 or m=2, the exact minimum total span length is respectively B or 2B, just choose unit reads within each block. More generally if every block has length >=m=2E+F+1, mB is attained and is the cut-sum lower bound. The new matching correction is the first failure of that trivial metric optimum.

## Replay and tiny exact optimization

The candidate generator is in 51ab1d42 and the skyline optimizer is in 5ee6996e. For either selection s from that optimizer, run:

~~~js
let S=s.filter(x=>x.len===2).length, nu=0, pairs=[];
for(let i=0;i<s.length-1;i++){
  if(s[i].len===2 && s[i+1].len===2
     && s[i+1].a-s[i].a-s[i].len===1){
    nu++;pairs.push([s[i].a,s[i+1].a]);i++;
  }
}
console.log({B:s.length,S,nu,pairs,length:3*s.length+S-nu,
  reads:3*s.length-nu});
~~~

The greedy earliest matching is exact on each path component. Independently I enumerated 129 layouts of B=1,2,3 blocks of lengths 2,3,4, interior fixed gaps 1,2 and end margins 1. Construct their entire actual prefix walk, group all nonloop physical intervals by endpoints, retain the cheapest three of each abstract pair (a fourth parallel edge can be deleted without harming distance three). A 0/1 DP with one base-four cut-count digit for each nontrivial shore excluding root, capping at three, minimizes total length. Each physical interval increments exactly the digits of the cuts it crosses; 156,324 reachable state visits, all 129 exact optima agree. This is an independent finite check, not the argument for arbitrary layouts.

## Historical mechanisms

* March S71d disjoint tournament triangles (8ce4b553): the compatibility here is the disjointness of named charges, but the graph where two exceptional charges share a saving is an explicit path and its matching is exact.
* May full versus fixed-Hamilton-path tiling duality (15a6ad91): the span-1 arcs form the named basis while longer chords couple consecutive coordinates. Here summing across all actual prefix-tree cuts makes the physical span-1 basis a lower-bound certificate.
* October source-atom interval capacity / cubic crossedge packets (00116ae7): interval weights and endpoint labels are separate registers. A named long chord may serve two physical deficits only if it really traverses both seams. This makes the doubled-tree metric and residual one-site matching precise.
* Hardy's new polynomial decoder f9028171 applies unchanged. The earlier overlapping-lanes matching law 4a747cf8 is a related combinatorial mechanism, but here matching arises from stationary steps in a physical tape, not from truncating a transformed linear measurement matrix.

The next target is a joint Pareto frontier between query count and length (or general m>3 short-block congestion). None of these finite block certificates prove all consecutive-prime Gilbreath rows cold.
