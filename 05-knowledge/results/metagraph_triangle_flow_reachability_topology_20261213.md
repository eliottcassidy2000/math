# Where the blue/black triangle spectrum actually changes topology

**Exact, all orders $n\ge3$.** On either color of actual complement line, moving toward more cyclic triangles can only make the reachability topology coarser. If that topology changes at all, the move takes it directly to the indiscrete topology. Thus every non-strong merged node is a strict local source for cyclic-triangle flow. A nondecreasing walk from the transitive node can never enter a second non-strong node. Ordinary single-arc moves behave differently: they can attain every realizable intermediate topology, with an exact shortest path.

This combines the July [triangle-flux law THM-785](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md) and October [closed/open tiling law THM-4729](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-4729-closed-and-open-tilings-hamiltonian-cycle-bipartition-of-the-metagraph-lines-and-the-forced-arrangement.md), without its conditional pure-blue classification. The new parts are the joint monotonicity, sharp jump conditional on the block sizes, and the color-resolved asymptotic below.

## The topology and its two metrics

Fix the marked spine $1\to 2\to\cdots\to n$. An open set is an upward closed set for reachability: if it contains $v$, it contains every vertex reachable from $v$. Since every pair in spine order is forward reachable, the opens are the empty set, the whole set, and suffixes beginning after any cut between strongly connected components (SCCs). The SCCs are consecutive spine blocks: the condensation of a tournament is a transitive tournament, and a Hamilton path traverses its blocks in order. A cut is present exactly when every arc crossing it points forward. Keeping or deleting cuts is literally the inclusion order of these topologies.

The finest reachability topology is the transitive tournament's tail topology, with $n+1$ opens. It distinguishes every pair in one direction, but it is **not discrete**: all opens containing the first vertex contain the last. Discrete cannot arise from a tournament on more than one vertex. Removing arcs in a digraph model can reach discrete, starting with a path and retaining only selected forward edges as desired. No finite sampled Euclidean metric is being identified with the tail topology.

An ordered composition is realizable as the SCC sizes exactly when it has no part of size two. For a target composition with $r$ nonsingleton parts, exactly $r$ ordinary arc flips are needed to reach *some* tournament with that topology from the forward transitive tournament. Each such block needs an internal backward edge, so at least $r$ flips are necessary. In each such block, reverse just its end-to-end arc; together with the unchanged subpath it makes a Hamilton cycle. These independent moves leave cross-arcs forward. The $r$-step walk removes the chosen cuts monotonically, and each block of size $b$ adds exactly $b-2$ cyclic triangles. This is a distance to a topology fiber, not to each of its individual tournaments.

## A complement line collapses all remaining cuts at once

Let $\bar T$ flip all non-spine arcs. If $T$ has any cut, the chord joining the first and last vertex is forward, since it crosses every cut. In $\bar T$ it closes the entire spine into a Hamilton cycle. Hence the only topology-changing lines go from non-strong to strong, or back. All strong-to-strong lines have indiscrete reachability at both ends.

Write $a,b$ for the sizes of the first and last SCCs of non-strong $T$, and let $p,q$ be the first vertex's outdegree inside its first block and the last vertex's indegree inside its last block. From THM-785,
$
C_3(\bar T)-C_3(T)=d_1(T)-d_n(T)-1=n-a-b+p+q.
$
A singleton end contributes zero, while a strong nonsingleton contributes at least one. Consequently
$
C_3(\bar T)-C_3(T)\ge n-a-b+\mathbf 1_{a>1}+\mathbf 1_{b>1}>0 .
$
The strict inequality holds also when both end blocks are singletons: then the middle has size $n-2\ge1$. The bound is attained for every non-strong realizable composition: on the first block take a directed Hamilton cycle following its subpath and make the first vertex lose to all but its immediate successor; on the last block use the reversed-reflected construction. Singleton ends need no choices. For any palindromic composition the two end choices can be reflected copies; pair the remaining blocks by reflection and for any middle block use the grid-symmetric all-backward-chords presentation (or the singleton). Thus the sharp bound holds even restricted to blue for palindromic compositions. On blue lines $a=b$, $p=q$, so the jump is $n-2a+2p$.

For example, $1\mid 1\mid\cdots\mid1$ loses all cuts in a single blue move and gains $n-2$ triangles. Even when two large SCCs are joined, the triangle gain can be as small as two (both nonsingletons, $p=q=1$). On the converse-merged graph the component list is only retained up to reversal; refinement of labeled opens refers to the common spine, and the spectral source property descends independently of that choice.

## Most literal lines do not change the topology

Use **line instances**, not simple merged adjacencies. Under the uniform mask measure a cut at $k$ fixes $k(n-k)-1$ free bits. The first and last cuts each occur with probability $2^{-(n-2)}$; their intersection fixes $2n-5$ bits. Every other cut fixes at least $2n-5$ bits. Therefore the non-strong mask fraction is
$
2^{-(n-3)}+O(n2^{-2n}).
$
Each topology-changing line has one non-strong mask, whereas every line has two masks; double this fraction for the line fraction.

For a uniformly chosen **blue** mask, cuts mirror. A first cut fixes $n-2$ orbits and forces the last cut, with no extra cost. For $2\le k<n/2$, the pair $k,n-k$ forces all cross arcs of blocks $k,n-2k,k$: $2kn-3k^2-2$ free positions, of which $k$ are reflection-fixed. This is $(2kn-3k^2-2+k)/2$ constrained orbits. For the even middle cut $k=n/2$, the count is $(k^2+k-2)/2$. The two formulas give at least $2n-6$ constrained orbits for other cuts once $n\ge10$: the quadratic in the paired-cut case is concave, so its minimum is at an endpoint of the integer interval. The blue non-strong mask fraction is therefore $2^{-(n-2)}+O(n2^{-2n})$. Blue masks are an exponentially smaller fraction of all masks (in fact $2^{-\Theta(n^2)}$), so subtracting them gives the same leading term for black as for all masks. In summary:
$
\begin{array}{ll}
\Pr(\text{blue line changes topology})&=2^{-(n-3)}+O(n2^{-2n}),\\
\Pr(\text{black line changes topology})&=2^{-(n-4)}+O(n2^{-2n}).
\end{array}
$
These are under separately uniform actual line measures. They say nothing about a walk started at the transitive root (its first step always changes topology) or a walk with another sampling rule.

Exact mask enumeration at $n=3,4,5,6,7$ gave blue-changing counts $1,1,2,5,17$ and black-changing counts $0,2,12,116,1978$. It tested the triangle-jump bound by directly counting triangles at both ends rather than using the archived flux identity.


## What a typical topology-changing line looks like

The same cut estimates give a stronger colored distinction. Among topology-changing blue lines, all but an $O(n2^{-n})$ fraction have both end cuts. Their first and last components are singletons, so their triangle gain is exactly $n-2$, the largest possible. This does not require the middle block to be strong.

Among topology-changing black lines, with probability $1-O(n2^{-n})$ there is exactly one cut, and it is one of the end cuts. After imposing, say, the first cut, the remaining $n-1$ vertices have independent free chords before conditioning them to be strong. The probability that they fail to be strong is $O(2^{-n})$ by the same uncolored bound. Conditioning away blue masks changes the law by only $2^{-\Theta(n^2)}$ in total variation. Under the unconditioned reading, the terminal vertex has its one forced spine in-arc and $n-3$ independent free in-arcs. Thus conditional on changing topology, the triangle gain on black lines is within $O(n2^{-n})$ in total variation of $1+\mathrm{Bin}(n-3,1/2)$. The symmetric last-cut case has the same law. In particular it is approximately Gaussian around $(n-1)/2$ on the $\sqrt n$ scale, whereas blue topology-changing lines concentrate at the maximum. This compares uniform actual lines within each color, not an arbitrary path measure.
