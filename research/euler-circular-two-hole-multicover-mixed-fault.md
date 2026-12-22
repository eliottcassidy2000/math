# Exact circular multicover when each window misses a neighboring pair

This extends Gauss's all-lie shared-line rule and Kaczynski's arbitrary-hypergraph reduction (4f319af9a2d160ebb3a24d4ab3b95d589a611aef). Let n>=4, one query at each cyclic position, returning all registers except the two adjacent registers at that position and the next. Every query has its own physical name, no reread. Require q-fold coverage, 1<=q<=n-2, and at most e announced failures with e<=n-2-q. Write k=q+1.

The exact adaptive attempt cost is

    C_q(e) = e+k+1[e>n-2k].

The worst offline minimum surviving q-cover has size k if e=0 and k<=floor(n/2), or e>=1 and e<=n-2k+1. Otherwise its size is k+1. In particular, the online/offline surcharge occurs at exactly one integer erasure threshold when n>=2k: e=n-2k+1.

## Proof

A successful family of k=q+1 queries gives q coverage exactly when no coordinate is missed twice. This is the independent-set condition for their starting indices on C_n. Any q+2 successful queries cover q times because each coordinate is omitted by only two query names. Fewer than q+1 cannot cover (q successes each omit some register).

Offline, with no deletion alpha(C_n)=floor(n/2). With a nonempty e-deletion set the residual graph is a disjoint union of paths, whose independence numbers sum to at least ceil((n-e)/2). Contiguous deletions attain equality; taking the worst allowed number gives the claimed condition. If independent k-set is impossible, q+2 successes are available: when only q+1 survived their size would force independence by the degree assumption on the remaining readers. Explicitly n-e>=q+2 by the hypothesis e<=n-2-q.

Online upper: k+1 successful queries always suffice. If e<=n-2k, get the first success anywhere. Exclude its two neighboring names for the tight independent-set plan. The remaining n-3 positions form a path. Some known failures may already lie there; charge them to e. Try the leftmost remaining position; on failure delete it, on success delete it and its next neighbor. With at most e erased sites in all, this path can supply k-1 further successes, because 2(k-1)-1+e<=n-3. The independent set and its query names are then a q-cover. The at most e failures give the bound.

Online lower: k successes and all e failures can be forced in any case by spending failures just before the kth success. If e>n-2k, let the first query succeed. If k>floor(n/2), no tight cover exists even with no erasure. Otherwise delete a contiguous initial segment of e names of the remaining n-3 path (or its entire path if e is larger), on demand. This leaves at most ceil((n-3-e)/2)<k-1 independent eligible starts after the first. If a name in that deletion set is never asked, it never becomes a successful query, so no k-success cover containing the first query is possible. At the k-success threshold spend all unused erasures. One further success is necessary. This is sharp even when reads depend on returned data along the common baseline.

## Mixed silent lies

Take q=t+1, with t silent tuple lies, and assume a common baseline admitting singleton-coordinate alternatives as in the Jordan observer. Feasible iff e+2t+1<=n-2. Kaczynski's hypergraph theorem now yields the exact mixed-fault cost

    e + 2t + 2 + 1[e>n-2t-4].

For example n=9,t=2 requires 6 successes in the clean case and seven attempts with one erasure; at two erasures the fault budget is still feasible, giving nine attempts instead. In the clean case n=2t+3, the odd cycle already forces the extra success; on n=2t+4 the first announced erasure forces it. This is a native complement-of-adjacent-pair tuple model, not an assertion that every query is a Jordan incidence.

## Replay

Exact minimax over the sets S of successful names, D of failed names and remaining erasures checks all n=4..12, q=1..n-3 and 0<=e<=n-2-q. Stop iff |S|>=q+2 or |S|=q+1 and S has no cyclic adjacency. Otherwise minimize over all unused names the worse of success and, when allowed, failure. These checks agree with the displayed law. The remaining q=n-2,e=0 case uses every name and also agrees.

## Archive transfers

- The LRC danger-circulant search (8837fd75c00c3e519fce3425bc1ebe2b0bbe545b) translates a spacing problem into independent sets on a circle. Here the same translation is exact because selecting both neighbors misses a register twice.
- The three-aspect Mondrian honeycomb odd-cycle repair (cd52135feb7d5bd92a4233949e92fc7f93e882ff) distinguishes circular parity from a cut path. Here the first marked success cuts the residual independent-set game into a path and prices its endpoint losses.
- Two-prime affine clock carry matching (6b4c12668cd65b446a94d1ac784fb855d96012dc) gets an optimum by a weighted one-pass greedy. Here the scan is unweighted and a successful query consumes at most two candidate sites, while a failed one consumes only one; that gives the exact slack threshold.
