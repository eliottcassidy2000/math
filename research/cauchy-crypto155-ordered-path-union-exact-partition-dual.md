# Exact union size of ordered paths: interval capacity, partition dual, and circular band

Cycle 000155 (196/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000155-nondeterministic-bp-beyond-nechiporuk) and actual tex/idea.tex counting of steps by their total lengths. Here determine the exact extremal combinatorial carrier underlying that length-count motif, not branching-program complexity itself.

Let h>=2 vertices be linearly ordered 0,...,h-1, with every increasing directed edge available. Let F(h,m) be the largest number of distinct edges belonging to the union of at most m increasing paths from 0 to h-1, with m>=1. Then

    F(h,m) = min_(1<=b<=h) [
       m(b-1) + (b-r) binom(a,2) + r binom(a+1,2)
    ],
    a=floor(h/b), r=h mod b.

In particular the optimizing upper bound comes from splitting the ordered vertices into b consecutive groups of sizes differing by at most one. This is an equality for every h,m, not just an asymptotic length estimate.

## Proof by interval capacity and integral dual

An increasing arc (i,j) is the interval of cuts i,...,j-1. Each path crosses every cut exactly once, so any union has at most m selected arcs crossing each cut. Consider the linear program selecting each interval with variable in [0,1], maximizing their sum under these cut capacities m.

The cut-interval incidence matrix has consecutive ones in each column and is totally unimodular: for any chosen subset of rows, alternating their signs in order makes every column sum 0 or ±1, which is the standard alternating-row criterion. Appending unit constraint rows keeps total unimodularity. Thus an integral optimal primal solution exists and so does an integral nonnegative dual optimum, by linear-programming duality with integral right-hand sides.

With cut prices u_k>=0 and edge upper-bound prices w_(ij)>=0, the dual minimizes m sum u_k + sum w_(ij) under sum_(k=i..j-1)u_k+w_(ij)>=1. In an integral optimum each u_k can be reduced to 0 or 1, and each w_(ij) is precisely 1 when the edge crosses no priced cut and zero otherwise. A set of priced cuts partitions the ordered vertices into consecutive groups: exactly the edges within those groups are not covered. Therefore the optimal dual value is min over partitions m(b-1)+sum_groups binom(size,2). At fixed b, smoothing two group sizes differing by two or more reduces this sum, giving the formula.

To realize the optimal interval selection by genuine paths, first ensure every unit interval is selected. If the unit crossing cut k is missing and that cut has room, add it; if full replace one longer selected interval crossing k by this unit. Count does not decrease and other cut capacities only improve. After all units are included, color selected intervals by at most m colors into pairwise nonoverlapping chains: sweep left-to-right and give each interval a free color (the cut bound guarantees availability). In each chain join consecutive intervals via available unit steps, also connecting to source and sink. Touching intervals concatenate directly. This produces at most m paths whose edge union is exactly the selected set. Hence capacity optimization is not a relaxation here.

## Sharp density and its circular analogue

Write m=L(L+1)/2+r with 0<=r<L+1, L>=1. For h divisible by q=L+1 the exact formula simplifies to

    F(h,m)= (h/q) binom(q,2) + (h/q-1)m.

Construction: take every arc of length <=L, then length-q arcs starting in any r residue classes mod q. Every central cut sees L(L+1)/2 shorter arcs and r long arcs; boundary cuts see no more. Every arc crosses at most one separator at a multiple of q, so this selection saturates the corresponding partition upper bound. For arbitrary h it gives the exact asymptotic density F(h,m)/h -> L+r/(L+1) as h->infty at fixed m (boundary error O(m)). Equivalently the limiting density is min_(q>=1)[m/q+(q-1)/2], with q=L+1 minimizing (a tie at triangular m is harmless).

On a circle of h cuts, allow distinct positively oriented arcs of lengths 1,...,h-1, and constrain cut overlap <=m; no path-coloring claim is made for circular arcs. For L<h-1 the exact maximum cardinality is

    h L + floor(h r/(L+1)).

Upper bound: sum of arc lengths <= hm. Each length has exactly h available arcs. Price the length at 1/(L+1), granting positive residual only to the L shorter lengths; this gives the displayed bound. For equality take all lengths <=L. For q=L+1 choose K=floor(hr/q) starting sites for length-q arcs by the periodic binary word a_j=floor((j+1)K/h)-floor(jK/h). Each cyclic window of q starts contains at most ceil(qK/h)<=r of them. This attains the count. When m>=h(h-1)/2 the full circle is feasible, with h(h-1) arcs. This is an exact circular capacity law and a direct balanced-word construction, not a reduction from circular paths to interval coloring.

## Verification

For h=2,...,6 enumerate every subset of the increasing arcs, calculate its maximum cut load, retain the largest size for each allowed m, and compare all budgets with the partition formula. 33,866 masks all match. The proof works for all finite h,m and independently proves the circular formula.

## Crosswalk

* [April S27 staircase perpendicular line families](https://github.com/eliottcassidy2000/math/commit/536eea2ac430b1e9766359d1f20490a98d98c0e6) identifies arc range with x-y and label sum with x+y. Here length bands are exactly the perpendicular staircase slices, while the dual priced cuts split them into consecutive triangular blocks.
* [Adaptive Gilbreath wall interval-path cover](https://github.com/eliottcassidy2000/math/commit/ac50d76de309d3270c82750c98dfb12ade5f3d61) uses interval union chains for parity witnesses. The present path-count capacity is a different exact constraint and identifies when a triangle cover can be made into a collection of nonoverlapping interval chains.
* [Interval lifetime overlap extremizers](https://github.com/eliottcassidy2000/abstract-structures/commit/3f8118ae5c32f0d622dd5dfc92a3e5dd1cb9e7d0) derives coloring probabilities under active width. Here integrality of the interval carrier makes a sharp separator dual possible; the circular construction deliberately does not assume interval graph perfection.
* [Peer zero-middle Gilbreath tag path covers](https://github.com/eliottcassidy2000/math/commit/5c0a93194600d0477b1212e6d60ea69ad869f12b) prices retained joins by actual compatible pair paths; the present theorem provides another exact capacity model when an ordered bank indeed has interval overlap rather than arbitrary pair compatibility.

This gives a geometric triangular-number refinement of the chapter's O(h sqrt(m)) step count, with a sharp finite formula and a cyclic balanced-word variant. It does not itself prove a stronger branching-program bound, Collatz, Gilbreath, or Chan–Pak.
