# Kuratowski, primitive triples, and a tighter Moore(57) crossing interval

Conditional on existence:
\[
145372612\le \operatorname{cr}(G_{57})\le505287673.
\]
This improves [the preceding interval](../moore_crossing_parity_path_blocks_20261202/README.md), 145319410–508394972. The graph is not shown to exist or not exist.

## Exact content of the Pythagorean analogy

Label Petersen vertices by the edges of \(K_5\); disjoint edges are adjacent in Petersen. Thus the 15 Petersen edges are precisely the 15 pairs that could count as independent crossings of \(K_5\). Conversely, contract any Petersen perfect matching (e.g. the five spokes in its customary drawing). No triangle or square means no parallel edges, so the quotient is simple and 4-regular on 5 sites: \(K_5\).

Alternatively delete the vertex \(\{4,5\}\). The six remaining sites \(\{i,4\},\{i,5\}\) for \(i=1,2,3\) have degree 3. For unequal \(i,j\) the sites in opposite columns are directly adjacent. For equal \(i\) they are joined via the degree-two site \(\{1,2,3\}\setminus\{i\}\). Suppressing the three sites of degree two gives \(K_{3,3}\). This is a subdivision, not just a minor. The 3-side and 4-valency thus arise by different operations on the same object. The labels are not a claim that crossing numbers themselves satisfy Pythagoras.

More generally, centered Moore eigenvalues are \(r,-s\), where \(s=r+1\) and \(rs=d-1\). The primitive triple is
\[
(r+s,\ 2rs,\ r^2+s^2)=(\sqrt{4d-3},\,2d-2,\,2d-1).
\]
The triple is primitive since any common divisor of its two legs would divide the consecutive integers \(r+s,r\) or \(r+s,s\), or 2 while \(r+s\) is odd. In every odd degree considered here:
- First leg: spectral gap between the two nonprincipal adjacency eigenvalues, not \(d-\lambda_2\).
- Second leg: valency of the simple quotient after matching contraction.
- Hypotenuse: exactly the number of unique radius-two routes using any original edge (its own route and \(d-1\) continuations at each end).

So the Petersen \(3,4,5\), Hoffman–Singleton \(5,12,13\), and conditional \(15,112,113\) are actually measuring the same three things. The contraction and routing measure different aspects even though their numbers differ by just one. The previous proof supplies the first perfect matching at degree 57 from edge connectivity and Tutte.

## Upper bound: a third packing layer with eight-vertex blocks

Start with the preceding construction of 812 four-vertex paths and one edge. Form a graph on the 812 path blocks. Two blocks are linked when an endpoint of one is adjacent in G to an endpoint of the other. A matched block pair joins end-to-end into an eight-vertex path. I bounded the Tutte–Berge deficit in this block graph by 34, as follows.

After deleting s blocks, choose two endpoints from one block of each remaining odd component. They are independent in G. The two endpoints on a four-vertex path cannot be adjacent by girth, and between components no endpoint links remain. The adjacency eigenvalues 57,7,−8 give the Hoffman independence bound 400, so there are at most 200 odd components. This suffices for s≥200. For s<200 there are T=2(812−s) endpoints. If a union of components contains a endpoints and the complementary part contains T−a, spectral mixing on the zero-sum subspace gives
```
3185·a(T−a) ≤ 64·3250·(3250−T).
```
In detail, for disjoint sets of sizes a,b with no connecting edges, centered indicators give 57ab≤8 sqrt(ab(3250−a)(3250−b)). Substitute b=T−a. For all 200 values of s, the inequality fails for a in [T/3,2T/3], so there must be one component larger than 2T/3, by greedy aggregation. Let A_s be the largest even a≤floor(T/3) satisfying the inequality. Then oddcomp−s≤1+A_s/2−s and the deficit is even. Exact integer enumeration gives maximum 34. At s=0, A_s=68 and the rounded bound is 34. At s=199, A_s=118 and the bound is −140. Tutte–Berge yields a matching of at least (812−34)/2=389. Retain exactly that many joins.

This gives 389 eight-vertex paths, 34 four-vertex paths, and one edge. They use 2,826 crossing-free path edges when their vertices are consecutive on the spine of a two-page book. Non-path edges inside a block are allowed. By girth, an eight-vertex induced subgraph has at most ten edges: each adjacent pair has no common neighbor, each nonadjacent pair at most one, and convexity of the degrees rules out 11 edges. Hence there are at most three non-path edges per eight-vertex block.


Use the circular two-page layout and independent path reversals from the preceding proof. For \(E_0=89799\) edges not on the chosen paths, there are \(D_0=4027012411\) independent pairs and at most \(P_0=33879709\) incidences of a shared block with distinct vertices. Crossing probabilities for independent pairs are \(p=495518730/3983004378\) for four distinct blocks, \(\beta=211/846\) for exactly one shared block, and \(1/2\) for two shared blocks. Indeed the 424-block [two-page rule](https://arxiv.org/html/1207.5701#S5.SS1) gives page sizes 211 and 212 after excluding the chosen block label, and the reversal at that block independently supplies the factor \(1/2\).

To bound the number \(Q\) of independent edge pairs that share both blocks, encode cross contacts by a binary board with one row and column per path site. Two contacts in one line must be at distance at least 4 in the opposite path (otherwise a triangle or a square). Consecutive rows may not hit consecutive columns (a square). There are no all-one rectangles (also a square). Exhaustive search on these necessary conditions gives the contact caps \(13,7,4,4,2\) for path sizes \((8,8),(8,4),(8,2),(4,4),(4,2)\), respectively; the accompanying verifier checks each cap.

If \(t\) contacts run between two eight-vertex paths, the number of independent pairs among them is at most \(\binom t2-2(t-8)_+\): each path side contributes at least \(t-8\) shared-endpoint pairs when \(t>8\). For \(t\le13\) the ratio of this bound to \(t\) is at most \(68/13\), attained at 13. The mixed-size pairs have smaller ratio even with the bound \(\binom t2\). Thus \(Q\le\lfloor68E_0/13\rfloor=469717\).

Now allow internal chords of the path blocks. There are at most three per eight-vertex path: a girth-five graph on eight vertices cannot have 11 edges, by \(\sum_v\binom{\deg v}2\le\binom82-11\), whereas the sum is at least 20 for degree sum 22. All shorter blocks have no chords. If \(c\) internal chords were counted among the \(E_0\) edges, removing them lowers the independent external-edge pair count by at least \(c(E_0-c-112)\). Each chord, now drawn within its block's page, creates at most \(6\cdot57\) crossings against external edges and contributes at most one extra on average against other chords of the same block (because there are at most 3). Thus the price is at most \(343c\), more than paid for by the loss in the \(pD\) term. The coefficients of \(D,P,Q\) are positive; an upper bound including the chord cost is therefore
\[
\left\lfloor p(D_0-P_0+Q)+\beta(P_0-2Q)+Q/2\right\rfloor=505287673.
\]

## Lower bound: remove shared-endpoint pairs inside route disks

Keep the parent's two Jensen parity stages. Count only local crossing points between independent K_n routes, since Schaefer–Štefankovič's independent odd bound suffices for the complete graph. Chords inside a host vertex disk pass between two different neighbor groups. Two chords sharing a group share a K_n endpoint, so charge no crossing for them. For four different groups the usual alternating endpoints give exactly binom(d,4) crossings.

For a chord and a radial lane from a group distinct from both its ends, keep the old bound d² h(h−1)/2, h=(d−1)/2, by the minor arc. At each of its endpoint groups there are d−1 independent radial lanes. Exclude the direct lane to that endpoint. Choose a uniform ordering of the lanes on each host edge, transporting the same ordering consistently to its other end. The marginal at each end is uniform. For a radial lane at one chord-end group, exactly one of the two relative orders gives an intersection, so its expected charge is 1/2. Over both end groups this gives (d−1) binom(d,2). Therefore the whole local expected toll is 3250[binom(57,4)+57²·28·27/2+56 binom(57,2)]=5,565,651,000.

The previous external parity bounds hold for every lane ordering, so average the independent odd inequality over these orders and replace the disk term by this toll. At C=145,372,611, twice the bound's right side minus twice the Harary–Hill number is −11,226. At C=145,372,612 it is 10,808. Exact monotonicity follows as in the prior argument: the two floor load indices at the threshold are 1 and 3, hence all relevant slopes of the concave interpolation are positive. This gives the improved conditional interval **145,372,612–505,287,673**. [Independent odd crossing theorem](https://arxiv.org/abs/2611.21516)



## Independent alternate block scheme

At a fixed Moore root use the 57 leaf branches, with a perfect matching between each pair. Split the branches into three groups of 10 and three of 9, choosing the grouping and order uniformly at random. Along each ordered group successive matchings give 56 vertex-disjoint paths, with the heads and root left as singleton blocks. A potential internal chord across separation \(j\ge4\) needs the last site to be the unique common neighbor of the start and penultimate sites, or is impossible if they are adjacent. For given previous sites at most one next branch works, hence probability at most \(1/(57-j)\). Its cost is at most \(57(j-1)\). Jointly averaging the block layout and chord count by the preceding book argument gives 505852826 (weaker than the eight-path bound, but a direct construction from an arbitrary single rooted matching chart).
