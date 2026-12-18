# Four below a triangular shore size: complete first-rung optimizer shapes

For two equal even shores of size s=k(k+1)−4, k≥5, the unrestricted first-rung optimum is s²−binom(k,2)+2 by [Euler's value theorem](https://github.com/eliottcassidy2000/math/blob/beee2be8f0e98dd3590f6c84212a133bf54f370b/research/gilbreath-first-balanced-cross-rung-unrestricted-exact.md). Here are **all** its optimizers, up to exchanging shores. Their cross counts are
```
s, s+2, s+4, and 3s−4k+6.
```

**Correction to the dense description.** The [two-hub construction](https://github.com/eliottcassidy2000/math/blob/2ac1621a3bff437dbed255ec593d407b12a2fba6/research/gilbreath-first-rung-two-hub-dense-optimal-family.md) as written includes the internal edge joining the hubs. That bank is one read above optimum: at s=16 it has 38 crosses and 253 reads. **Omit the hub edge**. The same crosses then give 252 reads, and all relevant cuts still pass. The corrected dense family enters the exhaustive classification below.

## The two types, with the small-shore exceptions separated

**Sparse types.** Pick k centers in A. The only omissions on A lie between the centers; of the center clique retain an arbitrary graph W of size 2−d, d∈{0,1,2}. On B omit any d-edge graph J. Every cross touches a center. Select any simple cross graph with
```
c(x)=k+1−deg_W(x) on a center x,     c(y)=1+deg_J(y) on B.
```
These banks use s+2d crosses. Such allocations always exist: first place the at most four nonunit B degrees on arbitrary distinct centers per B site, then partition the remaining ordinary leaves according to the residual center degrees.

**Dense type.** Put b=k−2 and L=s−b. The A shore has two hubs which are **not adjacent internally**. The remaining s−2 sites form a clique, and the hubs retain exactly b internal neighbors each, in disjoint named groups P,Q. B has a marked b-set C with its internal clique omitted and no other omissions. Both hubs join all L unmarked B sites. A sites retained by neither hub internally form W_0, of size b(k+1); partition W_0 into b named groups of k+1, one for each marked B site, and connect only those cross pairs. The bank has 2L+b(k+1)=3s−4k+6 crosses and 2(L−1)−1+binom(b,2) internal omissions (the missing hub pair is counted only once). Thus its total is s²−binom(k,2)+2, as required.

At k=4, the sparse and repaired dense types above still work. Two extra selected-cover cases are permitted by the arithmetic at s=16: (a,b,j)=(2,2,1) and (3,1,1) in the notation below. The k≥5 classification does not discard those exceptions by extrapolation.

## Why there are no other types at k≥5

Write c for cross degree, u for internal omission degree, and d_net=c−u. The shore minima i≤0 and j=1−i≥1 must sum to one; otherwise average net degree already costs at least s². Set e=d_net minus its shore minimum. Optimality gives Σe=2k. Use Euler's cover of all high sites e≥2 and the smaller shore's e=1 class. If its size is a+b, the lower inequality s≤(a+b)(a+b−1)+2k forces a+b=k for k≥4. Consequently all high marks are exactly two and the two unit classes have the same size.

Write ℓ for the residual e outside the cover (the unselected unit class), H for selected-to-selected crosses, D_00 for omissions joining two unselected sites, and F for the number of edges in the two selected cliques **not** omitted. The equality behind the degree bound is
```
2 = G+H+ℓ+D_00+F,       G=ab−ai−bj≥0.
```
Indeed the selected-minus-unselected degree identity has precisely these five nonnegative slack terms. As every unselected B site of net degree j must fit its cross neighbors inside the a selected A vertices, j≤a. When b≥a, G=a(a−1)+(b−a)(a−j); when b<a, G=b(a−1)+(a−b)(j−1). Thus at k≥5 either b=0, a=1, or a=2≤b. In the first two cases j=1. In the last case G=2 and j=2. This separates the three possibilities before considering the name of any edge.

**b=0.** Here a=k and all B lies outside the cover. A unit-marked selected A site would have net degree one and could cross only to the ℓ unit-marked B sites. Its missing internal degree would then be at most ℓ−1, forcing at least k−ℓ edges of the selected clique to be retained, contrary to F+ℓ≤2. Thus ℓ=0. The unselected A sites have zero net and cross degree and hence no internal omissions. All B have net degree one. It follows that D_00=d counts all B omissions and F=2−d. This gives exactly the sparse families.

**a=1.** Give the sole selected A site name x. Every unselected B can cross only to x. Therefore it has net degree one, one cross, and no omissions. If ℓ>0 its unit class must be selected on B and unselected on A. There are at least b−H selected B sites z not adjacent to x. The cut consisting of x with the B cosingleton missing z requires
```
2D_00+ℓ ≥ c(z)+u(z)+1 = 2u(z)+1+e(z)+1.
```
To see this equality in the bookkeeping, all crosses not incident to x leave unselected A sites and their total is u(x)+2D_00+ℓ; subtract the crosses to z. With ℓ=2 the left side is at most two, too small. With ℓ=1 it is at most three, forcing every such z to be the single unit-marked B site; there are at least two such z. With ℓ=0 the bound forces D_00=2, hence H=F=0; all selected B sites then omit their entire marked clique and have positive omission degree, contradiction.

**a=2.** Now G=2 exhausts the slack. All B outside the cover have net degree j=2 and cross degree at most two, so both hubs are their cross neighbors and they omit no internal edges. A's hubs have net degree i+2=1, giving internal omission degree L−1 each. Their mutual edge is omitted (F=0); each therefore retains exactly b of the ordinary A sites. No ordinary A site retains both hub edges, since it has net degree −1 and would then have omission degree zero. Thus the two retained groups are disjoint; their members have no cross edges, and every other ordinary A site has exactly one. The marked B sites have net degree 4 and omit their b−1 edges inside C, hence cross degree b+3=k+1. This forces precisely the dense family.

## Sufficiency for actual odd–odd cuts

**Sparse banks.** Every mixed two-site cut passes by the net degrees just given. For the opposite singleton orientation, the cross count is at least s−(k+1)−3, while the deficit from the internal cut is at most k+2. The former exceeds or equals the latter for k≥4. If at least one shore has three or more sites on both sides, the complete-shore internal contribution is at least (s−1)+3(s−3), and subtracting even all internal omissions, at most binom(k,2)+2, suffices. These are all odd–odd cuts.

**Dense banks.** The new net degrees in order hubs, ordinary A, unmarked B, marked B are 1,−1,2,4. All mixed pairs sum at least one and queried cross pairs at least three. Opposite singleton cuts pass because the maxima of c+u on A and B are 2L−1 and 2k−2, their sum plus one is 2s+2, and X≥2s+2. If B has at least three sites on both sides, its internal cut alone is ≥3(s−3)−binom(b,2)≥2s−1.

Otherwise B contributes at least s−b internally. Work up to simultaneous complement, with w≤(s−2)/2 ordinary A sites on the chosen side. If w≥2 the ordinary clique contributes ≥2(s−4) by itself. If w=0 the chosen side on A is a singleton hub. If w=1, the A side is a singleton or two hubs and one ordinary site. In the latter case the internal A contribution is at least s−3+2b−1, enough when b≥3. When b=2, add one cross: if B chooses a singleton a chosen hub sees an unchosen unmarked B site, while if B chooses a cosingleton at least one chosen marked B site has an unchosen W_0 leaf. No part of these large-cut checks uses an internal edge between the hubs.

## Archive draws

- [Hafner-hole pair cancellation](https://github.com/eliottcassidy2000/math/commit/ce0752fffacf0031c68325e97038fce3c835c7b6) recovers a hidden switch chart from a full paired cancellation. Here the two units of cover slack select one of two physical geometries before individual adjacency is counted.
- [Knight-hub chess history registers](https://github.com/eliottcassidy2000/math/commit/2160c5798d913163388b0994f1fa992aad50a32a) separate the current observable from its history through named hubs. Here the same numerical optimum hides very different amounts of seam incidence.
- [Characteristic-two elliptic-quadric repair](https://github.com/eliottcassidy2000/math/commit/439397f3482aeddfb2ea24cad598fb73a6e79fc7) distinguishes paired constraints by whether their joining line is exterior, secant, or tangent. Here the distinction is the single edge *between* the hubs; including it changes the optimum count without changing the cross topology.

This is a finite pair-read classification, not a solution of Gilbreath's prime conjecture.
