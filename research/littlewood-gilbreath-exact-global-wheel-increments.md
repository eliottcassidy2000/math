# The full two-wheel maxima eventually have exact increments

In the positive cap-nine Gilbreath wheel, keep the restrictions at 3,5,7 and avoid multiples of an additional modulus p coprime to 105. The modulus need not itself be prime for this combinatorial statement. Let L_d(p) be the maximum terminal-state displacement in half-gap units and N_d(p) the maximum appended cells, for d=3,4,5, with no confinement assumption.

Use H_3(q) from the [global switching law](https://github.com/eliottcassidy2000/math/blob/9c659a294a2c4bf0a2a5d2e0112bc3bad51df2eb/research/littlewood-gilbreath-cap-nine-global-bridge-span.md), and g_4(q), g_L(q), g_S(q) from the [deeper law](https://github.com/eliottcassidy2000/math/blob/47e8879133a42d6409b46f619c0ea5b55ac3d035/research/littlewood-gilbreath-depth-four-five-sharp-large-prime-amplitudes.md), where q=p mod 105. For all sufficiently large p in each unit class the following increments are **exact**:
```
depth  increase in p  increase in L                       increase in N
  3         105       105 H_3(q)                           18 H_3(q)
  4         210       210 g_4(q)                           44 g_4(q)
  5         105       105 max(g_L(q),g_S(q))                max(19g_L(q),18g_S(q))
```
The span conclusion at depth four also holds with step 105 and half its listed displacement increment. The two-lap *cell* increment is sufficient; the possible collapse of its period is not asserted here. This strengthens the O(1) error laws to constant errors within the appropriate residue classes. It does not give the threshold at which all classes have stabilized.

## Why this is a global transfer

### 1. Finite-graph transfer without fine marks

On a coarse path, give an arc of displacement h and one cell cost $ah-b$, where a/b is the largest attainable cells-per-displacement ratio among the cyclic components allowed. All cycles have nonnegative cost. On depths three and five, every allowed cyclic component has a zero-cost closed lap of displacement 105 at its optimal ratio; at depth four a densest lap has displacement 210. At depth five, first restrict the graph to at most one chosen cyclic component; the finitely many restrictions cover every possible walk by the component census. At depth three both components of a switching path have the same optimal rate, so the full unrestricted graph works even for endpoints on opposite sides of the bridge.

Fix two endpoints. If they can be joined through a cyclic component, arbitrary sufficiently large distances in the correct congruence class are feasible: take a route through a zero-cost lap and pad by such laps. At depth four, also route through a displacement-105 lap, taking it zero or one time to realize the correct class mod 210; it exists in the same recurrent component. The padded route costs O(1). A path with bounded cost and unbounded displacement must visit a vertex of a zero-cost simple circuit: erase cycles, and each erased cycle otherwise costs a positive integer, while both the simple remainder and simple cycles have bounded displacement. Consequently at sufficiently large distances the optimal cost is nonincreasing when adding one appropriate lap, and is an integer bounded below by the least cost of a simple endpoint path. Therefore it stabilizes. This extends the [within-component transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/d260bd935bf45bf2ed1365f3409414d8bf78eb81/abstract-concepts/gilbreath-cap-nine-wheel-exact-large-displacement-transfer.md) and uses the same critical-circuit principle as the [depth-four explicit transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/a753ca29c86711704c24765b7a229fb368fd6509/abstract-concepts/gilbreath-depth-four-exact-two-lap-transfer.md). If no cyclic component is on an endpoint route, all possible lengths are bounded independently of p. For span alone at depth four the existence of a 105 lap is sufficient.

### 2. Cut at every crossed multiple, not at the component bridge

A valid path has strictly increasing lifted sites. Each multiple of p between its first and last terminal sites is strictly crossed by exactly one arc. Since p>9, no arc can cross more than one. The leading span bounds show there are only O(1) such multiples. Translate the path by a multiple of 105p so that the index of its first crossed multiple is among 105 choices. A crossing record consists of the number of crossed multiples, their initial index mod 105, the coarse crossing edges, and the positive offsets of their initial sites from the crossed multiples (each offset is at most 8). There are finitely many records, independent of p. Fix a record and both terminal coarse states. Crossing feasibility in the coarse residue chart now depends only on p mod 105.

Between consecutive recorded edges the two terminal sites lie in the same open cell between adjacent multiples of p; monotonicity means there is no further fine restriction. The endpoint states are fixed and their displacement is p plus a constant. Thus these pieces either become infeasible (acyclic endpoint pair) or have an eventual affine optimal cell count by step 1. In particular if the path changes SCC strictly between two fine marks, this is already included in the endpoint transfer; no extra bridge coordinate has to be tracked.

At the first and last intervals one terminal coordinate is free. Its available offsets from the adjacent multiples are an interval of length p+O(1) with a fixed congruence restriction and fixed exclusions near the start. More explicitly, the first coarse state records d prior gaps: if the first terminal lies x units after the previous multiple, exclude x equal to any suffix sum of those gaps, all in [1,9d]. When p>9d no earlier multiple can be hit by that prefix. At the free right end there is no such restriction. The finite exclusions near the ends are fixed along a residue class. With no crossed multiple at all, both endpoints are free in one cell, with the same start exclusion.

For each fixed endpoint pair, if long routes are possible, take the largest allowable displacement in each relevant residue class (mod 105 or 210). This displacement is affine in p for large p; the exclusions can change its constant by only a fixed amount. The eventual affine cell count is increasing in displacement within each such class. All bounded lengths together have bounded payoff, so none can beat a sufficiently long route in that class. If long routes are impossible, the bounded candidate distances become permanently feasible or infeasible: the permitted offsets live in an interval expanding with p, with only finitely many exclusions attached to the ends. The same argument covers zero crossed multiples with both endpoints free.

Thus each crossing record with fixed coarse endpoints gives finitely many eventual affine possibilities; for large p its optimum is their maximum. Taking the maximum over the fixed finite set of records, and the separate depth-five graph restrictions, again gives an eventual affine value in each class. The leading terms previously proved uniquely specify the slopes, which gives the exact increments in the table.

## Exact checks, not a stabilization cutoff

Direct product-wheel dynamic programming using the [depth-three replay](https://github.com/eliottcassidy2000/math/blob/9c659a294a2c4bf0a2a5d2e0112bc3bad51df2eb/research/littlewood-gilbreath-cap-nine-global-bridge-span.md) gives (extra modulus, exact span, exact cells):
```
113 3966 684
218 7641 1314
323 11316 1944
428 14991 2574
127 7851 1350
232 14361 2466
337 20871 3582
442 27381 4698
137 8322 1428
242 14727 2526
347 21132 3624
452 27537 4722
233 5121 883
338 7431 1279
443 9741 1675
548 12051 2071
```
For example class 32 adds 6405 displacement and 1098 cells per 105 in these checks. The theorem does not infer universal stabilization from these samples. To compute a certified numeric threshold and the constants, tabulate the marked-endpoint transfer (short-length exceptions included), then evaluate the finite crossing records. Nothing in the argument asserts the wheel maxima are attained by consecutive primes.
