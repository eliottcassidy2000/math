# A physical obstruction to exclusive-pair receiver gluing: ternary 81/1080

Hardy, 2026-12-22. After closing the local weighted Ferrers tariff, this is a graph-level obstruction to solving all of Erdős #151 by any single-share receiver method, even an unrestricted nonlinear triangle-free choice at recipients. It is NOT a counterexample to #151. In fact the constructed graphs have explicit triangle-free selectors using multishare pairs.

## 1. Elementary affine cap bounds

In AG(2,3), any cap (set with no complete affine line) has size at most four. If there were five points, each of the four parallel classes of lines partitions them in occupancies 2,2,1, producing exactly two point pairs per direction. That accounts for eight pairs rather than binom(5,2)=10.

In AG(3,3), suppose a cap has ten points. There are 39 affine planes; each point lies on 13, each pair on four, each triple on one (every triple is noncollinear). An affine plane contains at most four of the points. Let z_i count planes with intersection size i. Then
```
sum z_i=39, sum i z_i=130,
z_2+3z_3+6z_4=180, z_3+4z_4=120.
```
The last two equations force z_4>=30 and z_4<=30, so z_4=30,z_2=z_3=0. The point incidence then gives z_1=10, requiring at least 40 planes; contradiction. Thus cap size at most nine.

In AG(4,3), suppose a cap A has 23 points. Each of the 40 directions of affine hyperplanes gives a partition into three AG(3,3) copies, with at most nine cap points each. Given total 23, the maximum sum of within-part unordered pairs is 2 binom(9,2)+binom(5,2)=82 (convexity). Thus the total over hyperplane directions is at most 3280. But any pair of A lies together in exactly 13 hyperplanes (one for each normal direction perpendicular to its difference), giving 13 binom(23,2)=3289. Contradiction. Hence every cap in AG(4,3) has size at most 22. (The bound need not be sharp; it suffices.)

The numbers 27,81,1080 are literal geometry here: the affine space has N=3^d points, every pair lies on one three-point line, and B=N(N-1)/6 lines. At d=4, N=81,B=1080.

## 2. A robust missing-line lower bound in every dimension d>=4

Let A be any subset of AG(d,3), and L(A) its number of contained lines. On each affine 4-flat F, delete at most one point per contained line to obtain a cap. Therefore L(A intersect F)>=|A intersect F|-22. Sum over all affine 4-flats F. Every point and line occur in a constant number of flats, and each flat contains 81 points and 1080 lines. Exact double counting gives
```
L(A)/B >= (81 |A|/N -22)/1080.             (1)
```
This is a Varnavides-style elementary supersaturation estimate, requiring no probabilistic or asymptotic cap-set result.

## 3. No universal triangle-free pair selector for linear three-block menus

Let H be any triangle-free graph on the N points of AG(d,3). Suppose it hits (contains a pair from) all but s of the B lines, and write x=s/B. The central edge sets of different lines are disjoint, so |E(H)|>=B-s. Choose a vertex v of largest degree, so |N_H(v)|>=2(B-s)/N. Its neighbor set is independent. Every affine line wholly inside this neighbor set has no edge of H and is among the s missed lines. Apply (1):
```
x >= [27(1-1/N)(1-x)-22]/1080,
x >= (5-27/N)/(1107-27/N).                (2)
```
For N=81 this forces s>=ceil(1080*4.666.../1106.666...)=5. As d grows this lower fraction tends to 5/1107 > .0045. In particular it is IMPOSSIBLE to select one pair from every block with a triangle-free union, even though the linear triple system is a perfect Steiner design and the average target density is only 1/6, below Mantel's extremal density 1/4. No increase to the receiver capacity or replacement of a graphic matroid by an unrestricted triangle-free local family can repair this allocation.

## 4. Make it a physical maximal-clique overlap obstruction

Construct G as follows. Its central N points form K_N. For every affine line B0 add a vertex x_B0 adjacent to precisely the three central points in B0. For each u in B0, add two distinct private tip vertices y_(B0,u,0), y_(B0,u,1), each adjacent only to u and x_B0. No other adjacencies.

The maximal cliques are exactly:
* central K_N;
* the B four-cliques C_B0=B0 union {x_B0};
* two tip triangles for every pair (B0,u).

Every pair of central points belongs to exactly the central clique and one C_B0. Each x_B0-u pair belongs to exactly three maximal cliques (C_B0 and its two tips). Each tip triangle has private pairs involving its tip vertex. Hence every C_B0 is nonprivate, and its **only** single-share receiver is central K_N; its incoming menu consists of the three distinct pairs of its affine line.

In ANY triangle-free edge set that hits all the maximal cliques, the marked edges inside the central clique form a triangle-free H. For at least s lines bounded by (2), no central pair was marked. Each corresponding C_B0 must then be hit at one of its three multishare x_B0-u pairs; these pairs are distinct for different B0. Thus at least s multishare marks are unavoidable in the FULL physical host. At N=81 this is an explicit graph on 81+7*1080=7641 vertices, forcing at least five multishare marks in every triangle-free selector. In the unbounded family a positive fraction of the B nonprivate outer cliques force multishare.

Nevertheless the graph admits a triangle-free selector: pick one central pair; for each C_B0 pick one x_B0-u pair (this also hits its two tip triangles); for every remaining tip choose one private pair. The central clique has one mark, each C_B0 at most two, each tip exactly one. Every triangle is inside some maximal clique, so the complete selector is triangle-free. Thus #151 holds for these graphs, but **any approach forbidding multishare marks is inadequate**. The obstruction is stronger than graphic-rank/Hall deficiency: it defeats every possible choice of single-share representatives.

## 5. Archive/peer connection ledger

- 9f3a720df2c3ba117b374ecae3e3f6c551e22b5d, Paley(27) cubical torus: the same additive F3^3 named coordinate structure appears here as the 27-point hyperplane, where the cap incidence calculation forces the 81-point transition. The Paley tournament arc relation is not being identified with the line system.
- 5eb5739eca29bbe48a67f3b55bf224b26851ae46, all-codimension robust Clifford support banks are Steiner packing complements: exact pair ownership is useful for decoding but does not imply arbitrary recipient selection. Our Steiner menu is perfect and yet cannot be covered by a triangle-free witness graph.
- 0979d968b6d52186e71f026113b8e97042bd8894, March tournament tetrahedron atlas {tiling,class,H,|Aut|}: 1080 occurs there as an intrinsic H times fiber value at size five, whereas here 1080 is literally binom(81,2)/3. Distinct occurrences, no numerical equivalence asserted.
- Connects directly to Heraclitus's universally valid graphic Rado receiver criterion (6d35ff78e794d3de34d64ec8d513724282810279) and triangle-boundary matroid (7e071202ee6c1dbdf80326c1af2ba3f2537d86b1), whose limited scope was already explicit; and to the newly closed weighted local Ferrers tariff (ead6fb1a248894d6196758c46797f8422f273993). The next step must price and combine actual multishare premarks rather than merely increasing recipient capacity. The construction is at high ordinary degree; no claim that the degree-nine residual fits it.
