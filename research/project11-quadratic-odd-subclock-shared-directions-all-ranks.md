# All marked ranks for quadratic–odd Frobenius subclocks

Extend [Cauchy's exact two-plane census](https://github.com/eliottcassidy2000/math/blob/671781f46d46c3ae5e8fc9f6e4ef03c78bd2674d/research/project11-quadratic-odd-subclock-two-plane-exact-census.md) and [Hadamard's marked annihilator rule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/324a9878a9391345fddfcbfe8b5c90ca76ca2faf/notes/project11-two-omitted-subclocks-shared-stable-directions.md). Let K=F_q, H=F_(q²), J=F_(q^b) for odd b≥3, E=F_(q^(2b)), and keep the same marked K-subspace B⊂E of rank r≥1. Let t be the H-dimension of the largest H-linear space contained in B.

**Classification.** If B lies in a scalar J-line, the common independent read space (HB∩JB)/B is zero. Otherwise it is naturally a copy of B modulo its largest H-subspace, of K-dimension **r−2t**. For each choice of generator θ∈H−K, the coordinate map is b mod core ↦ θb mod B; changing θ only rescales that marked quotient by a K-unit. Thus an odd-rank packet not in a scalar J-line always retains an odd number of common directions, whereas an even packet retains an even number. At rank three the one-direction case omitted by rank two reappears, with an exact count. Pooling the raw banks is different: the two omitted phase cosets meet in one phase by CRT, leaving the quotient of dimension 2b−r.

## Core and exact closed census

Since E/J is quadratic, JB is a scalar line or all of E. In the line case scale B into J, and use E=H⊗_K J to get HB∩J=B. In the other case JB=E. Now HB=B+θB, and C=B∩θB is H-linear: if x=θy lies in B with y in B, then θx=θ²y lies in B by the quadratic relation, and also lies in θB. Every H-linear subspace in B lies in C. This proves the named quotient formula.

Write d=r−2t. The number of rank-r marked K-subspaces with H-core of H-rank t is
```
N_t = [b choose t]_(q²) · ∏_(0≤i<d) (q^(2(b−t))−q^(2i))/(q^d−q^i),
0 ≤ t ≤ floor(r/2),        d ≤ b−t.
```
Choose C, then work in the quotient E/C. There B/C has no nonzero H-subspace; its K-basis must be independent over H because its H-span dimension is d (use the same intersection identity). Conversely every H-independent ordered d-tuple spans a K-subspace with zero H-core. Divide by the number of ordered K-bases. This construction is exact, not an independence heuristic about the two fields.

The scalar J-line exception lies entirely in t=0. It has
```
L_J = (q^b+1) [b choose r]_q
```
members (zero for r>b), since the scalar J-lines partition E minus zero and any B of positive rank lies in at most one. Send these members from predicted value r to value zero. For r≥2, all the remaining dimensions of the form r−2t with feasible t occur: for t>0 the packet cannot be a J-line, and at t=0 choose independent vectors over H starting with 1 and some c outside H∪J. Add the zero exception if r≤b. At r=1 every packet is exceptional.

At q=2,b=3, across ranks:
```
r=1:     63 at 0
r=2:     84 at 0, 567 at 2
r=3:      9 at 0, 315 at 1, 1071 at 3
r=4:     21 at 0, 630 at 2
r=5:     63 at 1
r=6:      1 at 0.
```
The rank-three 9/315/1071 split has the same mechanism as [the six-phase rank-three erasure census](https://github.com/eliottcassidy2000/math/blob/8e2cc7e7fc95aaad06ce484ade90a878f0851a2b/research/project11_degree_six_rank_three_binary_frobenius_complete_census.md): the nine are scalar cubic lines, the 315 have an H-line, and the 1071 have full H-span rank three and no cubic-line obstruction. The experiments ask different questions, but they measure the same classification on these packets.

## Which failure dominates a large field?

For fixed q,r≥2 as odd b tends to infinity, all but a small fraction attain the maximum r common directions. The two exceptional mechanisms are disjoint. For a uniformly random rank-r K-packet,
```
Pr(scalar J-line) = q^(−b(r−1)) (1+O(q^(−b)));
Pr(nonzero H-core) =
   ((q^r−1)(q^r−q)/(q²−1)) q^(−2b) + O(q^(−4b)).
```
The first estimate is the exact J-line count divided by [2b choose r]_q. The expected number of H-lines contained in B is ((q^r−1)(q^r−q))/((q²−1)(q^(2b)−q)), by choosing a fixed two-dimensional K-line carrier and counting extensions. The error between this expectation and the probability is bounded by the expected number of pairs of distinct H-lines in B. Distinct lines span a four-dimensional K-space, giving O(q^(−4b)) for fixed q,r. Thus the odd-degree exception dominates at rank two, both compete at rank three, and quadratic-core loss dominates above rank three.

[Independent finite replay](https://github.com/eliottcassidy2000/math/blob/9f28d5db1d5c4986e41b12c049b037cff60dfa86/04-computation/project11-shared-subclock-directions-all-marked-ranks.js) enumerates all 2,824 nonzero subspaces over F_2 inside F_64 and compares the formula to actual scalar extensions. This is a fixed marked comparison in one residue field, not a distribution of the source witness or an integral gluing construction.
