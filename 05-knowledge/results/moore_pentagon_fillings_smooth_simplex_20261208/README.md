# Moore pentagon fillings, smooth spheres, and the critical simplex shelf

This extends the [Moore spectral simplex and golden trace](../golden_quintic_moore_simplex_dimensions_20261207/README.md) and the [reciprocal rank splits](../dyadic_simplex_rank_splits_20261207/README.md). It also takes up Keita Allen's attached *Complexity Analysis of Computation of Homotopy Groups of Spheres* (2022), especially §6.1: the next stage uses a mapping cone and an attaching cocycle, not a count of simplices. The new calculation below makes that distinction explicit on the very same Moore graph.

## One Moore graph, different homotopy types

Let G be a diameter-two Moore graph of degree d≥2. Its order is N=d²+1, its girth is five, and nonadjacent vertices have a unique common neighbor. Fix a root v. The breadth-first tree is canonical: join v to its neighbors, and every distance-two vertex to its unique parent. All remaining edges are between leaves of different branches. Thus every non-tree edge closes a unique pentagon through v, using only tree edges otherwise. Conversely these are all pentagons through v.

Attach disks along just the pentagons through v. The result is contractible: collapse the spanning tree and the attached disks kill the independent loops one by one, with degree one. More explicitly the resulting presentation complex has one generator per non-tree edge and one degree-one disk per generator. Now attach any m of the pentagons avoiding v. Since every new attaching circle lies in the contractible previous root filling, the result has homotopy type a wedge of m copies of S². In particular π₂ is free abelian of rank m. This works for every m from zero to the full complement. The one-skeleton never changes. The integral boundary matrix in this rooted cycle basis is [I | B], so an explicit kernel basis subtracts the unique root-basis expansion from each additional face. No heavy homotopy computation is needed for this stage.

To count hinges, take neighbors a,b of v. For every child x of a the unique common neighbor of x and b is a child y of b, giving the pentagon v-a-x-y-b-v. Uniqueness also holds in reverse, so these pentagons form a perfect matching of the two branches, of size d−1. It follows that the number of pentagons through v is d(d−1)²/2, and the total is Nd(d−1)²/10. The entire pentagon filling therefore has π₂ rank d(d−1)²(d²−4)/10.

| Graph | Degree | Local affine simplex dimension | Root pentagons | All pentagons | π₂ rank of full filling |
|---|---:|---:|---:|---:|---:|
| Pentagon | 2 | 1 | 1 | 1 | 0 |
| Petersen | 3 | 2 | 6 | 12 | 6 |
| Hoffman–Singleton | 7 | 6 | 126 | 1260 | 1134 |
| Hypothetical Moore graph | 57 | 56 | 89,376 | 58,094,400 | 58,005,024 |

The link at a vertex of the full pentagon complex is K_d with d−1 parallel copies of each edge. For d≥3 its vertices have degree (d−1)², so this full complex is not a surface. The affine spectral simplex, its boundary S^(d−2), and this actual pentagon link are three different objects. The empty contractible filling does not mean “no exotic smooth structure”; no smooth manifold has been produced here.

## A sharp information test on the marked faces

Let M have rows indexed by vertices, columns by pentagons, with M(v,C)=1 for membership. Two adjacent points lie on (d−1)² pentagons: in the link, count edges incident with the marked neighbor. Two nonadjacent points lie on d−1: each pentagon containing them must use their unique common neighbor on its length-two arc. Thus, writing A for adjacency, k=d(d−1)²/2,
    
    MMᵗ = (k−d+1) I + (d−1)(d−2) A + (d−1) J.

For d>2 this recovers labeled adjacency from the unsigned pair counts. Yet the span of the face columns has dimension 1 on C₅, only 6 on Petersen, and all N for d=7 (and would have all N for d=57). Indeed, the smaller centered eigenvalue for d>2 is (d−1)(d−2)(d−√(4d−3))/2. It vanishes at three, not at seven. Petersen is an example of exact recovery of the skeleton and simultaneous loss of four linear observer directions. This mirrors the distinction in Allen's construction: knowing a compressed description even faithfully at one stage is not the same as carrying the next attaching map. Neither MMᵗ nor a face count specifies the signed oriented attaching chains in an arbitrary incidence system.

## Where the smooth dimensions and the simplex ranks meet

The proven positive smooth Poincaré dimensions are 1,2,3,5,6,12,56,61. [Wang–Xu](https://annals.math.princeton.edu/2017/186-2/p03) give the odd exclusion and the 61-dimensional result; [Behrens–Hill–Hopkins–Mahowald](https://arxiv.org/abs/1708.06854) give the even exclusion below 140 apart from the unresolved 4-dimensional case. Exhaustion in all even dimensions remains conjectural. Smooth uniqueness is not computed by ordinary homotopy groups: those are the same for all homotopy n-spheres. The link to stable stems in the cited work is through smoothing and surgery invariants, not an assertion that all the relevant stable homotopy groups vanish.

- Every allowed Moore local affine dimension belongs to the smooth-positive list: 1,2,6, and conditionally 56. This is a one-way numerical overlap. Degrees 4,6,13,62 that would generate the other four smooth dimensions are excluded by the [Moore spectral integrality test](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf). With t=√(4d−3) integral, the multiplicity difference implies t divides d(d−2), hence t divides 15 since 16d(d−2)=(t²+3)(t²−5). The irrational case forces d=2 by equal conjugate multiplicities and zero trace. Degree 57 remains open.
- (2,3,6) is the unique strictly increasing reciprocal triple of integer ranks ≥2 with sum one: the first rank must be two, then the second must be three rather than four or higher. This is both the zero angular defect of the Euclidean triangle with angles π/2,π/3,π/6 and the critical tuple-count exponent for simplex denominations. Neither identifies Moore degree with dimension; substitution of 7 for 6 changes the exponent to 41/42.
- The split 1/18+1/36=1/12 is exact for counting exponents, not for equal counts or homotopy. At the first nontrivial tier, ranks 18 and 36 contribute 19 and 37, so their sum is 56. The critical (2,3,6) shelf first misses 61; the new contribution repairs it by 61=19+37+3+1+1. Independently Petersen has 12 pentagons and golden trace row sum D₅(3)=123=2·61+1. This gives the same practical lesson in two distinct settings: a conserved coarse invariant need not preserve the placement or attachment of the next piece.

The productive metagraph question is now precise: retain the signed boundary word of each pentagon (including marks for separate edge incidences), pick a spanning tree, and compare the subgroup generated by the resulting words to what pairwise incidence alone predicts. In the Moore model the root pentagons form a canonical integral basis; a tournament metagraph would need a genuine substitute for the unique two-step parent before this can be used there. No statement about exotic spheres or tournament counts follows from the numerical matches.

Run `node replay.js` for the three actual Moore graphs, the rooted integral cycle-basis check, the pair-incidence test, and the simplex repair.
