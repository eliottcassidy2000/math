# Gilbreath pair ribbons: keep the actual shared middle

The [centered screens](https://github.com/eliottcassidy2000/math/blob/4762b09a57ae678de65ff92151cab746891a4e96/research/gilbreath-centered-gcd-shared-run-screen.md) give finite sets S_i(t) containing each half-gap fold. The [hole-preserving unary relaxation](https://github.com/eliottcassidy2000/math/blob/15eed7d11ab53063eb75de6df0a642f7be130d5a/research/gilbreath-centered-gcd-keep-holes-through-folds.md) propagates whole sets but can use different values of the same hidden middle in consecutive parents. Replace a unary set by a ribbon of allowed adjacent pairs R_i(t).

## Exact shared-parent step

Initialize R_i(2)=S_i(2)×S_(i+1)(2), the same starting information as the unary baseline. At each subsequent depth, join R_i and R_(i+1) on their shared value y. Every matched triple (x,y,z) yields the pair (|x−y|,|y−z|); keep it if both child screens accept. No claim is made that all retained triples lift to the original prime tape. By induction every actual pair survives. Projecting to one coordinate gives a subset of the independent-parent set because marginalizing first removes the equality condition. The relation can be indexed by y; under cap H each step takes at most O(N(H+1)^3) pair operations and O(N(H+1)^2) storage, and singleton seams can be streamed as fixed separator values. This is the constructive counterpart to [the local shared-middle extremum](https://github.com/eliottcassidy2000/math/blob/54c4e8288f08796f7ff1ec62ac548cc0ccb77c0d/research/gilbreath_shared_middle_fast_exact_extremum_20261215.md): that shortcut can compute a cap, while the ribbon retains enough information for the next fold.

**Actual prime window.** For 83,89,97,101,103,107, the half-gaps are 3,4,2,1,2. At depth two the screens give {1},{1,3},{0}. The next children individually can be {0,2} and {1,3}, but the only joint pairs are (0,1) and (2,3), both folding to 1. Unary propagation also retains 3, which would require the same middle to equal 1 and 3. This is already a newly certified binary cell, not merely a tighter nonbinary cap. Equivalently, when the shared middle is at least both outer sentinels, the two-fold output is |x−z| regardless of that middle.

## An exact whole-layer strengthening

The current parent ribbon represents the relaxed parent words satisfying every adjacent pair constraint. To enforce *all* child screens on these words, first filter each parent edge (x,y) by |x−y| in its child screen. Then sweep left to right and right to left, deleting pairs without a matching shared endpoint. Because the constraint graph is a path, the surviving pairs are exactly the ones extendible to a full relaxed parent word. Moreover every matched consecutive pair of surviving edges extends: use the first edge's left extension and the second edge's right extension. Thus after this filtering and sweep, the adjacent projections of the child word are exact **for that one layer and input relaxation**. Repeating a pair projection between layers can still forget higher-arity correlations.

Sweeping only *after* child projection is weaker in general. Example parent edge sets
```
left: (2,0),(2,2),(5,4)
middle: (0,1),(2,3),(4,5)
right: (1,1),(3,5),(5,6)
```
and child screens {1,2},{1},{1,2}. All three original parent branches are possible. The only whole branch satisfying every child screen has output (1,1,1). The separate child-pair projections nevertheless each include a value 2: the left projection uses middle edge (0,1), the right projection uses (2,3). They appear to agree on child value 1. A postprojection sweep cannot recover the identity of the parent separator. This proves why the order of gluing and projection matters even when the finite prime scan does not exhibit this extra strengthening.

## Finite replay

[Reproduce the run](https://github.com/eliottcassidy2000/math/blob/3990d5abac9b3e9c95eb06bf883bf4cf09f2891d/04-computation/gilbreath-centered-shared-input-pair-ribbon.js). Odd consecutive primes below 100,000, at depths 3–48, with only centered screens as the depth-two input: pair ribbons delete at least one candidate at 330,039 cells relative to the unary hole-preserving relaxation, improve 329,705 upper endpoints and 100 lower endpoints, and newly certify 19,549 cells as ≤1. Actual entries were checked against the new sets at all tested cells. Neither a postprojection row sweep nor the exact one-layer parent sweep improved the reported marginals further on this scan. All counts concern interior windows on a finite tape. They do not control the anchored prime-2 wall at arbitrary depth.

## Stronger comparison: repeat the shared-middle scalar join at every depth

A stricter unary comparator keeps each scalar set U_i(t), but estimates every depth t≥4 by joining triples x,y,z in U(t−2), requiring |x−y| and |y−z| to be in their already-computed two U(t−1) sets, then applying the depth-t screen. This repeats the two-fold local repair at every possible site and level. It still discards each adjacent relation after projection.

Against this stronger baseline, the same pair ribbons remove at least one candidate at 19,740 cells, tighten 19,666 upper endpoints and 12 lower endpoints, and newly certify 2,031 binary cells. The first strict upper gain is at depth five on primes 199,211,223,227,229,233,239: the repeated scalar join leaves {1,3}, while the persistent ribbon forces {1}. [Independent comparator replay](https://github.com/eliottcassidy2000/math/blob/2e646ef9dadb493166658607721f798dd75bd683/04-computation/gilbreath-pair-ribbon-versus-repeated-two-fold-joins.js). All comparisons use the same starting screen and check that the actual difference entry survives.
