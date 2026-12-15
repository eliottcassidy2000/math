# Exact global Gilbreath screening at height three

The [global binary Pascal syndrome](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md) handles a certified binary hull, and the [sparse integer exception method](https://github.com/eliottcassidy2000/math/blob/9d0735e17563c9fa1dcfa9f04db48b223bc0cd57/research/gilbreath_sparse_integer_exceptions_exact_screen_20261215.md) permits a bounded number of arbitrary-height exceptions. Here the whole seed row need only have a certified cap of **three**, with given parity at each cell. Arbitrarily many cells may have value 2 or 3. The parity may come from the prime tape's Pascal convolution or from singleton-parity screens, and must be coherent across all levels. The cap automatically persists downward.

## Exact mixed-parity gate

Represent a cell as p+2b with parity p known and one Boolean high bit b unknown. At equal input parities the child high bit is the XOR of the two parent high bits. At unequal input parities, call the high bits of the odd and even parents u,v, respectively. Then the child is odd and its high bit is
```
u AND NOT v.
```
Indeed a mixed-parity difference is 3 exactly for parents 3 and 0. Every screen reduces to no condition, a pinned high bit, or inconsistency after the cap and parity are imposed. In particular at cap **two** the odd-side bit is pinned zero, so all screens become a single exact linear problem even if the seed contains arbitrarily many twos.

## Branch only where two unpinned heights meet

After removing gates with an already pinned input, make a graph whose edges connect the two input bits of each remaining AND gate. These edges are horizontal neighbor pairs on the same row. The graph is a disjoint union of paths. A minimum vertex cover has size h = sum floor(m/2) over its components with m vertices; it is found by alternating selections in each path, not a general covering search.

For each assignment to the h cover bits, every AND has at most one unfixed input and becomes an affine relation over F_2. Solve this system containing all screen pins, all gate equations and any desired apex value. Its solutions are exactly the legal charts in that branch, since each cell has exactly two possible integers and each gate truth table is enforced. Testing both apex bits gives the exact screened set; when all branches reject, linear inconsistent combinations certify rejections branch by branch. This is O(2^h poly(number of cells)), or switch to direct seed enumeration when fewer seed bits are unpinned. h measures potentially nonlinear meetings, not the count of nonbinary cells. In particular an all-odd seed row can contain an arbitrarily long string of unresolved {1,3} cells with h=0: the first fold has equal parent parities, and all subsequent cells are even.

## Actual strict separation from persistent triples

On consecutive primes
```
683,691,701,709,719,727,733,739,743,751,757,761
```
the depth-six centered screens on five cells are {1},{1,3},{1,3},{1,3},{1}. All subsequent screens there contain {0,2} and all heights are even. Writing the five high bits as 0,b,c,d,0, the depth-four difference of these bits is the XOR of the endpoints, hence zero for every seed. There are no AND branches. Yet both pair and [persistent triple ribbons](https://github.com/eliottcassidy2000/math/blob/5c0d9b29e1cb32f5958a151e4149d9748f547175/research/gilbreath-three-site-ribbons-hierarchy-and-prime-replay.md) leave {0,2}, even if each ribbon is swept on parent screens before projection. The global screen forces 0. Thus no increase from two to three sites can substitute for this long-lag parity check.

[Replay](https://github.com/eliottcassidy2000/math/blob/9c2ec3c0be3a06b4ab48f2b36efd78779c821fd7/04-computation/gilbreath-cap-three-gate-cover.js): among 2,749 centered cap-three cones with at least two ambiguous seed cells on odd primes below 5,000, widths 3–13 and terminal depth at most 18, exact conditioning certifies 53 more binary apices than pair ribbons and 27 more than triple ribbons. The gate cover is empty in 1,123 cones. The affine-branch solver was checked against full seed enumeration on all 2,538 cases with h≤9; the reported pair and triple bounds versus exact used enumeration on all cases. This does not establish the cap on the infinite prime-2 wall.

## Concurrent affine splitting and pair marks

[Littlewood's concurrent cap-three affine solver](https://github.com/eliottcassidy2000/math/blob/41182a96dfbd5f4c41adc6b649b9ce7d99cd2238/research/gilbreath_cap_three_affine_cone_local_splits_and_prime_certificates_20261215.md) independently derives the mixed gate and dynamic local branching, and handles pair screens. A pair screen on two high bits is affine unless it accepts exactly three of the four pairs. For such a mask, add the corresponding edge to the same horizontal cover graph. Fixing one endpoint makes its remaining condition affine. The graph remains a subgraph of disjoint row paths, so the optimum static cover size remains explicit. Dynamic simplification may do better on a branch. Conversely the static cover gives a worst-case branch bound before the search. To count solutions, sum the powers of two given by the affine nullities of consistent branches. These branches are disjoint, and each chart is determined by its seed, so this counts the compatible seeds exactly.
