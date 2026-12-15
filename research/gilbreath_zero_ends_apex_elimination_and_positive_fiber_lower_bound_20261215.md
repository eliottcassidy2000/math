# Eliminate the zero-ended apex; positive fibers still force many equality tags

**Proved for the centered-screen relaxation, with exact consecutive-prime fixtures.** Not an assertion about an alternate realization of the same primes, an unconditioned all-fiber support bound, or the infinite left wall.

The [389 one-bit certificate](https://github.com/eliottcassidy2000/math/commit/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f), [path matching for reusable relations](https://github.com/eliottcassidy2000/math/commit/d2448dd90294e8e747fc1413ae19322210e7554f) and [interval coloring for the zero-difference scalar](https://github.com/eliottcassidy2000/math/commit/79e7a98e36614bb3eec74bb36740a9722d33c9ce) price equality joins. [The simultaneous arbitrary-pinned-end treatment](https://github.com/eliottcassidy2000/math/commit/a211780c54487fb7974b62d19d9aea51a065e030) gives a more general oriented cap and exact screen intersection. Here we drop the join for a terminal scalar, and show the equality-tag lower bound persists at a *positive*, even *actual*, middle difference when the requested output is only that fiber's scalar support.

## Exact arithmetic elimination

Start at screened seed (0,x,y,0), with arbitrary individual centered screens on the two seeds, all three entries one level down, both arms two levels down, and the apex. Fix d=|x−y| and write u=min(x,y). For orientation x≤y the rows are
```
(0,u,u+d,0)
(u,d,u+d)
(|u−d|,u)
|u−|u−d||
```
For the other orientation reverse both nonscalar rows and the seed. Thus the scalar map is d for u≥d and |2u−d| for 0≤u≤d. In particular, for integer u it is identically 0 in the d=0 fiber and identically 1 in the d=1 fiber, conditional on feasibility.

A centered screen for a hull with first height a₀, height range H, and G=gcd(a_j−a₀) is the singleton {0} if G=0, otherwise the interval [0,H] intersected with one residue class modulo 2G. The residue is G times the Pascal parity of the normalized hull (a_j−a₀)/G at the address. At positive depth the constant a₀ cancels in Pascal parity. This is the inherited screen; it is a necessary test, not exact reconstruction of the actual seed.

On each orientation split u at d/2 and d. All gate values on a piece are affine functions of the integer u. Substitute them into their existing screens. Each yields a clipped interval plus one linear congruence (or an equality), solved by a gcd reduction and generalized CRT. Empty intersections are detected exactly. The image on each nonconstant piece is a finite arithmetic progression; the two large-u pieces contribute the same singleton d whenever feasible. Thus the exact scalar support for *fixed d* is a union of **at most four finite APs and one singleton**, without building either arm's marginal or enumerating a Cartesian product. This is a bound on an explicit representation, not on the minimum number of pieces.

Leaving d variable uses the same six branches, interpreted instead as rational polygons in (u,d) with affine congruences. This gives a small integer feasibility formulation for any prescribed apex threshold in the **three-fold zero-ended** test. It is not a constant-size formulation for long cones or arbitrary endpoints. A useful wall transfer would need an actual prime constraint forcing boundary-used terminal cones into these branches or shrinking their possible d; prime recurrence alone has not done that.

**Forward simplification.** [Centered-screen saturation](https://github.com/eliottcassidy2000/math/commit/bbb5ac36afddbcc65c061127b056a599f83964df) shows all later untrimmed centered screens are redundant once the four seed masks from one raw tape are fixed: each such child screen contains every cross of its actual parent screens. The affine routine above need only retain seed screens and any independent pins, caps or observations. Saturation does not merge the arms or remove readout-specific lower bounds. It also does not apply to the inverse problem of recovering the raw tape. [The raw signed-hexagon wheel lift](https://github.com/eliottcassidy2000/math/blob/9318404148bb777096f29e7778f2fdd824242952/research/gilbreath_depth_two_signed_hexagon_wheel_and_real_caps_20261215.md) gives a genuinely independent prime check in that direction.

## Fixed positive fiber: real prime lower bound for the equality protocol

For a fixed d, an equality key admits a rectangle of arm pairs: it permits any left and right value carrying that key. A family of valid paired outputs (l_j,r_j) needs one key per pair if all cross pairs pass the final filter but their scalar values are outside the exact scalar support at that d. Even if an arm may carry many keys, select one key covering each shown diagonal; any repeated choice would admit a forbidden cross.

For the actual consecutive primes **767147, 767153, 767161, 767167, 767203, 767243, 767279**:
- The half-gaps are (3,4,3,18,20,18). Depth two is exactly (0,14,13,0). The two outer centered screens pin zero and the actual middle difference is 1.
- At d=1, take x∈{2,6,10,14}, y=x+1. All seed and intermediate screens pass. The arms are (x−1,x) and each permitted true pair in this fiber has scalar 1. The final screen admits odd heights at most 17. Every off-diagonal cross of the displayed four pairs is odd and between 3 and 13. Hence **at least four keys, two fixed bits**, in the actual positive fiber.
- At 861437–861547 there is a **five-key** certificate at d=1 using x∈{3,7,11,15,19} and y=x+1. The actual d there is 7, so this is a candidate fiber, not the observed middle difference. At 1164689–1164811, the d=0 candidate fiber needs **nine** keys (four fixed bits): x=y∈{1,3,…,17}, and every crossed height passes the final even screen bounded by 19.
- These lower bounds target the key protocol for the **conditioned scalar set**. Crossed heights might be genuinely available at a different d; the unconditional union is a different question. The direct scalar formula needs no equality tags at all.

## Unbounded fixed-fiber lower bounds compatible with every fixed wheel

Let B be even and at least 8. Take the synthetic top half-gap word (1,B,1,3,B,3); every length at least four hull has both odd values and the even B, hence G=1. The end depth-two screens are zero, the middle two are all odd heights from 1 through B−1. All higher screens have ceiling B−1, with the residues forced by their displayed rows: (odd,even,odd), then (odd,odd), then even. At d=0 this forces a distinct key for each of the B/2 odd heights. The actual depth-two row of this word is (0,B−3,B−5,0), so d=2 is the **actual** difference, not only a candidate. At d=2 take x=5+6j, y=x+2, up to y≤B−1. The compatible scalar set is contained in {0,2}. Crossed arms have even absolute difference at least 4 and at most B−1, so this positive fiber also needs arbitrarily many keys. The CRT construction below preserves both examples up to a common height scale.

To make these words compatible with all prime residue filters, multiply the half-gaps by 210. The seven desired offsets then occupy one class modulo every prime at most 7 and cannot cover all classes modulo a larger prime. Conditional on the [Hardy–Littlewood–Dickson prime tuple conjecture](https://arxiv.org/abs/1509.01564), each scaled word occurs on infinitely many actual consecutive primes: for each unwanted offset in the finite span choose a distinct prime larger than the span and force that offset divisible by its assigned prime via CRT. Along the resulting progression all seven desired linear forms are nonzero mod each assigned prime since no two offsets differ by that prime; at unassigned primes they inherit admissibility. Apply the conjecture to these forms, then take translates large enough that the marked interlopers exceed their assigned primes. Thus the exact conditional statement gives unbounded candidate-screen key growth on *actual windows* even with the middle difference fixed to its actual positive value 420. It does not construct alternate prime histories with the same screens. There is no claim of unconditional unboundedness.

[Deterministic finite replay](../04-computation/gilbreath_zero_ends_centered_fiber_replay_20261215.js) checks the stated windows against exact prime screens and compares 8,000 finite affine pullbacks with direct pair enumeration. The scan is bounded, not an optimality assertion for primes.
