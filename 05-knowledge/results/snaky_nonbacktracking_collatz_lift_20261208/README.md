# Snaky placement lifts and a guarded nonbacktracking Collatz walk

The older result [square versus hexagonal forks](../snaky_hex_even_collatz_ramanujan_20261207/README.md) kept the 19 types and their finite witness-edit graph. Here we keep the actual placement coordinate and the last edge. A walk on these placements is not a Maker–Breaker strategy.

## 1. The old threads, and what each one retained

- **September 30:** [the Collatz coherence note](../collatz_pentagon_operator_coherence_20260930.md) treated the affine carry as a cocycle. Reordering blocks can close a geometric diagram and still change its arithmetic offset. The [hexagon motif](../collatz_coherence_20260930_trichotomy_hexagon_motifs.md) gave doubling on the six units modulo 9, which is a residue cycle, not a planar realization of all Collatz edges.
- **October 14:** [Mahler safe words and logarithmic memory](../mahler_collatz_sources_logarithmic_memory_20261014.md) used a forbidden-language tree. A no-backtrack condition on the drawing is not the same as the legal carry-word condition of that proof.
- **November 2:** [native hexagonal growth](../collatz_hexagonal_growth_20261102/README.md) found the capacity obstruction: 704 sources reach 5 within 21 unaccelerated steps while that honeycomb ball has 694 vertices. Its [inverse tree ports](../collatz_hexagonal_growth_20261102/JOINT_PORTS.md) recovered the native graph without duplicating common halving tails. Children of a fixed odd q attach to one common chain 2^a q→…→q at their own valuation levels.
- **November 4 and 16:** [the spiral detector](../session178_prime_flow_honeycomb_20261104/detector/detector.md) found exactly eight nearest-neighbor Collatz edges in that particular spiral; proximity was not a detector. The [brick-wall and tree synthesis](../collatz_tree_tournament_sink_hex_20261116/HEX_PLATONIC.md) kept even halvings local on strips while odd arrows remained long, separating routing from representation. A stretched faithful subdivision is possible, but uniform bounded routing isn't.
- **December 2:** [the three-black-line cover](../metagraph_hexagonal_collatz_carry_20261202/README.md) put a honeycomb over three actual metagraph lines, then measured a sharp modular alias by filtering walks through their last line. Below, that exact abstract honeycomb occurs on actual translated Snaky copies, not merely on the 19 fork classes.

## 2. Same local Snaky overlaps, different first winding at length six

The [published Snaky target](https://github.com/openai/math/tree/main/preprints/Snaky-in-21-Maker-moves-September-25-2026) has four body cells on a line and two continuation cells. In both square and hex-center versions every target overlapping a given target in four cells has a parallel body. Its translated orientation can be labeled by (p,g), with p in Z², g in V4, and starting shape S={(0,0),(1,0),(2,0),(3,0),(3,1),(4,1)}. Write g=(s,t), where s,t=±1. The square action on displacements is (sx,ty). The hex action is (sx,ty) when s=t and (sx+sy,ty) otherwise. The allowed moves are (p,g)→(p+g u,gh). Aligning any shared cell of two targets gives an exhaustive local check, and yields the **same eight** (u,h) generators in both geometries:

| letter | translation u | (s,t) of h |
|---:|---|---|
| 0 | (−1,0) | (+,+) |
| 1 | (1,0) | (+,+) |
| 2 | (3,0) | (−,+) |
| 3 | (0,0) | (+,−) |
| 4 | (3,0) | (−,−) |
| 5 | (4,1) | (−,−) |
| 6 | (5,1) | (−,−) |
| 7 | (6,1) | (−,−) |

Only 0 and 1 are mutual inverses; all other letters are involutions. This gives an eight-regular placement graph and seven continuations after each directed arrival. It is quite different from the 19-vertex witness-edit quotient: in that quotient's staircase component the only circuit is the four-cycle, so the nonbacktracking root-return counts are two at positive multiples of four, and zero on all other lengths. The attached tree arms cannot participate in any closed walk that never reverses an edge immediately.

On the placement lift the previous-letter DP gives these rooted nonbacktracking return counts:

| steps | square | hex centers |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1,2 | 0 | 0 |
| 3 | 18 | 18 |
| 4 | 46 | 46 |
| 5 | 268 | 268 |
| 6 | 1824 | 1788 |
| 7 | 10130 | 9682 |
| 8 | 60418 | 56626 |

In fact **the sets of returning words agree through five**, not just their counts. At six, exactly 36 words that close in the square drift on the hex lift, with 18 at displacement +(1,0) and 18 at −(1,0); none changes the other way. For example 005252 is nonbacktracking even across the closing seam. Its square displacement is zero and its hex displacement is (1,0). This is a finite exact census, replayed by constructing the generators from coordinates and checking all admissible words. The mechanism is explicit: the horizontal hex-minus-square drift of any common word is the sum over steps of s_prefix times the generator's vertical displacement, only at the prefixes whose two orientation signs differ. Recording just the final sign or just the shape class erases it.

## 3. A literal honeycomb of Snaky placements

Keep only letters 4,5,6 and the two orientations (+,+),(−,−) that they exchange. From the first shore their displacements are (3,0),(4,1),(5,1); from the second shore the signs reverse. Subtract the common shift (3,0) in the second shore. The two relative vectors (1,1),(2,1) form an integral basis (determinant −1), so change coordinates to the triangular module with basis 1,ρ, ρ=e^(πi/3). The resulting subgraph has the three perfect matchings

    L_x — R_(x+c),   c∈{0,1,ρ}.

This is exactly the abstract honeycomb of the December metagraph cover. It is a subgraph of the physical four-overlap placement graph in **both** metrics, even though the drawing need not be unit length in the original planes. The six-step positional discrepancy above uses letter 2, which is outside this subgraph.

Make the link to Collatz at the level of marked walks: after an arrival color numbered 0,1,2, choose the next color by adding +1 mod3 for an odd step and −1 for an even step. These are the two exact nonbacktracking continuations. Their unfolding from a marked incoming edge is the full binary word tree. For accelerated Collatz T, a branch word w of length k with s ones carries

    F_w(x)=(3^s x+C_w)/2^k.

In the tree, appending a zero keeps (3^s,C_w) and doubles the denominator; appending a one multiplies 3^s by 3 and sends C_w→3C_w+2^k. An integer starting label must still have the correct parity at each step, or equivalently lie in the specific residue class mod2^k given by [Bernstein–Lagarias coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). Modulo an odd m, a returning word has gcd(2^k−3^s,m) starting addresses if that gcd divides C_w, and zero otherwise. The branch convention labels the same tree; it does not make 3x+1 a geometric unit step on the original integer line.

## 4. The first two observable failures are exact

Starting on the left shore with incoming color 0, the words 000000 and 111111 both close around a hexagon. At the odd conductor 19 the all-even word fixes just the residue 0, whereas all 19 residues return for the all-odd word: 2⁶≡3⁶ mod19 and 665=3⁶−2⁶ is divisible by 19. Conversely, the standard positive accelerated Collatz cycle 1→2→1, word 10, winds by +1 in the geometric lift on every lap. The other starting phase, word 01, winds by +ρ. Neither ever closes in the infinite honeycomb. In the norm-19 quotient the imposed winding closes after **19 laps, or 38 steps**, even though the positive integer already returned after two. So geometric closure gives both false positives and a false negative for integer return.

There is an all-word control on whether repetitions can remove the geometric drift. Put the color centroid at (1+ρ)/3 and measure centered physical steps with alternating shore signs. One entire word changes the increment on its next occurrence by multiplication with

    μ = (−1)^k exp(2πi(2s−k)/3).

If μ≠1, repeating the word ord(μ) times returns both shore and arrival color and the centered displacement sums to zero. If μ=1, repeated displacement is linear, so a nonzero winding can never disappear. In contrast F_w^r for r>0 has the same rational fixed point as F_w: its positive slope 3^s/2^k is not one for nonempty w. Repetition alone cannot clear an integer denominator or produce a genuine positive-integer cycle. This sharply distinguishes geometric phase repair from the recent [two different phases at 19²](../five_return_fermat_aliquot_20261208/README.md).

The replay counts joint lifted returns. Through lengths 2,4,6,8,10,12 the number of topologically closed words is 0,0,2,0,10,22. With the arithmetic filter modulo 19, they carry 0,0,20,0,10,40 returning addresses, respectively. The total arithmetic return counts without the geometry filter are 4,16,82,304,1024,4114.

## 5. How to use the tree without silently pruning a real path

For a local Snaky position, use the placement walk to propose *which two targets overlap*, but keep Maker stones and the relevant live Breaker blockers as a separate search state: overlap moves are not plays. For Collatz, keep the last port, the chart orientation and winding, and the exact affine carry or a stated finite legal residue window. Only merge two branches once those interface data agree at the resolution required for the continuation. On an inverse tree, share the native even tail of an odd ancestor instead of drawing independently subdivided copies. No rule that discards all windings is admissible: it already discards 1↔2.

An implementable next search is to enumerate nonbacktracking returns in the combined position/port state while retaining the affine equation as guard. One can test for equal carry at a prescribed height or put a bound on its allowed integer address; do not require geometric closure unless the target explicitly needs it. This produces a reusable finite search, not a Snaky winning strategy or a descent theorem for Collatz.
