# The four-vertex cube realizes both prime-power stencils

This connects the [24/25 signed-clock filters](../twenty_four_twenty_five_signed_clocks_20261209/README.md) directly to physical four-vertex tournaments. It uses the [signed return](../four_vertex_signed_return_20261205/README.md) and [marked pentagon atlas](../four_vertex_pentagon_quartet_atlas_20261206/README.md), but the useful cube here is **not** the usual cube obtained by fixing one Hamiltonian path. The marked and unmarked cubic responses separate cleanly.

## 1. Literal layer counts 1,5,7,3 on a quartet

Start with 0→1→2→3 in the increasing transitive orientation, and allow only 01,02,23 to reverse. Denote their reversal bits by x,y,z. The other three edges stay increasing. The only possible cyclic triples are 012 when y=1,x=0 and 023 when y=z=1. Hence the number of cyclic triples is c_3=y(1−x+z), and on four sites the [Rédei–Berge odd-cycle expansion](https://arxiv.org/abs/2412.10572) gives

    H(x,y,z)=1+2y(1−x+z).

There are no disjoint cyclic triangles or longer odd cycles. The replay also counts every ordered path directly. Group the eight boards by number of reversals:

| Reversals | Boards | Sum of cyclic-triangle counts | Sum of Hamilton-path counts |
|---:|---:|---:|---:|
| 0 | 1 | 0 | 1 |
| 1 | 3 | 1 | 5 |
| 2 | 3 | 2 | 7 |
| 3 | 1 | 1 | 3 |

The orientation-independent 1 in H gives the binomial layer stencil 1,−3,3,−1. The triangle correction contributes 0,−2,4,−2. Thus the two exact generators are

    u sum_b (−u)^|b|             = u(1−u)^3,
    u sum_b (−u)^|b| H(T_b)     = u(1−u)^2(1−3u).

The latter expands as u−5u²+7u³−3u⁴, exactly the other signed exponent filter. The preceding archive's first three signed values (−1,5,−7) appear when the alternating sum starts with the opposite global sign; the last entry is then +3. **7 is a sum over three boards, not the Hamilton count of a four-vertex board.** Also the exponent u^(|b|+1) is an address of a layer, not a new graph operation on a prime.

These masks are rigid given the transitive reference. To have a first-layer path sum of five, exactly one of the three flippable edges must be a distance-two chord (02 or 13 contributes three on a single reversal); the other two must be adjacent edges (one each). The long chord 03 contributes five by itself and so cannot occur. Of the resulting six masks, grouped into mirror pairs, the arrays are (1,5,5,1), (1,5,7,3), (1,5,9,5). The middle one is obtained exactly for {01,02,23} and its mirror {01,13,23}. It alone has zero first moment in the signed count (a double root at u=1); the singleton stencil has the extra quadratic moment cancellation. The fixed edges here form a zigzag, not a shared directed Hamilton path. The usual fixed-Hamilton-path cube has a different layer polynomial.

## 2. The cubic has not vanished: it lives at the endpoints

For a bit function f let Delta_3 f=sum_b (−1)^(3−|b|)f(b), its highest mixed difference. For H the result is zero. But if E_st counts paths starting at s and ending at t, then on the same board

    Delta_3 E = e_1 e_3^T − e_3 e_1^T.

Indeed the three free arcs form the undirected corridor 1–0–2–3. A path term can enter the top difference only if it uses all three. The forward traversal has indicator x(1−y)(1−z), with top coefficient +1; the reverse is (1−x)yz, with top coefficient −1. They cancel only after summing the two endpoint readings. This explicitly supplies a three-contact witness underlying the earlier [missing odd bit](../four_vertex_signed_return_20261205/README.md).

**All-order version.** If swept arcs form one undirected corridor of length k in any tournament, fix all other arcs. A Hamilton traversal using all swept edges must use the corridor contiguously and enter and leave at its actual endpoints. With the forward direction labeled by all 1s, the highest mixed difference of H is N_forward+(−1)^k N_reverse, where N counts spanning paths of the contracted system with the respective entrance and exit contacts. The contracted object is a marked directed interface, not necessarily an ordinary tournament: its entry at one end and exit at the other may be independent. If the corridor spans the board, each N is 1, giving an exact parity cancellation in even order. If an outside vertex has unequal contacts, that cancellation need not survive. On the above quartet add vertex 4, orient 4→1 and 3→4; then N_forward=2 and N_reverse=0, independent of 4's other two contacts. The same three flips now have cubic mixed difference +2 in the unmarked Hamilton total. Thus the zero on the quartet is not a general law of triple edits.

## 3. From the first three signed layers to the rational three-cycle

The other archived appearances of the triple must be kept in their own objects. In the [Collatz unit-denominator chart](https://github.com/eliottcassidy2000/math/commit/a3e1d3fc261c731ba939bce8a5c7b762de6987ba), the analogous negative cycle actually uses −5 and −7, along with the separate fixed point −1; it does not use +5. By contrast the user's quadratic-dynamics triple really is −7,5,−1 after recording the numerator. See [the arithmetic of quadratic three-cycles](https://arxiv.org/abs/2105.07435).

There is a precise arithmetic reconstruction from the first three reversed-sign layers. Place them in the order a,b,c=(−7,5,−1). Their squares 49,25,1 drop by 24, while the successor numerators 5,−1,−7 drop by 6. To realize them as a cycle of a monic map f(t)=t²+C on a common denominator d, the first subtraction forces d=(49−25)/(5−(−1))=4. The second agrees, and d²C=4·5−49=−29. Directly,

    (u²−29)/4:  −7 -> 5 -> −1 -> −7.

More generally, if squares of three distinct proposed integer numerators are affinely proportional to the three **successor** numerators with positive proportionality d, then rescaling by d and taking the resulting constant gives the corresponding monic quadratic cycle. The observed 24/6 is exactly that slope. The final +3 belongs to the fourth layer of the quartet and is not a fourth point of the dynamical cycle.

What is established here is an exact count construction and a separate exact numerical transport through three ordered values. There is no claimed conjugacy between the tournament flag space and the rational dynamics, or any derivation of the missing Chan–Pak values from the cycle. The portable result is the distinction between an invariant baseline, a triangle correction with its own moment cancellation, and a cubic response that can disappear only when endpoint information is discarded.
