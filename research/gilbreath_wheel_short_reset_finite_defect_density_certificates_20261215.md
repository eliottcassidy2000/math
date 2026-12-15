# One bare-ramp computation bounds the limiting defect density

The [small-wheel exact laws](https://github.com/eliottcassidy2000/each-problem/commit/51bcd1154778d9fd217353d80824ee73a62198d3) and [general eventual periodicity](https://github.com/eliottcassidy2000/math/commit/ccee3dd018c099388f5c2b25eafb0ecf2c0cb9ae) are useful at fixed wheels. On a large wheel one need not find the eventual period to certify the asymptotic rate. The [phase-independent short reset](https://github.com/eliottcassidy2000/math/blob/a7add9a37113ecb9532a5d1d1fa8105968a358ef/research/gilbreath-wheel-square-root-phase-independent-reset.md) converts a single endpoint-free finite optimum into an explicit upper as well as a lower bound.

Let P be any odd wheel, and work at unit scale (normalize it to one). A bare rising ramp starts with any state (half-gap v_0,label t_0) and has moves with magnitudes 1,2,...,q modulo P. Charge one for each nonunit label *after a move*, not at the initial state. Write g(q) for its minimum cost. Let R be a phase-independent universal bridge length. One can use
```text
R = ceil(2 sqrt(P−1)) + 4 ceil(sqrt(2P)) + 2
```
or any better certified length; for P=10005 this gives R=771. For every multiple Q of P with Q>=R, the limiting optimal cost per move α satisfies the finite certificate
```text
g(Q) <= Q α <= g(Q)+R .
```
The full sharp tent has asymptotic defect rate 2α per unit of its parameter q. The same holds with a centered palindrome and even with its entrance fixed. Thus the unknown eventual period is not part of the error bound.

## Close a finite ramp with one short bridge

At lengths divisible by P, the minima are superadditive since every block restarts at the same clock phase; splitting a path into such blocks cannot beat the independent bare minimum on each. Hence g(q)/q on multiples of P has a limit α, the supremum of the corresponding ratios. Nonnegative move costs imply monotonicity of g in q, so the same limit holds at all lengths by bounding between successive multiples. In particular g(Q)<=Qα.

Take an optimal Q-step bare path. Keep its initial state and its first Q−R moves. The phase-independent reset replaces the last R moves so that the final state equals the initial one, whatever either state was. This changes the cost by at most R. The modified path is repeatable because the clock phase has also returned (Q is a multiple of P). Repetition gives α<=(g(Q)+R)/Q. This proof neither assumes an irreducible min-plus block nor enumerates cycles.

For example, incorporating a one-ramp optimum g(100050) on wheel 10005 would give a full-tent slope interval of width at most 1542/100050; at 100 periods the width is at most 1542/1000500. These are precisions of the certificate, not claimed values of either finite optimum. For P=105 the exact bare minima at q=105,210,...,1050 are 3,7,11,...,39, consistent with the independently verified full-tent slope 8/105.

## Finite price of a palindrome and an anchored entrance

Let F(q) be the fewest nonunit physical labels in the full normalized tent. Split at the shared central gap and read the right half backwards with negated labels. Each side has q rising moves, with an arbitrary initial state; the two cost ledgers can share at most the two labels that border the central gap. Thus
```text
F(q) >= 2g(q)−2 .
```
Conversely, for q>=R take an optimal q-step bare ramp and replace its last R moves by a bridge to a centered state t_q=v_q. Reflect the half-gaps to form the other half. The two original labels at the midpoint of its shared gap sum to zero, since the label before crossing the gap was t_q−2v_q=−v_q. Thus the reflected labels are the negatives of the original labels, with exactly the same unit tests. At the exterior end, add the two equal initial gaps; the three labels before the bare charged moves cost at most three. Counting even the midpoint labels twice is a valid upper bound. Hence for the centered-palindrome optimum F_pal(q),
```text
2g(q)−2 <= F(q) <= F_pal(q) <= 2g(q)+2R+6      (q>=R).
```
If the initial normalized first label and first half-gap are prescribed as well, they specify the bare initial state. Replace the **first** R moves to reach the chosen ramp's state at time R, and then the last R to center it. These changes occur on disjoint moves when q>=2R. The anchored centered-palindrome optimum is at most 2g(q)+4R+6 under that condition. The bound is independent of q, allowing even the most inconvenient chosen entrance.

This isolates two different uses of a reset. The phase-independent bridge prices pinning or symmetry on a *finite* ramp, while the multiple of P certifies the *rate* by closing both the state and the clock. The bridge is allowed to contain composite labels, so this gives no consecutive-prime occurrence.
