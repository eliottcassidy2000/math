# Four fixed probes with two separated hits: the exact frontier

Use the [rate-one rare-square pulse model and fixed-window coefficient](https://github.com/eliottcassidy2000/math/blob/00038d42648cce2bc88a24b32438c0b9e3d8b5b2/research/hadamard-erdos935-separated-rare-square-confirmation-probes.md). Four fixed probes are available on a log-width horizon L, and success means at least two positive reads separated by at least δ>0. Write w=exp(−δ). The sharp rare-event coefficient is
```
0                                      L<δ
2w−exp(−L)                             δ≤L<3δ
2w+(1−2w) exp(−(L−2δ))                 L≥3δ and δ<log 2
3w−2w²                                 L≥3δ and δ≥log 2.
```
In particular there is a genuine upward jump at L=3δ, of size w(1−w)². Above the jump the optimum grows with the horizon when δ<log 2, but stays constant when δ≥log 2.

## Windows and the sharp schedule

A successful pulse covers an eligible interval between two probes. Inclusion-maximal intervals do not add events: keep just the minimal intervals under containment. Sort the resulting intervals by increasing left endpoints; their right endpoints then increase strictly. With four probes there can be at most three minimal intervals.

With two intervals [a₁,b₁],[a₂,b₂], their union coefficient is exp(a₁−b₁)+exp(a₂−b₂)−exp(a₁−b₂). It is at most 2w−exp(−L), since individual lengths are at least δ and b₂−a₁≤L. This is attained by probes at the endpoints of [0,δ] and [L−δ,L] whenever δ<L<3δ. For L<2δ the two windows overlap geometrically; this does not change the subtraction. At L=δ a single window attains the same expression. A single window can never improve this bound.

If three minimal intervals occur, their distinct start indices must be 1,2,3 and their distinct end indices must be 2,3,4. Monotone ordering forces the three adjacent intervals. Write their gaps a,b,c≥δ, so L≥3δ. Their coefficient is
```
exp(−a)+exp(−b)+exp(−c)−exp(−a−b)−exp(−b−c).
```
It strictly decreases in the outside gaps, so take a=c=δ. It becomes 2w+(1−2w)exp(−b), maximized at b=L−2δ if 2w>1 and b=δ if 2w≤1. In the former case it exceeds the best two-interval value by exp(−L)(1−w)²/w². In the latter the excess is w−2w²+exp(−L)>0. At L=3δ the left limit is 2w−w³ and the new value is 3w−2w², giving the claimed jump.

For the higher marked layers with pulse lifetime rate a, replace L,δ by aL,aδ and apply the existing rare-event prefactor. At finite integer widths a sharp endpoint schedule may require rounding or short extra slack: this is the exact coefficient in the continuous log-width model, not a pointwise #935 statement.
