# Petersen trap cuts and affine planes are orthogonal binary observers

[Euler's chart-cut observer](https://github.com/eliottcassidy2000/each-problem/commit/b203cbbc1fde9b872261c718e4abe53645113f19) and [the fifteen affine planes of the binary trap cone](erdos600_binary_trap_affine_planes_petersen_charts.md) fit together as two dual five-dimensional observers. With both banks read modulo two, the ten split bits are determined up to their global complement. One additional **adaptive** bit from an existing chart-pair total resolves that ambiguity. This is about a binary histogram on the ten split types, not the placements of those weights in an affine-polar cover.

## A basis-free description after choosing a chart

Anchor one of the six routes and label the ten split types by the duads on the five other labels, as in the Petersen atlas. Identify a binary histogram with an edge chain of K₅. Write B for its unoriented vertex-edge incidence over F₂, 1 for the all-ones edge chain, and W for the even cycle space
```
W = {x : Bx=0 and <1,x>=0}.
```
A chart-pair cut row for two nonanchor marks i,j is B_i+B_j. The cut row for the anchor and i is 1+B_i. Summing the five anchor rows gives 1 because the incidence rows sum to zero. Thus the cut rowspace is W^perp, of dimension five.

An affine-plane row in the same chart is the incidence vector of a quadrilateral of K₅. These rows span W: triangulate the cycle basis around one fixed vertex. Each of those six triangle basis vectors has odd size, so the even cycle subspace consists of even sums of basis triangles. Two basis triangles with a common edge sum to a quadrilateral. The graph linking the six basis triangles by such common edges is the line graph of K₄ and is connected; adjacent-pair differences span all even sums. The plane bank therefore has exact rowspace W and is orthogonal to the cut bank, also of dimension five.

The shared kernel is W∩W^perp. A vector there has x=Bᵀa+c1. Since B1=0 and BBᵀ=I+J over F₂ for K₅, Bx=0 forces a to be constant, hence Bᵀa=0. Both 0 and 1 lie in W. The shared kernel is therefore exactly {0,1}. This also proves both ranks and the joined rank nine without enumerating the ten splits.

## Exactly one more bit suffices, using a cut that was already read

The two surviving binary histograms are x and 1−x. A cut row has size six (a fixed route pair is separated in exactly six of the ten balanced splits). If its count in x is s, the count in 1−x is 6−s. Whenever s is even the counts differ by two mod four, so one extra high bit of that existing query separates the candidates.

A suitable even count is always available from the mod-two data. Take a triangle on three nonanchor labels. The XOR of its three cut rows is zero because they are B_i+B_j. Their three parities cannot all be odd. Query the high bit from one of the even rows. Zero additional bits cannot distinguish the two global complements. This is thus exact for the model: two mod-two banks, followed by one adaptive additional digit from an existing chart-pair total. Merely reading total histogram parity does not resolve the complement, as there are ten split types.

Equivalently the fifteen plane rows can be labeled by perfect matchings of the six routes: a matching selects the four splits meeting each of its three pairs on opposite sides. The four are an affine plane. Distinct matchings have distinct transversals, because their three paired edges are precisely those crossing all four splits. This marks the difference between the unordered-pair cut observable and the three-pair matching observable while keeping both on the same ten-state space.
