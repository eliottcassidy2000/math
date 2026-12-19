# A quantitative modulus for the Rule 126 stationary frontier

The [continuous Rule 126 tradeoff](https://github.com/eliottcassidy2000/math/blob/f57936c7488db05cef01604725245bbbea2d4323/research/rule126-stationary-bottleneck-continuous-limit-curve.md) converges at interior caps but its qualitative proof does not budget the grid. The marked carry matrix gives a concrete exponent. Write

    ρ=(3+√17)/2,
    θ=the root in (2.18,2.19) of θ⁴−θ³−3θ²+2=0,
    γ=log₂(ρ/θ) = 0.706676…,
    η=log₂ρ = 1.832506….

Let F(b) be the greatest stationary fraction at cap b, and b₀ its smallest feasible cap. There are absolute constants C,c>0 for these two Rule 126 measures. If b₀+δ≤b₁≤b₂≤1 for δ>0, then

    0 ≤ F(b₂)−F(b₁) ≤ min(1, C (b₂−b₁)^γ / δ^η).

Thus on each compact interval away from the first cap the exact dyadic shortest-path approximation has error O(h^γ/δ^η) on mesh h. This is an interior estimate: it does not claim the same modulus at b₀. The [endpoint-specific component bounds](https://github.com/eliottcassidy2000/math/blob/69c958157d9588d0e01fe2977d3d88466acb689e/research/rule126-first-cap-left-right-stationary-certified-shares.md) use the distinct tight-window method.

## One positive weight vector for both binary transitions

Use the 17-state transfer from [the unconstrained limit](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md). For a,b,c,d,e put

    a=1,  c=1/θ,  b=2/(θ²−2),  e=(a+b)/θ,  d=e/θ.
    w=(a,a,0,b,c,a,0,b,c,d,d,e,e,e,e,d,d).

The dead coordinates are zero. The identities θa=a+b+c, θb=2e, θc=a, θd=e, θe=a+b follow directly from the quartic. Grouping rows by their displayed weights, the maximum of the two digit row actions is respectively a+b+c, 2e, a, e, a+b, or zero at a dead row. For instance the b rows have digit weights 2d and 2e; the e rows have c and a+b. Thus T_j w≤θw for both digit values j. Both terminal columns are at most a fixed multiple of w.

Let ℓ be the normalized marked Perron row, so a binary cylinder of level r has mass ρ^(−r) ℓ applied to its terminal vector after the corresponding digit actions. The weight-vector estimate bounds each cylinder's mass by C(θ/ρ)^r, uniformly for both measures. Walking the adjacent dyadic cells covering an arbitrary interval of length ε gives

    μ(I), λ(I) ≤ C ε^γ.

For a lower bound, the positive all-zero carry state has some accepting path under each specified column word at either terminal (as in the full-support argument of the limit proof). Its Perron coefficient ℓ₁ is positive. Thus every level-r cylinder has λ-mass at least ℓ₁ρ^(−r). Every interval of length δ contains a dyadic interval of length at least δ/4, giving λ(I)≥c δ^η.

## Transfer of window slack

Write A,B for the source and target CDFs. At cap b₁ in the stated range, for every x with x+b₁≤1 the unconstrained slack B(x+b₁)−A(x) is at least the target mass in (x+b₀,x+b₁], hence at least cδ^η. Take any optimal stationary reserve σ at b₂. As a submeasure of the target, it satisfies at the smaller cap

    σ((x,x+b₁]) − [B(x+b₁)−A(x)] ≤ λ((x+b₁,x+b₂] ∩ [0,1]).

This follows by the feasibility inequality at b₂ and nonnegativity of the discarded reserve between the two window endpoints. The right side is at most C(b₂−b₁)^γ. A window clamped at 1 is automatically feasible for any reserve dominated by the source. On all other windows use the reserve tσ with

    t = cδ^η / (cδ^η + C(b₂−b₁)^γ).

Subtracting its load from the available slack is nonnegative by convex combination with the empty reserve. The loss of stationary fraction is at most 1−t≤C'(b₂−b₁)^γ/δ^η. Aggregating the three limit measures on a dyadic grid shifts any transport cap by at most the mesh as in the continuum frontier proof, so the same modulus yields the claimed effective approximation.

## Transfer table for checking the weight bound

Here are all transitions [digit,destination] in the stated order. The two row sums after the indicated symbolic substitution give the five maxima above.

~~~json
[[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,9],[0,10],[1,11],[1,12]],[[0,4],[1,5]],[[0,1],[0,2],[0,3],[0,4],[1,5],[1,6],[1,7],[1,8]],[],[[0,13],[0,14],[1,15],[1,16]],[[0,1],[1,8]],[[0,9],[1,12]],[[0,10],[1,11]],[[0,1],[0,3],[1,6],[1,8]],[[0,1],[0,3],[1,6],[1,8]],[[0,2],[0,4],[1,5],[1,7]],[[0,2],[0,4],[1,5],[1,7]],[[0,14],[1,15]],[[0,13],[1,16]]]
~~~

The result uses marked finite-state Rule 126 measures. It does not claim a quantitative endpoint modulus, a result on actual prime windows, or a Rule 30 prize.
