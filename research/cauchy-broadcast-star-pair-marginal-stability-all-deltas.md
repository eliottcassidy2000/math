# Full sharp TV stability curve for two-read feedback

Use standard TV = half the L1 distance. For any number of binary reports and fair root, constrain each joint (root, named pair) law to be within δ of the conditional-product law with the same individual root–report marginals. The maximum adaptive advantage over a fixed pair is

    3/2−sqrt(2−2δ),      0≤δ≤1/9;
    sqrt(δ)/2,          1/9≤δ≤1/4;
    1/4,                δ≥1/4.

The [small-error proof and witness](https://github.com/eliottcassidy2000/math/blob/78b3e6c1e30dc0db2349a86a9891f66289f12a38/research/cauchy-broadcast-star-sharp-pair-marginal-stability.md) handle the first branch. For the middle branch the attaining feedback accuracy is already perfect, but the best fixed pair gets worse as δ grows. The curve is continuously differentiable at 1/9; the plateau begins at 1/4.

## Middle-branch upper bound

Let d be the starter contrast and t be the larger continuation contrast. As in the small-error proof, the gap G satisfies

    G ≤ (1−d)t/4+δ/2,
    G ≤ d(1−t)/2+δ.

The fixed observer can retain the stronger individual continuation, so its accuracy is at least (1+t)/2. Since adaptive accuracy is at most one, G≤(1−t)/2. Fix g=sqrt(δ)/2∈[1/6,1/4]. If G>g, then t≤1−2g and the second inequality forces d>2(g−δ)/(1−t). Substitute this in the first; if t=0 the first inequality immediately contradicts G>g. For t>0,

    G < F(t) := [1−2(g−δ)/(1−t)]t/4+δ/2.

On 0≤t≤1−2g the derivative is [1−2(g−δ)/(1−t)²]/4, nonnegative since δ=4g² and g≥1/6. At t=1−2g the function equals g. This rules out G>g.

## Middle-branch witness

Take s=1−sqrt(δ), A symmetric of accuracy s, and one-sided continuation channels B=(0,s), C=(1−s,1). Under root 1 edit the A,B conditional table by adding δ to its (0,1) and (1,0) cells and subtracting δ from the two others, with C deterministic. Under root 0 use the reflected edit on A,C with B deterministic. The removed (0,0) cell in the first edit has mass (1−s)²=δ; the other removed cell has mass s²≥δ. Every edited joint-with-root TV is δ, and BC has zero deviation.

On the A=0 branch, B then detects every root 1 and never falsely indicates it; on A=1 the reflected C does the same for root 0. Feedback is perfect. In AB the would-be correction in the unused branch has conditional likelihood excess s²−(2s−1)−δ=0; hence AB, AC, BC all score (1+s)/2. The advantage is (1−s)/2. For δ≥1/4 retain the endpoint witness. The general 1/4 upper bound follows without any marginal hypothesis: freezing the second query on the more valuable answer branch loses at most half of the other branch's probability, and the less valuable branch contributes at most one quarter in total. More explicitly, the two branch improvements are bounded by half their respective branch probabilities, so the smaller improvement is at most 1/4. A fixed pair attains at least the larger improvement.

This is a comparison against the **global** binary-star envelope, not against the specific matched star's own gap (for which the [linear 3δ/2 penalty](https://github.com/eliottcassidy2000/math/blob/18581d1ca937513ab0860779ff2da642a99226f2/research/euler-broadcast-two-read-star-tv-stability.md#sharpness-for-comparison-with-the-matched-star) is sharp).
