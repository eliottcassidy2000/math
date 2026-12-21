# Second-order escape loss at small continuous Collatz walls

Write p_b=F(b)/2 for the stationary entrance rate and R(b) for the continuous survival rate, with F the fair affine chain's stationary CDF. Then, uniformly across dyadic phases,
```
1 − R(b) = p_b + p_b² log₂(1/b) + O(b²).
```
Thus the logarithmic term in the [remainder bound](https://github.com/eliottcassidy2000/math/blob/91b9ca0ef21f5f623ec260961e06789d7fcef7d3/research/erdos-collatz-small-wall-leading-dyadic-escape-profile.md#quantitative-refinement-the-remainder-is-ob-log1b) has a definite positive coefficient. The factor log₂(1/b) is the length of the killing even run to leading order, a close analogue of the excluded short lags in the [Pell entrance clock](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md). No claim about individual integer orbits follows.

## Separate distribution error from the length tilt

Use the [odd-block notation](riemann-collatz-small-intercept-leading-escape-law.md): T_e(x)=1/2+(3/2)2^(−e)x, with fair block kernel P and invariant post-odd law μ; k_b(x)=ceil(log₂(x/b)); tilted death probability h_s(x)=(s/2)^k_b(x); normalization c_s=s/(2−s). Write z=s−1 and work with |z|≤Cb. All states are at least 1/2. Coupled odd blocks contract the distance |x−y|^a for some a∈(0,1) by θ<1. Conditional tilted survivor laws ν_j have uniformly bounded a-moment, since their maximum block death probability is O(b). Also μ(h_1)=F(b).

The stationary law μ has concentration O(δ log(1/δ)). To see this, first use F: conditional on the state n ticks back, a parity word of fixed odd count has slope fixed and distinct affine offsets modulo 1, spaced by at least 2^(−n). Indeed the integer numerator offset determines the parity residue modulo 2^n, since its odd multiplier is a unit mod 2^n. Each common odd-count bucket thus contributes at most one endpoint to an interval narrower than 2^(−n), and summing over the n+1 buckets gives O((n+1)2^(−n)). Choose n at scale log₂(1/δ). The odd-time stationary law is O(X) for X with CDF F (the current bit is independent of its past), so the same concentration bound transfers.

For g=h_s/b we have the uniform mixing estimate
```
|P^k g(x) − μ(g)| ≤ C₁ η^k (1+x^a),   η<1.
```
Here g is uniformly bounded on [1/2,∞), decays uniformly as O(x^(−1/2)), and has only O(k+1) jumps up to exp(c k), at consecutive dyadic marks. Couple a start at x with a stationary start. Cut off both states at exp(c k), costing O(exp(−c k/2)) in g (if just one crosses the cutoff and the two points differ by at most δ, both are still above exp(c k)−δ). A displacement above δ costs at most C θ^k(1+x^a)/δ^a. For displacement below δ, a difference in g within the cutoff requires the stationary endpoint to lie within δ of a jump, costing O((k+1)δ log(1/δ)). Take δ=exp(−c k) with c>0 sufficiently small. This proves the stated bound, including uniformity in b and s.

For a measure η, let its weighted variation be the integral of 1+x^a against |η|. The signed one-step discrepancy Δ_j=ν_{j+1}−ν_j P has weighted variation O(b) and total mass zero. In fact the geometric tilt changes the step law by O(|z|) in variation with the moment weight, and discarding killed steps changes it by O(b): their landing height is bounded by 1/2+3b/2 and normalization rescales an O(1)-moment measure. Telescoping ν_j−μ against g and applying the uniform mixing bound now gives
```
ν_j(h_s) = μ(h_s) + O(b² + b η^j).
```
This is the key separation. The conditional distribution error is only O(b²); the potentially larger logarithmic term must come from the block-length tilt itself.

## Solve the tilted renewal inequality

Set L=log₂(1/b) and B=F(b). Uniformly for |z|≤Cb,
```
μ(h_s) = B + z L B + O(b²).
```
Indeed h_s=h_1(1+z)^k_b(x), with k_b(x)=L+log₂ x+O(1). Taylor expansion gives z times the mean of k_b h_1. The log₂ x part costs O(b) before multiplication by z, because h_1≤b/x and x≥1/2. The Taylor remainder is O(b z² (1+L²)): bound the remainder by C z² k² exp(C|z|k), then use h_1≤b/x and x≥1/2. This is O(b²) for the present scale.

Consequently the per-odd-block weighted survival factor at late times is
```
c_s (1−ν_j(h_s)) = 1 + 2z − B − z L B + O(b² + b η^j).
```
The complete-block sum and the full per-bit survival generating function have identical convergence radii near one, since trailing even prefixes contribute a factor between 1 and 1/(1−s/2). The display, tested at z=B/2+L B²/4 ± C₂ b² with sufficiently large fixed C₂, brackets that radius. The reciprocal gives 1−R(b)=B/2+LB²/4+O(b²), as claimed. The error terms above are uniform under dyadic phase changes, so the logarithmic correction uses the actual p_b, not a phase-averaged constant.
