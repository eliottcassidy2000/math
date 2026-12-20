# Exact two-sided continuation walls with cube-scale separation

The [cutoff comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/679255fc60299f59fa94653f0672be1ba7f5344d/abstract-concepts/gilbreath-crt-two-knot-bounded-tail-dominance.md) uses a per-weight cap but allows a diffuse tail, hence the upper wall H=R³. [Cube-scale separation](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md) puts every optimizer tail above Q in a much thinner region. In the sparse real relaxation both bounding profiles are exact. In particular the upper wall departs from 3R-2 at order (1-R)^(7/3), not the quadratic order of the diffuse cubic.

Let h<1/4, C>0 and C h^(1/3)≤1/2. Allow finite or infinite decreasing real weights with
```
0≤x_1≤h,         x_(i+1)≤F(x_i)=C x_i^(4/3).
```
Write r(x)=(1−2x)/(1−x), s(x)=(1−4x)/(1−x)=3r(x)−2, R=∏r(x_i), H=∏s(x_i). A finite sequence is padded by zeros. The capped optimizer model is the case h=1/Q and C=8192; no primes are assumed to attain either relaxed boundary.

## Exact lower and upper optimizers

For a fixed feasible R, set T=−log R and t(x)=−log r(x). Write h_1=h, h_(i+1)=F(h_i). The **lower** wall for H packs the log quota T into caps t(h_1),t(h_2),… in order, with one partial weight, or takes all caps when T equals the entire inventory. This is the same capacity lemma as the [individual-prime lower wall](https://github.com/eliottcassidy2000/math/blob/060601062ade6b368f494bcb91783f551dee618f/research/euler-gilbreath-crt-cap-aware-common-tail.md), but these caps come from the recurrence, not from successive available primes. Every feasible profile is coordinatewise bounded by h_i. The packed profile is itself feasible for the recurrence: all steps saturate before the last partial slot. It majorizes all other log profiles of the same T.

The **upper** wall takes x_1=y and x_(i+1)=F(x_i) at every step, where y∈[0,h] is uniquely chosen so that ∑t(x_i)=T. The saturating inventory is continuous and strictly increasing in y, by uniform geometric summability and its strictly increasing first term, so the choice exists. If a competing sequence is at or below this sequence at some index, monotonicity of F forces it to remain at or below from then on. At equal T its difference is therefore positive on an initial segment and nonpositive thereafter; every cumulative log mass is at least that of the saturating sequence. This proves majorization in the opposite direction, i.e., the saturating profile is the least concentrated feasible one. Since log s(x) is the strictly concave function log(3 exp(-t(x))−2) of t(x), these two log-majorizations give the exact extrema of H. The infinite version follows by the usual positive-part formulation of majorization: prefix dominance at equal sum gives dominance of ∑(t_i-u)_+ for every u>0. Integrate this against minus the second derivative of the concave function; all sums converge since ∑t_i<∞.

For the lower wall, if R lies between successive products R_(k+1) and R_k of the h_i, its value is the affine segment H_k(3R/R_k−2). For the upper wall, the root defining y and the products can be enclosed with the same geometric remainder bound, rather than searching for any prime. This differs from replacing the tail by an arbitrary real diffusion, which violates the recurrence for fixed R<1.

## A simple uniform wall and its sharp exponent

Put z_i=x_i/(1−x_i), B=∑_(i≥2)z_i, and D=H−3R+2. Factor the first slot to get the exact identity
```
D = (1−3z_1)(A_3−3A_1+2) + 6 z_1(1−A_1),
A_j = ∏_(i≥2)(1−jz_i).
```
The bracket is nonnegative by convexity in j and at most (9/2)B² by the quadratic product bound and A_1≥1−B. Also 1−A_1≤B, z_1≤1−R, and B≤(8/3)C x_1^(4/3), since all post-first ratios are at most 1/2 and 1/(1−h)<4/3. Therefore
```
0 ≤ H−3R+2 ≤ 32 C (1−R)^(7/3).
```
Indeed the mixed term is at most 16C z_1 x_1^(4/3), and the square term is at most 32C² x_1^(8/3)≤16C x_1^(7/3). The exponent is sharp: set x_1=y, x_2=C y^(4/3), and stop. The bracket then vanishes, D=6z_1 z_2, and D/(1−R)^(7/3) tends to 6C as y→0. The exact least-concentrated infinite tail also has this leading coefficient: x_3=O(y^(16/9)), so B=z_2+o(z_2), 1−A_1∼z_2, and the bracket is O(z_2²)=o(z_1z_2). This is the same exponent as the [greedy fractional-cap debit](https://github.com/eliottcassidy2000/abstract-structures/blob/7181167fdc021058a04d8da337adfca119731322/abstract-concepts/gilbreath-greedy-crt-certified-cap-tail-rate.md), but here it measures the gap between two product reads before any score coefficients are chosen.

For equal-mass prefix comparison the sparse bound can be applied to the weak candidate's own optimizing suffix and transplanted across the common cutoff. Negative fourth-channel coefficients now use this narrower upper bound instead of R³. It does not prove that every greedy candidate is globally optimizing, compare arbitrary unequal-mass prefixes, decide all ties, or realize any pattern on consecutive primes.

## A discrete deficit from the upper wall

There is also a strict loss for a genuine distinct-prime tail when the ideal first weight y is not available. Let a_i=t(x_i) for the genuine tail, and b_i=t(F^(i−1)(y)) for the upper profile. At fixed R, a majorizes b. For f(t)=log(3 exp(−t)−2) one has f''(t)≤−6 on the permitted interval (equivalently 6 exp(−t)/(3 exp(−t)−2)^2≥6). Thus f(t)+3t² is concave. Applying the same majorization to that function gives
```
log(H_upper/H_actual) ≥ 3 (Σ a_i²−Σ b_i²) ≥ 3 Σ (a_i−b_i)².
```
For the last inequality, sum b_i(a_i−b_i) by parts: all partial sum differences are nonnegative and b is decreasing. Further, x_1≥y, since x_1<y would make every subsequent weight strictly smaller than its saturated counterpart, contradicting equal R. If w is the smallest eligible reciprocal at least y and w>y, then
```
log(H_upper/H_actual) ≥ 3 (t(w)−t(y))² ≥ 3(w−y)².
```
The last step uses t'(x)=1/((1−2x)(1−x))≥1. A certified rational bound d≤w−y therefore yields H_actual≤H_upper/(1+3d²), by exp(z)≥1+z. This is a discrete upper-wall analogue of the [lower-wall gap](https://github.com/eliottcassidy2000/math/blob/6aede6463551e2662b33e321c7faa082871dedc7/research/heraclitus-gilbreath-distinct-prime-common-tail-envelope.md). It detects a strict gap at a known R even if no branch has a known moment sign. It still does not decide equality between distinct completed greedy branches.
