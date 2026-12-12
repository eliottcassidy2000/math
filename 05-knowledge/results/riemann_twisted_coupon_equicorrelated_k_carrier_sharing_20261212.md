# A synchronized common segment gives an exact k-carrier sharing law

2026-12-12. The [shared-target result for identical carriers](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8) and the two-carrier interpolation describe the high-bias branch. Here a common-segment construction works simultaneously for **any fixed k**, all biases and polynomial cap exponents, and gives the fixed moments of the joint hit fraction. Sharing occurs even in a regime where every single root has the ordinary one-root exponent.

Fix k>=2, a>1, 0<=rho<=1 and 0<=b<1. Let A=(sqrt(2a)+o(1)) sqrt(m log m). Put sigma²=1−b², D_k=1+(k−1)rho and V_k=1+(k−1)b²rho. There are deterministic sign templates c_1,...,c_k, each with polylogarithmically many signed jumps, such that their pairwise normalized correlations are <=rho+o(1) in absolute value at **every** relative alignment; at one simultaneous alignment all pairs have correlation rho+o(1). Given independent roots W_i with independent signs of mean b c_i coordinatewise, let J(W_1,...,W_k) be the probability that one fair test word hits every signed orbit (possibly at different alignments). Then for each fixed integer l>=1,

    E[J^l] = m^(−l Ψ_k+o(1)),
    Ψ_k = min_(y>=0) { k y²/(2D_k) + k[((sqrt(2a)−by)_+)²/(2 sigma²)−1]_+ }
        = k(a/V_k−1)                                      if a sigma² >= V_k²,
        = k( sqrt(2a)−sqrt(2 sigma²) )²/(2b² D_k)          if a sigma² < V_k².

The b=0 case uses only the first branch. For strong bias the second branch is k times the single-carrier exponent divided by D_k; for weak bias there is a distinct transition a sigma²=V_k².

Example at a=2, b²=1/10, rho=1/2: each individual exponent is 1. Nevertheless the joint exponent is 27/11 for three roots and 10/3 for five, instead of 3 and 5. This is joint evidence reuse without individually small-volume orbits. The moment statement implies the prescribed exponent within any fixed tolerance for a subpolynomial fraction of the independent biased tuples (and an upper bound with high probability), not a quenched statement about a common multi-sample bank.

## Realizing the Gram geometry simultaneously

On the interval [0,1), set c_i(t)=1 for 0<=t<rho. On the rest let c_i(t)=sgn cos(π p_i t), where the positive odd frequencies p_i have successive ratios tending to infinity, with p_1 tending to infinity and p_k only polylogarithmic in m. For example, round (log m)^(2i) to nearby odd integers. Extend each complete function antiperiodically, and sample it at j/m. Endpoint values do not affect the estimates.

For any real relative phase, split the product into overlap of two constant segments, terms with just one oscillatory segment, and terms with two oscillatory segments. The overlap of two constant segments has absolute integral at most rho. In an interval where one square wave of frequency p is multiplied by a constant sign, its integral is O(1/p), since a full period cancels; there are O(1) such interval pieces if only one template oscillates. When both oscillate, partition at the jumps of the slower wave and at translated segment boundaries. On each piece the faster wave integrates to O(1/p_fast), and there are O(p_slow+1) pieces. Hence that entire term is O((p_slow+1)/p_fast)=o(1), uniformly over relative phase, including a wrap and its sign. Riemann sampling adds O(p_k/m) from the number of jumps. When all phases are zero, the shared interval contributes exactly rho in the limit while all other terms vanish. This works even at rho=0 or 1.

## Upper exponent by one joint carrier constraint

Write D=sqrt(m log m) and let phi(y)=[((sqrt(2a)−by)_+)²/(2 sigma²)−1]_+, a convex function on y>=0. For a fair test X, the marked carrier maximum for root i is max_s <X,T^s c_i>; it is nonnegative because the orbit is antipodal. Approximate these maxima by a grid of m^o(1) phases. Indeed all increments for shifts of length <=m/log^C m change only O(m/log^4 m) signs for sufficiently large fixed C; Hoeffding and a union bound over shifts make their effect on each fair test score <=eta D, except on superpolynomially unlikely paths. The maximum can therefore be binned at fixed resolution eta, to be sent to zero.

If the k binned marked scores exceed y_i D, with y_i>=0, their sum exceeds (∑ y_i)D. For fixed witnessing phases the fair sum has variance proxy at most km(D_k+o(1)) by the uniform alignment bound. Its Chernoff cost is at least

    (∑ y_i)²/(2k D_k)

in the log-m exponent. Bins touching zero may be given zero lower threshold by choosing antipodal representatives when maximizing on the grid; a rounding error vanishing with eta is harmless. For fixed paths X, a hit for root i requires a centered residual score at some phase of at least (sqrt(2a)−b y_i−O(eta)+o(1))D, with y_i now the bin position. Chernoff for the independent centered summands and union over 2m alignments, clipped by one, gives its phi cost with the same vanishing bin error. The roots are independent conditional on X. Jensen gives ∑ phi(y_i)>=k phi(average y_i), yielding the one-dimensional objective. Very large carrier scores can be cut off by the scalar Chernoff tail on the small grid.

For the l-th moment use l independent fair tests, keeping the same k roots. Carrier costs add across fair tests. Within any one root, residual comparisons for different fair tests may be dependent through W_i, but all cross-test signed correlations are O(log m/√m) except on a superpolynomially unlikely event. The joint log-mgf for one fixed aligned phase per test then has diagonal variance (1−b²)m and off-diagonal o(m), with cubic remainder o(1) at the required tilts. Ignore tests where the residual exponent is <=1 and apply the phase union to the others. This reproduces the **sum** of their clipped phi costs for each root. Across distinct roots these conditional residual costs again multiply. Taking the mesh to zero gives the upper bound m^(−l Ψ_k+o(1)).

## Matching lower exponent by a simultaneous tilt

At the simultaneous reference alignment, the carrier sum vector has squared norm km(D_k+o(1)), and its inner product with each single reference carrier is m(D_k+o(1)). For any fixed y>=0, tilt the fair coordinate signs by the sum vector with parameter (y+eta)D/(m D_k). Because k is fixed, the tilted coordinates stay independent and the log-mgf is its quadratic term plus o(1). Every marked score then has mean (y+eta+o(1))D and variance O(m). With tilted probability tending to one all scores lie in [yD,(y+2eta)D]. Undoing the tilt gives a probability at least m^(−k y²/(2D_k)−O(eta)−o(1)) for this event. The increment event and all nontrivial nonantipodal autocorrelations of X being O(log m/√m) can be imposed by subtracting their superpolynomially small fair failure probability.

For each carrier keep H=m^(1−o(1)) shifts in its short prefix block. Their carrier scores are at least (y−eta)D. Conditional on X, each centered residual is again a sum of independent bounded variables with variance sigma²m. At any fixed t>sqrt(2a)−b(y−eta), t>0, the single-read lower tilt and the double-read Chernoff argument from [the one-carrier moment theorem](riemann_twisted_coupon_bias_matching_volume_and_moments_20261212.md) give success probability at least m^(−[t²/(2sigma²)−1]_+−o(1)) in that prefix block. The k roots are independent given X, so these bounds multiply. Optimize y and let eta and t's excess go to zero; at the optimizing y the residual threshold is strictly positive. Jensen supplies the lower bound for all fixed moments. Paley–Zygmund on J gives the subpolynomial lower-probability claim, and Markov gives its upper counterpart.

On the active branch of phi the objective has derivative k y/D_k + k b(by−sqrt(2a))/sigma². Its unconstrained stationary point is y=b D_k sqrt(2a)/V_k, where the residual exponent is a sigma²/V_k². If that is at least one the stationary point is valid; otherwise the minimizer is the switch y=(sqrt(2a)−sqrt(2sigma²))/b. This yields the two closed forms.

Archive connections:
- [Paley triangle overlaps and principal cosines](https://github.com/eliottcassidy2000/math/commit/32ed2405eb42d0892de009b45479f176aab76bb4): a marked Gram comparison retains geometry that counting the triangles individually misses.
- [Signed Lonely Runner resonance cancellation](https://github.com/eliottcassidy2000/math/commit/f5c3082ca742fff4c500f6478ab8ec4b173153ea): ostensibly separate oscillating terms should not be treated as independent; here intervalwise frequency separation proves the actual uniform cross-term bound.
- [First joint Frobenius witness for the eleven-mark A5 trade](https://github.com/eliottcassidy2000/math/commit/413ba75c47dae2e92d610ecf50d88140f187c87d): single reads can miss a joint feature. The common alignment here is essential, as is the simultaneously marked A5 action there; this is a structural analogy, not an arithmetic descent claim.

The finite replay checks the explicit saddle on 1,200 parameter tuples.
```js
function checkSharedSaddle() {
 let n=0,err=0;
 for(const k of [2,3,4,5])for(const a of [1.25,2,3])for(const rho of [0,.15,.5,.85,1])for(let i=0;i<20;++i){
    const b=i/20, s=1-b*b, D=1+(k-1)*rho, z=s+b*b*D,u=Math.sqrt(2*a);
    const F=y=>k*y*y/(2*D)+k*Math.max(0,Math.max(0,u-b*y)**2/(2*s)-1);
    const active=a*s>=z*z;
    const y=active?b*D*u/z:(u-Math.sqrt(2*s))/b;
    const ex=active?k*(a/z-1):k*y*y/(2*D);
    if(Math.abs(F(y)-ex)>1e-11)throw Error("formula");
    let grid=Infinity;for(let j=0;j<=4500;++j)grid=Math.min(grid,F(j/1000));
    if(grid<ex-1e-11||grid-ex>.02)throw Error("saddle");
    err=Math.max(err,grid-ex);++n;
 }
 return {n,err};
}
console.log(checkSharedSaddle());
```
