# The exact width-first two-batch limit for the equal-noise Rule 30 mask

**Dec 12, 2026.** For Hardy's stationary equal-noise memory-two source and one observed adjacent-OR mask, the optimal number of literal reads in two batches satisfies, in the width-first then small-noise limit,
```
rate = 2/3 − (1/27) ∫_0^1 ∫_0^1 [
    (−1+4X+4Y+2XY)₊ + 2(−1+4 max(X,Y)−2 min(X,Y)−XY)₊
] ds dt,
X=s³, Y=t³.
```
The rate is approximately **0.5722**. The lower bound here is for every exact two-batch policy, including those that see the whole mask before choosing the first batch. This improves the [causal-anchor construction](https://github.com/eliottcassidy2000/math/commit/e9d1b2d908b0206df536b9471b9773e5b6cb5ddd), which discards the next anchor. It is a stationary input/one-mask result, not a claim about Rule 30's fixed-seed trajectory or the two-rate source.

## The phase bridge at a random site

An anchor is a 00 edge in the mask. Away from anchors the three pair states follow the noiseless cycle 11→10→01→11. In the phase frame moving with that cycle, the three-step substochastic transition is I+δ(S+S⁻¹−3I)+O(δ²), where S shifts the phase labels. This is the single-error count in the causal result. Thus after n sites with δn→v, the killed kernel, in moving coordinates, tends to e^(−v/3)P_v. The stochastic kernel P_v has diagonal A_v=(1+2e^(−v))/3, other entries B_v=(1−e^(−v))/3. The convergence is uniform for v in bounded intervals by three-step multiplication; any trailing one or two noiseless steps merely rotate the coordinate labels.

The last and next anchor determine all the information the mask gives about the phase in that interval. The observed bits outside are irrelevant conditional on the pair states 00 at the ends, by the Markov property. Inside, the observations are just non-return to 00. After an anchor the long excursion starts at 01; to hit the next anchor it must go from 10 to 00, with probability δ on the last transition. Let v and u be the scaled distances to those anchors. In a moving phase frame starting with phase 0, the ending phase b is fixed by the total length modulo three. The bridge posterior weights are proportional to
```
P_v(0,i) P_u(i,b),  i=0,1,2.
```
Their normalizer is P_(v+u)(0,b).

For completeness, at a stationary site the joint limiting law of v,u,b has density
```
(1/9) e^(−(v+u)/3) P_(v+u)(0,b) dv du.
```
Indeed for fixed distances n,m to two consecutive anchors the probability is their initial anchor intensity δ/(3−2δ) times the probability of its reset followed by the killed excursion and then the terminal δ-hit. For both distances of order 1/δ the reset into 01 succeeds with probability 1−δ; the killed excursion probability approaches e^(−(v+u)/3)P_(v+u)(0,b). Shifts of a bounded number of sites for the reset and hit just change the phase labelling and not the scaled distances. Each b restricts the pair n,m to one of three total-length residue classes, so contributes a factor 1/3 in the double Riemann sum. The small-age strips have mass O(η+δ) for scaled width η, by the stationary anchor intensity and the union bound. Large distances have exponentially small tails, uniformly for sufficiently small δ: every row of the three-step killed matrix loses at least cδ mass in one block, and stationarity makes the upper tails of the age and remaining distance equal. These controls also justify bounded-reward limits after leaving compact interior rectangles. Thus v,u are independent exponentials of rate 1/3 after summing over b, and b given v,u has the displayed endpoint distribution.

## Local optimal packing and the matching converse

On any fixed mask we can take the first batch independent in the graph of free sites: the [adjacent-drop argument](https://github.com/eliottcassidy2000/math/commit/b713a7c462f4de2f0f08c1b52d19cdb9a0d69fc7) removes the less likely zero of two selected neighbors without increasing expected cost. The only sites saved from literal reads are unselected neighbors newly pinned by selected zeros. Every other free unqueried site could still be flipped while preserving the transcript and mask, since the posterior has full support on independent free zero sets.

In an error-free block the zero indicators are one of three residue phases. If their probabilities are p₀,p₁,p₂, and f_i is the fraction of residue i queried, the expected saved density away from block endpoints is (2/3)∑ p_i f_i. There is no double pinning by two zeros at distance two in such a block. For a block of L sites, L divisible by six, independence implies f_i+f_(i+1)≤1+O(1/L) for each cyclically adjacent pair of residues, by pairing neighboring sites of those classes (the wrap class loses at most one boundary edge). The triangle polytope with these constraints at zero error, and f_i≥0, has vertices 0, the three unit vectors, and (1/2,1/2,1/2). The unit vectors are implemented by querying the predicted zeros of one phase; the half vector by a checkerboard. Thus the optimal block saving density is (2/3)max(p_max,1/2) up to O(1/L).

Here is why freezing the block posterior gives both bounds for the global two-batch optimum. Fix L, split into length-L blocks and ignore a bounded number of sites per block for seam pinning and for avoiding adjacency across constructed first batches. Blocks containing at least one wrong transition have expected total fraction at most Lδ. Conditional on a mask, these blocks may have any posterior; the expected error of replacing that posterior by its single-phase approximation is at most the actual bad-block probability, by averaging conditional probabilities. On good blocks the entire block pattern uses one phase. Conditional on interior scaled ages and remaining lengths in a compact rectangle, the bridge law varies by o(1) over a fixed block, from the uniform killed-kernel limit. Blocks near anchors or outside the rectangle are covered by the small-strip and exponential-tail bounds above. Their contribution to either bound is at most their fraction, since reads per site are bounded by one. The packing inequality bounds every independent first batch from above in saved sites; the maximizing block choice with a boundary strip removed gives a realizable independent batch and matches it from below. The strip loss is O(1/L) in density irrespective of δ. Take width to infinity, δ to zero, exhaust the interior rectangles, then let L go to infinity. For fixed δ one may work with complete observed gaps in a finite stationary segment; the incomplete gaps at the cut have finite expected length and affect only o(width). The same regeneration ratios apply to the cyclic product convention in the width-first limit, via convergence of the finite primitive pair-state transfer. No fast-noise assumption of δ·width→0 is used.

## Evaluate the expectation

Relative to the checkerboard savings of 1/3, the gain is (2p_max−1)₊/3. Under the law conditional on v,u, for b=0 the largest unnormalized phase probability is A_v A_u, with normalizer A_(v+u). For either b≠0, the largest numerator is max(A_v B_u,B_v A_u) and the normalizer is B_(v+u). Weighting by the endpoint probabilities cancels these normalizers inside the positive parts. With X=e^(−v), Y=e^(−u), the expressions 2 times numerator minus normalizer are respectively
```
[−1+4X+4Y+2XY]/9,
[−1+4 max(X,Y)−2 min(X,Y)−XY]/9.
```
If v,u are rate-1/3 exponentials, X and Y have the laws of independent cubes of uniforms. The resulting gain is precisely the integral subtracted above.

## Numerical replay

Each coordinate Lipschitz constant of the displayed integrand before the factor 1/27 is at most 42 after cubing (6+2·4 in X or Y, times 3). Exact midpoint quadrature therefore gives truncation error at most 7/(9N) for the read rate, by integrating the coordinate distance to each midpoint. The floating-point evaluation below is only for displaying the numerical value; the integral is the exact constant.
```js
let N=1200,sum=0;
for(let i=0;i<N;i++)for(let j=0;j<N;j++){
 const x=((i+0.5)/N)**3,y=((j+0.5)/N)**3;
 const a=Math.max(x,y),b=Math.min(x,y);
 sum+=Math.max(0,-1+4*x+4*y+2*x*y)+2*Math.max(0,-1+4*a-2*b-a*b);
}
const rate=2/3-sum/(27*N*N);
console.log({rate});
```
