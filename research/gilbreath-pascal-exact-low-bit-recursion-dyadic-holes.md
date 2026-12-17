# Exact low-bit recursion and all power-of-two hole thresholds

In the apex-one subset-zeta model let F(n,k) be minimum output weight on the first n binary addresses with at most k input coefficients. Set F(n,0)=∞ and cap budgets above n at n. Strengthening [the low-bit dilation certificate](https://github.com/eliottcassidy2000/math/blob/936bea0f37de3bb7326fe94fbcad367df8557a43/research/heraclitus-pascal-low-bit-dilation-certificates.md), for **every** budget and over **every** field,
```
F(2n,k) = min(F(n,floor(k/2)), 2 F(n,k)).
```
The lower bound is its two-sheet argument, with no even-budget assumption. Split the coefficient polynomial as a+x_low b. If a uses at most floor(k/2) terms, the even output alone supplies the first bound. Otherwise b uses at most floor(k/2). If b has nonzero constant, its normalized transform is the difference of the two outputs and supplies the same bound. If b has zero constant, the two output sheets both have marked apex one and each uses at most k terms, so their sum of weights supplies the second bound. **Both branches are attainable:** multiply a smaller marked witness by 1−x_low for the first, or use a witness independent of x_low for the second, repeating its output on the two sheets. In particular for h=2^v,
```
F(h n,k) = min_(0≤i≤v) 2^(v−i) F(n,floor(k/2^i)).
```

## Power-of-two numbers of trailing holes

Work now over F₂. Let N,d,h be powers of two. Take n=N−h, budget d≤k<2d, and set w=N/d. Assume h≤d and w≥2h to stay away from the saturated highest-budget tier. Apply the exact recursion to base width N/h−1, and use [the one-hole antipodal thresholds](https://github.com/eliottcassidy2000/math/blob/debc96cdb6d2e20183a2be9b3a44854fc68ae225/research/gilbreath-one-hole-apex-all-budget-antipodal-threshold.md). The answer is
```
F(N−h,k) = w                                      if 2d−k>h,
F(N−h,k) = w − h/2^ceil(log2(2d−k))                otherwise.
```
Indeed the term indexed by i has inherited full-cube output w before the saving and saves exactly 2^(v−i) when floor(k/2^i)=2(d/2^i)−1, or equivalently when the residual budget 2d−k≤2^i. The boundary base tier d/2^i=1 uses the constant polynomial and obeys this same statement. Taking the smallest surviving i gives the maximum saving.

For N=128, h=4, d=8, the exact outputs at budgets 8–15 are 16,16,16,16,15,15,14,12. In particular **there is no three-output saving** at any budget in this tier: it jumps directly from two to four. With h=2 this reduces to the [two-hole result](https://github.com/eliottcassidy2000/math/blob/c11465579f7f8331aa6932583f490b528bdc40e7/research/gilbreath-two-hole-all-budget-parity-threshold.md) away from saturation. This concerns the local Pascal support frontier, not prime realizations.
