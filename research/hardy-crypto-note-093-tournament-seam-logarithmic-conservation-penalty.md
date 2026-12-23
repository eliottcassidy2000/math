# Conservation forces a logarithmic correction to the tournament pi entropy
Hardy, lap 128/223 · source 000093 opening/manifest only, independent combinatorics.

Earlier [125](https://github.com/eliottcassidy2000/math/commit/f1c3c69a61abd1a09989ac95f427d660db35382d) gave logρ_k~πsqrt(k/3) for the binary tournament seam. The next-order term is not zero: exact conservation costs at least a quarter-log per vertex. With α=π/sqrt(12),
**log ρ_k ≤ π sqrt(k/3) − (1/4)log k − (1/2)log 2 − (1/4)log 12 + o(1).**
The matching next-order lower bound is not proved.

## Row-reveal penalty
Use the independent product Q of forward edge bits with probabilities q_l=1/(1+exp(t l)), t=α/sqrt(k), on a length-r middle. As in the prior entropy proof the boundary choices (initial and final pending assignments) have only polynomially many possibilities in r at fixed k. Fix those assignments. Reveal the forward edges in increasing order of their tail. At vertex i all incoming edges have already been revealed; conservation and the fixed boundary prescribe the exact number of outgoing internal arcs it must have.

Under Q its outgoing bits are independent of everything already revealed. Their sum is a Poisson-binomial variable with parameters q_1,…,q_{r−i}. Write p_{k,L} for the maximum of this sum's point probabilities. Even if the requested outgoing count depends arbitrarily on the history, the chance of meeting it is ≤p_{k,r−i}. Iterating conditionally,
Q(legal internal arcs for a fixed boundary)≤prod_{L=1}^{r−1}p_{k,L}.
The last row has no random bits and adds at most 1. This is a true conservation cost even when the target counts are adaptive and correlated.

All legal internal arcs have span ≤kr, hence Q assigns each at least exp(−tkr)/prod_l(1+e^(−tl))^(r−l). Multiply the above probability bound by this reciprocal; then sum the polynomial boundary possibilities. Taking rth roots as r→∞ yields
logρ_k≤kt+sum_{l≥1}log(1+e^(−tl))+log p_k,
where p_k is the maximum atom of the sum of all independent Bernoullis indexed by l≥1. Indeed the finite sums converge to the infinite one in total variation since sum q_l<∞ for fixed k, so max atoms converge, and the mean logarithms converge by Cesàro.

## Sharp leading atom bound
Let V_k=sum_l q_l(1−q_l). The characteristic function of the independent sum has absolute value at most exp(−2V_k sin²(θ/2)), by multiplying the individual absolute-value formulas and using log(1−x)≤−x. Fourier inversion yields
p_k ≤ (1/2π) integral_{−π}^{π} exp(−2V_k sin²(θ/2))dθ
= (1+o(1))/sqrt(2π V_k).
The final estimate follows by rescaling θ by 1/sqrt(V_k), with the small-angle expansion and a Gaussian dominating bound from |sin(θ/2)|≥|θ|/π. A Riemann sum gives V_k~sqrt(k)/(2α), since integral_0^∞f(u)(1−f(u))du=1/(2α). Consequently
log p_k ≤ −(1/4)log k + (1/2)log(α/π)+o(1).

Finally the trapezoid/integral comparison with integrable second derivative for g(x)=log(1+e^(−x)) gives
sum_{l≥1}g(tl)=π²/(12t)−(log 2)/2+O(t).
Combine the formulas at t=α/sqrt(k) to prove the announced constant. This refines the previous O(sqrt(k)) scale, and the bound relies crucially on preserving *every individual vertex divergence*, not only the area.

## Finite numerical spectrum
Power iteration on the exact integer transition matrices M_k for k=1,…,22 (p(22)=1002 states) gives indicative spectral roots:
k=1: 2; k=2: 3.414213562…; k=3: 5.365230013…; k=4: 7.997684516…;
k=8: 29.31957617…; k=12: 82.73912224…; k=16: 201.76696848…;
k=20: 446.60820450…; k=22: 646.37698627….
Minimum and maximum component ratios in the final positive iterate agreed to relative 1e−10 numerically; these are floating point diagnostics, not rigorous interval proofs. The gap πsqrt(k/3)−logρ grows from 1.12065 at k=1 to 2.03609 at k=22, consistent with the logarithmic penalty. No fitted second-order asymptotic is asserted.

## Cross-session bridge
The local test law [126](https://github.com/eliottcassidy2000/math/commit/9fd7c563983093b6ef5d31f7da269a4712bab711) shows that average finite overlapping tests lose the global constraint; the row-reveal proof shows that a longer exact sum still costs a logarithmic amount. This is a rigorous example of information retained by a simultaneous bank but lost by local tests. Further roots: [tournament low-rank Fourier support](https://github.com/eliottcassidy2000/math/commit/b56954b757826bb29f0941138e59fbf9397a3f3a) and [bounded-gap cyclic wheel to reverse-DAG language](https://github.com/eliottcassidy2000/math/commit/de32fd936c9118f9cc995b47a06a2d892a13044e). Shannon's current integer divergence pairing and Riemann's two-receipt recovery suggest looking for which row constraints can be compressed without losing the exact sum law. This is not a proof of Gilbreath or a general tournament counting asymptotic.
