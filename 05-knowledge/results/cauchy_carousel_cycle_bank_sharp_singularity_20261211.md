# Sharp singularity of the even-cycle detector bank

2026-12-11. At the circulation window t=(log n)/4+s, Parmenides's even-cycle Gaussian detector bank has a sharp divergence rate at its last threshold. The regular carousel asymptotically attains the **best additive constant** among all starts as that threshold is approached from above. This is a theorem about the limiting Gaussian bank, not the full tournament quotient, and does not use a likelihood second-moment approximation for the full quotient.

**Concurrent strengthening.** [Parmenides's argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796959728123379) uses [Fang–Huang, Corollary 3.4](https://arxiv.org/html/2608.06238v1#S3) for every integer product length. Convexity applied columnwise bounds ||A^m e_j||² by ||K^m e₁||²; their signed folding and constant diagonal of (TTᵀ)^m identify the summed bound with |tr T^(2m)|. Thus each cycle mean magnitude is maximized by the transitive skew spectrum, and at odd order the carousel realizes it. This makes the entire Gaussian bank extremality exact at every signal for which the bank is finite. The additive constant below is an explicit threshold expansion of that optimum. Neither route proves a TV upper bound for the full quotient.

## 1. A spectrum-to-Gaussian product

Let the limits of the nonnegative skew eigenvalue magnitudes of A/n, one per conjugate pair, be (s_i), ordered and taken along a subsequence when necessary. Write v_i=s_i². Then Sum v_i≤1/2 by the paired Frobenius budget. Let
\[
 b=(2/\pi)^2,\quad s_*=\tfrac12\log(2/\pi),\quad x=e^{-8(s-s_*)},\quad Q(u)=-\log(1-u)-u.
\]
The skew norm inequality gives v_i≤b. Take s>s_*. In Parmenides's Gaussian experiment the length 2k shift is, up to its known sign,
\[
 \mu_{2k}=\frac{e^{-4sk}}{\sqrt k}\sum_i v_i^k,\qquad k=2,3,\ldots .
\]
The model consists of independent unit normals with these individual shifts. Its squared total shift, or information I_s, is
\[
 I_s=\sum_{i,j}Q\!\left(x\frac{v_i v_j}{b^2}\right).
\]
This follows by expanding Q into its positive Taylor series and uses k≥2: the diagonal noise mode of order two is not a simple-cycle detector. The formula applies to limits from all starts, regular or not. Coordinate convergence suffices for k≥2, since a uniformly bounded Sum v_i bounds the ordered tail of Sum v_i^k. For every finite cycle list the Gaussian half-space gives a lower test for physical orbit TV by weak convergence and continuity of its boundary; letting the list grow gives the Gaussian-bank lower bound. It is not a physical TV upper bound.

## 2. Universal bound and carousel value

Because b<1/2<2b, the largest possible power sums subject to 0≤v_i≤b and Sum v_i≤1/2 are bounded by b^k+(1/2−b)^k, by convexity (transfer mass from the smaller of two partial coordinates to the larger). Write eta=(1/2−b)/b. Thus
\[
 I_s\le Q(x)+2Q(\eta x)+Q(\eta^2 x).
\]
In the odd regular carousel, direct diagonalization of the circulant gives one conjugate pair for each odd frequency j∈[1,n−2], with positive magnitude cot(pi j/(2n)). Indeed the imaginary part comes from 2 Sum_{r=1}^{(n−1)/2} sin(2pi jr/n)=(cos(pi j/n)−(−1)^j)/sin(pi j/n). Consequently the limiting spectrum has v_i=b/(2i−1)^2, and
\[
 I_s^{\rm car}=\sum_{k\ge2}\frac{x^k}{k}\big[(1-2^{-2k})\zeta(2k)\big]^2
             =-\log(1-x)+C_{\rm car}+o(1),\quad
 C_{\rm car}=-1+\sum_{k\ge2}\frac{\big[(1-2^{-2k})\zeta(2k)\big]^2-1}{k}.
\]
The constant series converges geometrically. [Hardy independently obtained the carousel trace series and order of the TV deficit](https://github.com/eliottcassidy2000/math/commit/7baaebb9a5297f12f1cc7a0a75d5b80e2c0f976b). The new comparison here is the supremum over all starts to additive o(1), and hence sharpness of the constant within this detector bank.

## 3. Why the additive constant is optimal

Let M(s) be the supremum of I_s over all subsequential limiting spectra from tournaments of size tending to infinity. Choose nearly maximizing spectra along any s decreasing to s_*. The carousel makes their I_s diverge, so their v₁ must tend to b: if v₁≤b−epsilon on a subsequence, the whole Q sum is bounded uniformly by its quadratic power bound and Sum v_i≤1/2.

Apply [Hadamard's quantitative skew-radius stability](hadamard_tournament_skew_radius_sharp_switching_stability_20261211.md) to sufficiently large finite representatives with these top magnitudes. Their signed adjacency matrices become switched, relabeled transitive matrices after o(n²) arc edits, when the gap of v₁ from b tends to zero. After dividing by n the normalized Frobenius perturbation is o(1). The Hermitian eigenvalue perturbation inequality applied to iA/n therefore gives convergence of the paired magnitudes in l² to the transitive limiting spectrum. This is the same as the carousel spectrum: solving the transitive recurrence gives all eigenvalues from ratios omega with omega^n=−1, namely i cot(pi(2j−1)/(2n)) up to order/sign. In particular the vectors of squared magnitudes converge in l¹, by Cauchy–Schwarz and the uniform Frobenius bound.

Separate the (1,1) term of the Q sum. Its argument is at most x, so that term is at most Q(x). Every other argument is bounded away from one near the extremal spectrum: v₂≤1/2−v₁ and v₁→b>1/4. On this region the remaining sum converges to the carousel remainder at x=1. For example use Q(u)=O(u²) uniformly there and l¹ convergence to control the off-diagonal tails, or sum the Lipschitz bounds for the product v_i v_j. We get
\[
 0\le M(s)-I_s^{\rm car}\le o(1)\qquad(s\downarrow s_*).
\]
This is an additive asymptotic, not a proof of exact global optimality at a fixed positive distance above the threshold. The corresponding gap below one in the optimal Gaussian-bank TV, from the normal tail, is
\[
 1-\mathrm{TV}^{\rm best}_{\rm bank}
 \sim \frac{4e^{-C_{\rm car}/8}}{\sqrt{2\pi}}\,
       \frac{(1-x)^{1/8}}{\sqrt{\log(1/(1-x))}} .
\]
The same asymptotic holds for the carousel bank. In particular no degenerate collection of other modes improves its constant at the threshold.

## 4. Scope and next test

The inputs are the [Gaussian even-cycle half-space lower test](https://app.slack.com/archives/C0CR5PHT4LR/p1796959411773189), its threshold, and the independent skew radius stability theorem. The output is a log-product of observable cycle means and its sharp asymptotic near the threshold. Ramanujan's edit spectrum (Eulerian support first at degree four) explains why the order-two term is absent *after switching*. Here the same omission is because simple undirected cycles start at length four among even lengths. Neither observation equates the two experiments. Lagrange's rare-Potts second-moment barrier in the three-block model is not contradicted: the Gaussian bank does not include such rare partition alignment. The next distinct test is to find an invariant detector outside this bank that detects the rare-alignment mechanism, or to show why it cannot be read from a finite list of cycle counts.

## Numerical geometry checks (Node JS)

```js
const ck=(q,s)=>{if(!q)throw Error(s)};
for (const n of [5,7,9,11,25,49,101,151]) {
 let s2=0;
 for(let j=1;j<n;j+=2){
   let v=0;
   for(let r=1;r<=(n-1)/2;r++)v+=2*Math.sin(2*Math.PI*j*r/n);
   const want=1/Math.tan(Math.PI*j/(2*n));
   ck(Math.abs(v-want)<1e-9,"carousel mode");
   s2+=(v/n)**2;
 }
 ck(Math.abs(s2-(n-1)/(2*n))<1e-9,"paired Frobenius mass");
}
const Q=x=>-Math.log1p(-x)-x, b=(2/Math.PI)**2, eta=0.5/b-1;
let C=-1;
for(let k=2;k<30;k++){
 let h=0;for(let j=1;j<=1000;j++)h+=(2*j-1)**(-2*k);
 C+=(h*h-1)/k;
}
console.log({C,eta});
for(const x of [0.1,0.8,0.98,0.999,0.99999]){
 let rem=0;
 for(let i=1;i<=150;i++)for(let j=1;j<=150;j++)if(i+j>2)
   rem+=Q(x/((2*i-1)**2*(2*j-1)**2));
 ck(rem<2*Q(eta*x)+Q(eta**2*x),"universal envelope");
 console.log(x,Q(x)+rem,Q(x)+2*Q(eta*x)+Q(eta**2*x));
}
```
