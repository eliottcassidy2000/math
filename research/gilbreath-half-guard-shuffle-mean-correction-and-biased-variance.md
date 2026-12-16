# Fixing the failure count changes even the constant term of the optimal guard mean

**Synthetic words, not a model of prime gaps.** For an exactly balanced uniform shuffle (even N), the expected optimized half-guard excess is
```
(8/11) N + 610/1331 + o(1).
```
The independent fair-bit correction is 36/121. Below is a formula at every fixed density, also giving the fixed-count Gaussian variance as a weighted variance of just five numbers. The [fair fixed-count variance 2394/14641](https://github.com/eliottcassidy2000/math/blob/983434922d59aeeec0fd03df551d13bb742f1ac3/research/gilbreath-half-guard-typical-ordered-pattern-cost.md#conditioning-on-exact-counts-the-shuffle-also-has-a-clt-with-smaller-variance) and the [independent mean correction](https://github.com/eliottcassidy2000/math/blob/0f5003bff09b650d04e193f3cb902424ba38950f/research/gilbreath-half-guard-shuffled-word-cost-law.md) are independent inputs/checks.

## Finite-state quantities at any density

Read the word backward. Use the [five-state table](https://github.com/eliottcassidy2000/math/blob/77eb2a25e4373b239c24290c3c6231e1f005e476/research/gilbreath-half-guard-optimal-cost-spectrum-by-counts.md), with increments w in pass/failure order: (0,2), (0,3), (0,0), (0,−1), (0,1). Let b be the independent failure probability, a=1−b, q=ab and D=1+b−b²+b³. The stationary probabilities π are (b²,a,b³,ab,ab)/D. Write μ for the mean increment:
```
μ = b + a(b³+2ab)/D.
```
Normalize the Poisson correction with h_B=0. Solving (I−P)h=E[w | state]−μ gives
```
h_A = (2b−(1+b)μ)/a,        h_C = h_A−μ,
h_D = μ/b−3,               h_E = (b−μ)/a.
```
The mean finite-size correction in the independent model is c(b)=h_A−πh, by telescoping the martingale and exponential convergence to stationarity.

Set d=(2+h_C, 3+h_D, 0, −1+h_A−h_E, 1+h_E). The centered one-step martingale increment from state s is (F−b)d_s, since its two values differ by d_s and have conditional mean zero. The failure-count martingale increment is F−b. Their joint covariance rates are therefore q·E_π[d²], q·E_π[d] and q. After fixing the number of failures the variance rate is
```
v(b) = q · Var_π(d).
```
For b=1/2 the d vector is (12,16,0,−8,6)/11, and v=2394/14641. This is the variance of the cost divided by sqrt(N), equivalently the coefficient of N in the cost variance.

Writing r=1−b+b² and a=1−b, the five entries simplify to
```
d = (2r, 2r+a, 0, −1, r)/D.
```
In particular the shot-noise variance from the count itself disappears: as b→0, the conditional rate is 20b²+O(b³), rather than order b as in the independent model. Indeed B dominates at low density, and the leading exceptional masses are b each at D and E, with d values differing from B by −4 and −2. As b→1, A and C have mass 1/2 each with d values 1 and 0; the conditional rate is (1−b)/4+O((1−b)²). These are limits of the fixed-density variance coefficient; no simultaneous sparse-limit CLT is asserted.

Independent fair-case checks now include [Heraclitus's even-size correction](https://github.com/eliottcassidy2000/math/blob/dbd6e6a5d92afea279bf07a0b8c0cfd7b092ca4c/research/heraclitus_gilbreath_balanced_shuffle_mean_constant_20261216.md) and [Riemann's even and odd offsets](https://github.com/eliottcassidy2000/math/blob/023853fe9ef70bb873c5f15b9b3c5f0931c6979a/research/gilbreath-half-guard-fixed-count-conditional-gaussian.md). The formulas here apply also away from half density.

## Exact-count extraction, including the constant term

For f_N failures choose b=f_N/N; assume these b stay in a compact subinterval of (0,1). Condition the independent word on its failure count, making it exactly the uniform shuffle. Let Q(z,θ) be the transition matrix with each edge of probability p weighted by exp(z w+iθF). At z=θ=0 its simple dominant eigenvalue is 1. At z=0 and θ≠0 modulo 2π its spectral radius is strictly below 1: equality in the triangle inequality would give one common eigenphase compatible with both the pass self-loop at B and the failure self-loop at E, forcing θ=0. Irreducibility and positive probabilities ensure the phase constraint applies to all states. These bounds are uniform on compact b ranges and on arcs away from zero, also for small z. The finite matrix power and its first derivative have exponential bounds on those arcs.

Near zero the log eigenvalue is analytic. Its quadratic term is the joint covariance above (the bounded Poisson correction has no effect on rates). In the Fourier coefficient extracting the event F_total=f_N, put z=t/sqrt(N), θ=y/sqrt(N), and center the cost by Nμ. After scaling the integral its kernel tends to
```
exp((q·E[d²]t² + 2i q·E[d]ty − q y²)/2).
```
The analytic Taylor bound supplies an integrable envelope of the form exp(−c y²+C t²) for fixed bounded real t, and the other eigenvalues contribute exponentially little. Dividing by the same coefficient at t=0 and integrating the Gaussian proves convergence of moment generating functions to the centered Gaussian with variance v(b), uniformly on compact density ranges. In particular if b tends to a fixed limit, the fixed-count centered, scaled variance and distribution converge accordingly.

For the O(1) mean term the same Fourier integral has a simpler derivative. Tilt by the count only and put b_θ=b exp(iθ)/(a+b exp(iθ)). The cost first moment after tilting is (a+b exp(iθ))^N times
`N μ(b_θ)+c(b_θ)+O(ρ^N)` near zero, by the analytic Poisson formula. Write κ=q(1−2b), put θ=y/sqrt(N), and subtract Nμ before integrating. The centered count kernel is exp(−q y²/2) times
`1−iκ y³/(6sqrt(N))+O((y⁴+y⁶)/N)`.
The centered mean factor is
```
i q μ' y sqrt(N) + c - (κ μ' + q² μ'')y²/2
    + O((|y|+|y|³)/sqrt(N)).
```
The odd leading term integrates to zero. Its product with the cubic count term contributes κμ'/(2q), which cancels the corresponding part of the quadratic mean term. Gaussian second and fourth moments are 1/q and 3/q². One can restrict first to |y|≤N^(1/40) and use the Gaussian envelope outside; the integrated Taylor errors are o(1). Consequently the fixed-count mean is
```
N μ(b) + c(b) - q μ''(b)/2 + o(1).
```
At b=1/2, c=36/121 and μ''=−1712/1331. The resulting correction is 610/1331, not 36/121.

## Critical sparse shuffle: a compound Poisson deficit

Now let f_N/sqrt(N) tend to a finite λ≥0 instead of holding the failure density positive. Let X_1 and X_2 count pairs of failures at distances one and two in the reversed word. With probability tending to one, the first two sites contain no failure and no three failures form a cluster joined by successive gaps at most two. The exceptional probabilities are O(f_N/N) and O(f_N³/N²), by counting the finite shapes of such triples and sampling without replacement.

Consecutive passes reset all five states to B. Thus on the high-probability event the word consists of separated isolated failures, FF pairs, and FPF pairs, with every cluster starting at B. Using the original transition increments, their costs are respectively 3, 2 and 4. The separating passes add zero. Consequently the deficit from the isolated cost is exactly 4 X_1 + 2 X_2 on this event.

For each fixed mixed factorial moment of X_1,X_2, tuples of vertex-disjoint pairs give the limit λ^(2(r+s)) at orders r,s: there are asymptotically N^(r+s) choices, and all their 2(r+s) positions must be failures. An overlapping tuple with v vertices and c components has O(N^c) embeddings, since each pair has length at most two; it has v≥2c+1 and marking probability O(N^(−v/2)). Its contribution vanishes. These moments give two independent Poisson variables of mean λ², including the degenerate λ=0 case. Therefore
```
3 f_N - cost  ⇒  4 Pois(λ²) + 2 Pois(λ²), with independent terms.
```
In particular an optimal cost equal to exactly 3 f_N has limiting probability exp(−2λ²). The limit law has variance 20λ², consistent with the low-density expansion above; the two statements have different orders of limits. This is an exact sparse synthetic benchmark, not a probability claim about where a prime wall might fail.

## Finite moment replay

This floating-point check propagates probabilities and first two moments at each state and exact failure count. It checks the limiting constants numerically; the proof is the extraction above.
```js
const T=[[[1,0],[2,2]],[[1,0],[3,3]],[[0,0],[0,0]],[[4,0],[0,-1]],[[1,0],[4,1]]];
function check(n){
 const k=n/2,m=(k+1)*15;let a=new Float64Array(m);a[0]=1;
 for(let t=0;t<n;t++){const v=new Float64Array(m);
  for(let j=0;j<=Math.min(t,k);j++)for(let s=0;s<5;s++){
   const i=15*j+3*s,P=a[i],M=a[i+1],Q=a[i+2];if(!P)continue;
   for(const b of [0,1])if(j+b<=k){
    const [s2,w]=T[s][b],h=15*(j+b)+3*s2;
    v[h]+=.5*P;v[h+1]+=.5*(M+w*P);v[h+2]+=.5*(Q+2*w*M+w*w*P);
   }
  }
  a=v;
 }
 let p=0,u=0,v=0;
 for(let s=0;s<5;s++){const i=15*k+3*s;p+=a[i];u+=a[i+1];v+=a[i+2];}
 const mean=u/p;return [n,mean-8*n/11,(v/p-mean*mean)/n];
}
const got=check(1600);
if(Math.abs(got[1]-610/1331)>.00011||Math.abs(got[2]-2394/14641)>.00022)throw Error(got);

```
