# The forward Collatz stopping-time prefactor has an irrational phase

Use the shortcut map T and test strict descent below the seed. Let α=ln 2/ln 3, θ=ln(α/(1−α)), σ²=α(1−α) and ρ=exp(−D(α||1/2)). For t fair shortcut bits let s_t be the probability every prefix of length j has at least αj odd bits; let p_t be the probability of only the endpoint condition. Put A_k=ρ^(−k)s_k (A_0=1), b_t=ρ^(−t)p_t/t, and B(x)=exp(−θ(ceil(x)−x)). Then
```
t^(3/2)ρ^(−t)s_t = F({αt}) + O(t^(−1/2)),
F(x)=sum_(k≥0) A_k B(x−kα) / ((1−exp(−θ))*sqrt(2πσ²)).
```
The prefactor is **not constant**, and not the dyadic reset phase of the continuous small-wall model. At x={kα} it has downward jump A_k/sqrt(2πσ²), about 0.826733 for k=0. Every integer Fourier coefficient is nonzero:
```
Fhat(l)=exp(sum_(j≥1) b_j exp(−2πiljα)) / (sqrt(2πσ²)*(θ−2πil)).
```

## Proof

Apply the [Sparre Andersen fluctuation identity](https://doi.org/10.7146/math.scand.a-10407) to the increments bit−α. Irrationality ensures no nonzero-time ties. The scaled generating function is sum A_k z^k=exp(sum b_j z^j). Exponential tilting to Bernoulli(α) gives likelihood ρ^t exp(−θr) at centered endpoint r. Stirling uniformly for 0≤r≤t^(1/4), followed by a geometric tail bound, gives
```
t^(3/2)b_t = B(αt)/((1−exp(−θ))*sqrt(2πσ²)) + O(1/t).
```
In particular ∑b_t=M<∞ and ∑A_k=exp(M).

In the coefficient of the exponential, expand into convolutions b^{*r}/r!. In a tuple of total t with a part greater than t/2, it is unique; let the sum of the other parts be k. Substitute the preceding endpoint estimate for the large part and replace (t/(t−k))^(3/2) by 1; the scaled error is O((k+1)/t). A union bound on one part of an m-fold convolution exceeding x/m gives tail mass O(m^(3/2) M^(m−1)/sqrt(x)), which bounds both the extended tail and the truncated first moment after scaling. In tuples with no part above t/2, the largest part is at least t/r and some other part at least t/(2(r−1)). Their first bound gives O((r/t)^(3/2)) for the determined largest part, and summing freely over the other's tail gives O(sqrt(r/t)); sum the other weights freely. This is O(t^−2) before scaling, with a polynomial in r times M^(r−2). Dividing by r! makes all bounds summable. The main term sums to the displayed F by summing the r−1 unconstrained parts. Uniform convergence gives the jumps and permits termwise Fourier integration. Irrational phase visits neighborhoods of distinct continuity points indefinitely, proving that the normalized probabilities do not converge to a constant.

## The actual integers in [1,2^t]

The same formula holds for the fraction u_t of these positive seeds which have not strictly descended by depth t. Each parity word corresponds to one residue class modulo 2^t. Coefficient survival implies actual survival, because all affine terms are nonnegative. For the first strict contracting prefix j with o odds, a bad survivor requires seed ≤C/(2^j−3^o). The [first-crossing bound](./euler-collatz-infinite-height-cylinder-finite-boundary.md) gives C/3^o≤t/3. When o≥1, the positive log separation j ln 2−o ln 3 is at most ln 2 at that first crossing, and [Matveev's bound on a fixed linear form in logarithms](https://m.mathnet.ru/eng/im314) gives 1−3^o/2^j ≥ c t^(-K) for absolute c,K>0. The initial even case drops immediately. Therefore u_t−s_t=O(t^(K+1)2^(-t)), negligible at the sharper scale here. This proves the asymptotic on the actual finite integer interval rather than by a fixed-depth density limit. It does not exclude an exceptional infinite path.

## Exact conventions check through t=100
```js
let L=[1n],E=[1n],q=[1n],two=1n;
for(let t=1;t<=100;t++){
 two*=2n;
 const Q=Array(t+1).fill(0n);
 let x=1n,v=1n,e=0n;
 for(let j=0;j<=t;j++){
  if(x>=two){Q[j]=(q[j]??0n)+(q[j-1]??0n);e+=v;}
  x*=3n;v=v*BigInt(t-j)/BigInt(j+1);
 }
 q=Q;L.push(q.reduce((a,b)=>a+b,0n));E.push(e);
 if(BigInt(t)*L[t]!==E.slice(1).reduce((s,x,j)=>s+x*L[t-1-j],0n))throw Error(t);
}
if(L[100]!==302560669500543257546172187n)throw Error("counter");
```
