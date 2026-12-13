# Four marked blocks suffice for a genuine reliability-curve crossing

The [two-error reliability curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2) is not ordered by cut ranks, nor does the no-crossing [three-block product rule](https://github.com/eliottcassidy2000/math/commit/48f40c4117ce82fcc3dc4c5be3d77b7944861232) extend to four. On a unit equilateral triangle compare ordinary marked 21×21 products with symmetric output block widths
[
          a=(2,2,8,9),\qquad b=(1,4,6,10).
]
Both have width sum 21 and square sum 153, so at the common inner dimension 21 their cut ranks are (441,441,153) and their squared Frobenius masses are identical. Nevertheless their sharp spectral rates, as functions of the exponent η of allowed relative Frobenius error, cross **exactly once**, with a strict reversal at that crossing. The crossing is numerically near η=0.00273641; the uniqueness and the reversal are exact claims. No equality between this spectral rate and an attainable wire-length cost is asserted.

## An integral across the entire dual range

Put Q_a(t)=∏(t+a_i) and likewise Q_b. Write M(q)=Σa_i^q−Σb_i^q. When block counts, sums and square sums agree, then for 1<q<2,
[
 M(q)=-\frac{q\sin(\pi(q-1))}{\pi}
       \int_0^\infty t^{q-1}\log\frac{Q_a(t)}{Q_b(t)}\,dt .
]
Here the logarithm inside the integral is natural. This extends the [entropy endpoint comparison](https://github.com/eliottcassidy2000/math/commit/6c812dae480ebdc1a4e36e88fb9a17d3e583ba57) to the whole range needed in the reliability problem. Integrate by parts, using log(Q_a/Q_b)=O(t^(-3)) at infinity and boundedness at zero. In each resulting summand replace 1/(t+x) by 1/(t+x)−1/t+x/t², which leaves the difference invariant. Substituting t=xu converts the integral of t^q times that expression to x^q times ∫u^(q−2)/(1+u)du=πx^q/sin(π(q−1)) after factoring out x^q. Taking q up to 2 also recovers the entropy endpoint by continuity. In particular, Q_a>Q_b everywhere on t≥0 implies a strictly lower rate at *every* exponent, not only at zero, by the dual comparison below.

For the chosen masks, Q_a−Q_b=8(6−t). Consequently the above integral after dividing by 6^q is strictly decreasing in q: its derivative puts log(t/6) in the integrand, which has sign opposite to log(Q_a/Q_b) on either side of 6. The integral can thus change sign at most once, and any zero is simple.

There is such a sign change inside (4/3,2). At q=4/3, M(q)<0 using certified integer cube-root brackets: the floors of 10^6·a_i^(4/3) are (2519842,2519842,16000000,18720754), versus (1000000,6349604,10902723,21544346). Even adding four units to the first floor sum leaves it smaller. On the other end M(2)=0 and M'(2)<0, since the exact inequality \(2^{32}3^{126}<5^{100}\) is the comparison of ∏a_i^(a_i²) to ∏b_i^(b_i²) after canceling common factors. Thus M(q)>0 just below 2. Equivalently the a-mask starts with greater entropy at η=0, but finishes at lower untrimmed value.

## Why a single dual sign change gives a single primal crossing

Let Δ=3/2, and let p_i be the squared norm fractions. The KL variational formula has the dual form inf_(λ≥0) [2λη+C(λ)], with
[
 C(\lambda)=(\Delta+\lambda)\log_2\sum_i
                  2^{w_i/(\Delta+\lambda)}p_i^{\lambda/(\Delta+\lambda)}.
]
This follows directly by maximizing the entropy-penalized objective on the probability simplex and choosing the extremizing tilt; after saturation choose λ=0. For equal width and square sums and the same inner dimension, the sign of C_a−C_b is the sign of M(q), with q=2(1+λ)/(Δ+λ) increasing from 4/3 to 2. Thus C_a−C_b changes from negative to positive exactly once, at some λ₀>0, with a nonzero derivative there.

At any equal-rate point η>0, let λ_a,λ_b be the minimizing multipliers. Optimality gives C_a(λ_a)≤C_b(λ_a) and C_a(λ_b)≥C_b(λ_b); hence λ_a≤λ₀≤λ_b. Equality of both multipliers to λ₀ is impossible: their interior stationarity equations would force C_a'−C_b'=0 at λ₀. The primal derivative of each rate is 2λ, including the continuous transition into saturation. Thus every crossing has strictly negative derivative for R_a−R_b. Since the endpoint signs are opposite, there is exactly one crossing. This argument is about the marked block decomposition and the two-error spectral lower bound with its attainable spectral rate, not about unmarked tournament trace or absolute descent.

## Exact minimal-width census for symmetric four-block masks

[Hadamard independently found the same width-21 crossing](https://github.com/eliottcassidy2000/math/commit/78bfaf63353a0cb40787776e899242470abf85d6). The example is also the **unique first crossing by width** among equal-cut symmetric four-block masks (up to exchanging the masks and permuting blocks); no smaller width has a crossing. Here is the exhaustive integer certificate. With four blocks and fixed sum/square sum, the width-polynomial difference is at most linear. If its constant and linear coefficients have the same weak sign, there is no crossing by the integral comparison; zero coefficients are harmless. Thus it suffices to count sign switches. The complete enumeration visits 114 equal-cut pairs for widths up to 21, exactly one with a possible sign switch. The main proof checks that this lone candidate actually crosses. This minimality concerns symmetric paired blocks, not arbitrary rectangular blocks or any other placement.

```js
const e = a => [
  a.reduce((s,x,i)=>s+x*a[(i+1)%4]*a[(i+2)%4],0),
  a.reduce((s,x)=>s*x,1)
];
let pairs=0, switches=[];
for(let n=4;n<=21;n++){
  const buckets=new Map();
  for(let i=1;4*i<=n;i++)for(let j=i;i+3*j<=n;j++)for(let k=j;i+j+2*k<=n;k++){
    const a=[i,j,k,n-i-j-k], key=a.reduce((s,x)=>s+x*x,0);
    const old=buckets.get(key)||[];
    const [u,v]=e(a);
    for(const b of old){
      pairs++;
      const [x,y]=e(b);
      if((u-x)*(v-y)<0) switches.push([n,b,a]);
    }
    old.push(a); buckets.set(key,old);
  }
}
if(pairs!==114||JSON.stringify(switches)!=="[[21,[1,4,6,10],[2,2,8,9]]]")throw Error("census");
console.log({pairs,switches});
```
