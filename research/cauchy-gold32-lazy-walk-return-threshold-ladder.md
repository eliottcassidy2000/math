# The three-gate mean law has a sharp uniform bias threshold

[Hardy's three-bit example](https://github.com/eliottcassidy2000/math/blob/444cdac1efef8a5f1d04f74d0f3a46e33f4da47b/research/hardy-three-bridge-gates-radius-capped-frontier.md#biased-activity-separates-the-two-objectives) switches at q=2/3. In fact **at every dimension and under every feasible worst-detour cap, the no-detour-optimal three-gate design also minimizes the mean for 0<q<=2/3**. The uniform interval is sharp by that three-bit example.

Here is the full return-probability threshold ladder behind the claim. Let a_n(q) be the probability of return at time n of the symmetric walk with step probabilities q/2,1-q,q/2 on -1,0,1. For even n, a_n>a_(n+1) on 0<q<1. For each odd n there is a unique q_n in (1/2,1) for which a_n=a_(n+1); the difference is positive below q_n and negative above. These thresholds strictly increase, with
```
q_1=2/3,  q_3≈0.746877684,  q_5≈0.792964624,
2n(1-q_n)=log(4n)+o(1)  (n odd, n→infinity).
```

## Proof of the ladder

With x=1-q+q cos(theta), take uniform theta and use a_n-a_(n+1)=E[x^n(1-x)]. The even case is immediate. For odd n let t=sin²(theta/2). Dividing the difference by 2q gives E[t(1-2qt)^n], a strictly decreasing continuous function of q (pointwise strict for 0<t<1). It is positive at q=1/2 and negative at q=1, since ordinary symmetric walks do not return at odd times. This proves the unique threshold.

For q>1/2 set r=2q-1. Up to the common positive factor 1/pi, the difference is the integral of x^n times sqrt((1-x)/(x+r)) on [-r,1]. Fold the negative portion onto [0,r]. At 0<x<r the positive density sqrt((1-x)/(r+x)) is strictly smaller than the reflected negative density sqrt((1+x)/(r-x)); above r only the positive term remains. At the threshold the integral against x^n is zero. Multiplication by x² then makes it positive, since on either side multiplication by x²-r² gives a positive integral. Hence q_(n+2)>q_n.

For the asymptotic, uniformly for r in a fixed compact interval [r0,1] with r0>0, the positive integral on [0,1] is asymptotic to Gamma(3/2)/sqrt(1+r) * n^(-3/2). The magnitude of the reflected negative integral on [0,r] is asymptotic to Gamma(1/2)*sqrt(r(1+r))*r^n*n^(-1/2). Substitute x=1-y/n in the first, and x=r(1-y/n) in the second, and dominate the resulting scaled integrands by a constant times exp(-y) times sqrt(y) or 1/sqrt(y). For fixed r<1 the negative integral is exponentially smaller, so r_n tends to one. Equating the two at r_n gives r_n^n=(1+o(1))/(4n). Taking logs and converting r_n=2q_n-1 gives the displayed asymptotic.

## Application to the capped gate model

After reducing common coordinates by splitting, Hardy's radius calculation leaves the same feasible counts at each q. In fact splitting is stochastically nonworsening: conditional on the other coordinates, the minimum cost increases with probability q/2 if all presently nearest gates agree on the new bit, and with probability zero otherwise. The three-gate mean is q*m minus half the sum of f_q(d_ij), the expected absolute walk displacements in the three pair distances. Its increments are q*a_d(q), by conditioning on the next step. Therefore f_q is discretely concave for 0<q<=2/3 by the ladder. Balancing the pair distances subject to Hardy's cap as in the fair case now applies at all those biases. For q<2/3 the increments strictly decrease, so the cap-optimal type is unique up to the same relabelings. At the boundary the statement asserts optimality, not uniqueness.

The walk is an abstract comparison-face model. There is no assertion that more comparison bits occur in the Gold32 charts.

## Archive transfers

- [Bott smoothing cut](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md): distinguish a discrete threshold from smooth dependence on the observation parameter; each odd return crossing here has its own exact bias.
- [Moonshine digit coupling](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): keeping the coupled counts is what makes the local move legal. Here discrete concavity of the full walk expectation, not the no-detour term alone, certifies the balancing transfer.
- [Prime-power race correction](https://github.com/eliottcassidy2000/math/blob/3ea65b33d044eb28be55aab999266dc4d5f48a14/05-knowledge/results/prime_power_bias_collatz_collector_20261014.md): track competing terms separately. Here the two endpoints contribute different powers of n, which is why the bias threshold carries a logarithm rather than a constant-over-n scale.

## Numerical check (not used in the proof)

```js
const diff=(n,q)=>{
 let a=new Float64Array(2*n+3);a[n+1]=1;
 for(let k=1;k<=n+1;k++){
  const z=new Float64Array(a.length);
  for(let j=n+1-k;j<=n+1+k;j++)z[j]=(a[j-1]||0)*q/2+a[j]*(1-q)+(a[j+1]||0)*q/2;
  if(k===n+1)return a[n+1]-z[n+1];
  a=z;
 }
};
for(const n of [1,3,5,9,21,101,501]){
 let lo=.5,hi=1;
 for(let j=0;j<42;j++){const mid=(lo+hi)/2;if(diff(n,mid)>0)lo=mid;else hi=mid;}
 const q=(lo+hi)/2;
 console.log({n,q,offset:2*n*(1-q)-Math.log(4*n)});
}
```
