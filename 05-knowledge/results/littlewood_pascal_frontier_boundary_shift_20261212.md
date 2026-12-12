# The Pascal frontier's finite boundary shifts the Gaussian crossover

For the [irregular valuation-tree fixed-bank frontier](https://github.com/eliottcassidy2000/math/commit/45d391b8e73c8244ee4cce9f82d455be8c99eb03), let Δ≥2 be maximum degree, T=2k+s+1 the required distance, h the height bound, and D the noiseless rank bound. Write n=h−1, m=Δ−1 and K(z)=1+z+⋯+z^m. The initial row is B(j)=0 for j≤0 and otherwise
```
B(j)=min(uT, Δ floor(T/2)+u(T mod 2)),  u=min(j,m).
```
Let C=B(m), a_j=B(j)−B(j−1) for 1≤j≤m, and A(z)=Σ_j a_j z^j. The recurrence therefore has generating function K(z)^n A(z)/(1−z).

The boundary-step representation and central expansion below were independently obtained in [Hadamard’s concurrent note](https://github.com/eliottcassidy2000/math/commit/1af150714084eb9f24ecdfdf953e006c49e5ff4b). The additional quantitative result here is the uniform relative-error estimate for the two tilted tails.

## Exact shifted-dice law

Let U_i be iid uniform on {0,…,m}, S_n their sum, and J independent with P(J=j)=a_j/C. Then **the exact frontier at every rank** is
```
F(h,D) = C Δ^n P(S_n+J ≤ D).
```
The factor CΔ^n is the plateau. At a given Δ, the distance parameter T appears only in the scale C and the boundary roll J, not the n dice. In particular let μ=m/2 and σ²=(Δ²−1)/12. Using a continuity correction, uniformly for bounded (D−nμ)/√n,
```
F(h,D)/(C Δ^n)
  = Φ((D+1/2−nμ−E[J])/(σ√n)) + O_Δ,T(1/n).
```
So the first displacement of the crossover from nμ is E[J]−1/2, where E[J]=Σ_(j=0)^(m−1) (1−B(j)/C). This retains the actual integer D instead of silently dropping the floor. In degree 4, T=3, A(z)=3z+3z²; the displacement is 1. In degree 2, J=1 and the displacement is 1/2 for every T.

There is also a full second correction. Set x=(D+1/2−nμ−E[J])/(σ√n), let φ be the standard normal density, and let κ₄=E[(U−μ)^4]−3σ⁴=−(Δ⁴−1)/120. For bounded x,
```
F(h,D)/(C Δ^n)
  = Φ(x)
    + φ(x)/n · [ x(1/24−Var(J)/2)/σ²
                 − κ₄ (x³−3x)/(24σ⁴) ]
    + O_Δ,T(n^(−3/2)).
```
The 1/24 term is genuinely lattice, and the variance of J is separate from the fourth cumulant of the die. Even after the first correction is absorbed into the threshold, boundary randomness is still visible in the second.

Proof: Fourier inversion around zero for the symmetric uniform die gives each point mass as the Gaussian density of variance nσ² plus its fourth derivative times nκ₄/24, with uniform absolute error O_Δ(n^(−5/2)). Indeed the fourth-order term in the centered log characteristic function is κ₄ t⁴/24, the next error is order t⁶, and the other frequencies are exponentially small by span one. Sum over O(√(n log n)) sites, discarding tails by bounded-variable Chernoff bounds. At the cutoff y=D−j+1/2, midpoint summation of a smooth density f gives its integral up to y minus f′(y)/24 to first order: integrating f across each centered unit interval adds f″/24, whose sum is f′(y) up to a fourth-derivative remainder. For the Gaussian that remainder is O(n^(−2)); for the fourth-derivative term the midpoint correction is already O(n^(−2)). Thus the two order-n^(−1) terms for fixed j are +x_j φ(x_j)/(24 n σ²) and −κ₄(x_j³−3x_j)φ(x_j)/(24 n σ⁴), where x_j=(y−nμ)/(σ√n). Average over bounded J and Taylor expand at x. The Gaussian CDF supplies the additional term −xφ(x) Var(J)/(2nσ²); varying x_j in the existing order-n^(−1) terms does not affect the claimed error. Compare [Petrov's lattice local expansions](https://doi.org/10.1137/1109044).

## Relative error on the previously identified rare tails

The [concurrent sharp-tail formula](https://github.com/eliottcassidy2000/math/commit/d379b9550e9860c37b1d2fd26b49fab803e0c91e) gives the leading prefactors. We keep those same prefactors and quantify their relative error all the way to the moderate-deviation edge. Given D/n∈(0,m), let z>0 be the unique solution zK′(z)/K(z)=D/n. Let σ_z² be the variance of the tilted die with weights z^j/K(z), and put
```
L = K(z)^n z^(−D) / sqrt(2π n σ_z²).
```
Then:
```
D < nμ  (z<1):  F(h,D)          ~ L A(z)/(1−z).
D > nμ  (z>1):  C Δ^n − F(h,D) ~ L A(z)/(z−1).
```
Both sides have relative error O(1/[n(1−z)^2]) uniformly when z stays in a positive compact interval and √n |1−z| tends to infinity. In particular fixed noncentral interior slopes have relative O(1/n) error; the formula also applies on the moderate-deviation side of the Gaussian window. The numerator A is specific to the fixed-bank boundary, while the denominator records the span-one geometric tail. For the upper tail it is essential to start at D+1.

Proof: tilt each coefficient of K(z)^n at z. The contribution of a boundary value j and an undershoot l≥0 has multiplier z^(j+l), times the tilted mass at D−j−l. For the deficit use overshoots l≥1 and multiplier z^(j−l), at D+l−j. For a tilted mass at D+u, Fourier inversion at the tilted mean gives
```
sqrt(2π n σ_z²) P_z(S_n=D+u) = 1 + O((1+|u|+u²)/n).
```
Uniformity on the compact interval follows by expanding the centered log characteristic function: the O(n^(−1/2)) cubic term is odd, and its contribution against exp(−i u t/√n) is O(|u|/n); the even Gaussian part differs from its value at u=0 by O(u²/n). The remainder is O(1/n) after integration with the Gaussian bound, and the noncentral frequencies are exponentially small by span one. This estimate also bounds terms outside the support (where the error bound can be bigger than one). Summing the main terms gives the indicated geometric series. Summing the error relative to the main term costs the second moment of the corresponding geometric undershoot or overshoot, which is O((1−z)^(-2)). This proves both estimates without assuming a fixed nonzero distance from the Gaussian window.

This is a rank-versus-fixed-bank frontier for the marked-tree model, not a universality statement for arbitrary query families.

## Replay

The exact coefficient law is checked at 23,868 integer ranks across degrees 2–7, distances 1–12, and n=0,…,12. For degree 4, T=3, n=200, the exact-to-leading ratios are 0.96554 at D=n and 0.98505 for the saturation deficit at D=2n.

```js
function model(d,T,n){
 const m=d-1, B=j=>{
  const u=Math.min(m,Math.max(0,j));
  return Math.min(u*T,d*Math.floor(T/2)+u*(T%2));
 };
 const a=Array.from({length:d},(_,j)=>BigInt(B(j)-B(j-1)));
 const cap=n*m+m;let row=Array.from({length:cap+1},(_,i)=>BigInt(B(i))), poly=[1n];
 for(let h=0;h<n;h++){
  row=row.map((_,i)=>Array.from({length:d},(_,j)=>row[i-j]??0n).reduce((a,b)=>a+b,0n));
  const next=Array(poly.length+m).fill(0n);
  for(let i=0;i<poly.length;i++)for(let j=0;j<d;j++)next[i+j]+=poly[i];
  poly=next;
 }
 const mass=Array(cap+1).fill(0n);
 for(let i=0;i<poly.length;i++)for(let j=0;j<d;j++)mass[i+j]+=poly[i]*a[j];
 let acc=0n;
 row.forEach((f,i)=>{acc+=mass[i];if(f!==acc)throw Error("lattice law");});
 if(acc!==BigInt(B(m))*BigInt(d)**BigInt(n))throw Error("plateau");
 return {row,a,B,cap};
}
function tailRatio(d,T,n,D){
 const {row,a,B,cap}=model(d,T,n);
 const logMoment=t=>{
  const w=Array.from({length:d},(_,i)=>Math.exp(i*t)), K=w.reduce((b,c)=>b+c);
  const mu=w.reduce((b,c,i)=>b+c*i,0)/K;
  const va=w.reduce((b,c,i)=>b+c*(i-mu)**2,0)/K;
  return [K,mu,va];
 };
 let lo=-60,hi=60;
 for(let j=0;j<100;j++){
   const mid=(lo+hi)/2;
   if(logMoment(mid)[1]<D/n)lo=mid;else hi=mid;
 }
 const t=(lo+hi)/2, z=Math.exp(t),[K,,va]=logMoment(t);
 const exact=Number(t<0?row[D]:row[cap]-row[D]);
 const predicted=Math.exp(n*Math.log(K)-D*t)*a.reduce((s,x,j)=>s+Number(x)*z**j,0)/
   (Math.abs(1-z)*Math.sqrt(2*Math.PI*n*va));
 return exact/predicted;
}
let checks=0;
for(let d=2;d<=7;d++)for(let T=1;T<=12;T++)for(let n=0;n<=12;n++)checks+=model(d,T,n).row.length;
console.log(checks);
console.log([40,100,200].map(n=>[n,tailRatio(4,3,n,n),tailRatio(4,3,n,2*n)]));

function central(d,T,n,D){
 const {row,cap,a}=model(d,T,n), C=a.reduce((b,c)=>b+c,0n), mu=(d-1)/2, va=(d*d-1)/12;
 const EJ=a.reduce((b,c,i)=>b+i*Number(c),0)/Number(C);
 const VJ=a.reduce((b,c,i)=>b+(i-EJ)**2*Number(c),0)/Number(C);
 const x=(D+.5-n*mu-EJ)/Math.sqrt(n*va), k4=-(d**4-1)/120;
 const density=t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);
 const E=1000, step=x/E;
 let sum=(density(0)+density(x));
 for(let k=1;k<E;k++)sum+=(k%2?4:2)*density(k*step);
 const phi=.5+step*sum/3, exact=Number(row[D])/Number(row[cap]);
 const shift=density(x)/n*(x*(1/24-VJ/2)/va-k4*(x**3-3*x)/(24*va*va));
 return [exact-phi,exact-phi-shift];
}
console.log([20,40,100,200].map(n=>[n,...central(4,3,n,Math.round(1.5*n+Math.sqrt(n)))]));
```
