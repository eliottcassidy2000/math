# The seven-clock joint leakage frontier at every integral mass

In [Euler's seven-clock example](./arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md), omit the indices +1 and −2, so the good character magnitudes on the two orbits are {2,3} and {1,3}. The two nondominated choices persist for **every integral mass m≥2**, even permitting arbitrary nonconcentrated support. No three-or-more-site distribution adds a Pareto point.

Write x_i=1−cos(2πi/7), i=1,2,3, and f_i=−(1/2)log(1−2(m−1)x_i/m²). Then the exact frontier consists of
```
distance 2:  (f1+f3, f1+f2)
distance 3:  (f1+f2, f2+f3).
```
Here the measures are (m−1)δ₀+δ_d, up to translating, negating the distance, or reversing the named orientation of the two masses. A two-site measure at any other split of the mass cannot improve either coordinate, since both coordinates increase monotonically with k(m−k). The remaining distance 1 has costs (f2+f3,f1+f3), and is strictly dominated by distance 2. Each nondominated vector is attained; since f1<f2<f3, their separate minima still cannot be attained jointly. This result is about formal marked Fourier registers, not about actual prime gaps or arithmetic leakage.

## Quantitative exclusion of larger supports

Let A and B be the two orbit costs. The [scalar all-mass theorem](./arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md), applied separately to each set of good characters, gives A≥f1+f2 and B≥f1+f2 for every nonconcentrated measure. Hence an extra Pareto point would have to satisfy strictly both A<f1+f3 and B<f2+f3: otherwise one of the two listed points already dominates it. It is sufficient to exclude the open corner
```
A+B < f1+f2+2f3.
```

For at least three sites the cross-mass sum P=Σ_{a<b}n_a n_b is at least 2m−3 (the minimizing mass pattern is m−2,1,1). The squared-modulus deficiency identity and −log s≥(1−s²)/2 imply
```
A+B ≥ ((2m−3)/m²)·(2x1+x2+x3).
```
Indeed the smallest angular-energy sum among the three distance classes is at d=2. At m=7 this lower bound exceeds 0.870 while the corner upper bound is less than 0.853. Moreover after multiplying both by m²/(m−1), the lower bound increases with m and the corner bound decreases: the latter is a fixed combination of x_i K(2(m−1)x_i/m²), with K(t)=−log(1−t)/t increasing. Thus the strict exclusion holds for every m≥7. The small m=3,4,5,6 have respectively 35, 140, 371, 812 labeled mass vectors on at least three sites. For each, the exact squared Fourier products certify that one of the two listed pairs strictly improves **both** orbit costs. Mass 2 is exactly the starting distance table.

The proof combines a convex-energy bound for the two-coordinate corner with a finite algebraic audit, not merely scalar optimization. The severe loss of scalar optimality reported by the [larger-prime two-orbit family](./cauchy-arithmetic-tensor-index-two-exact-leakage-frontier.md) is stated there for mass two; this note does not assert that its longer frontier persists unchanged at higher mass.

## Exact finite and endpoint audit

The three cosine values, in descending order, are the roots of 8z³+4z²−4z−1. Rational sign-changing brackets disambiguate them; Fourier powers are then enclosed with exact integer arithmetic. The log test at m=7 uses twelve positive Taylor terms and its geometric remainder upper bound. This JS function body uses BigInt for all comparisons.

```js
const D=10n**9n;
const L=[D,623489801n,-222520934n,-900968868n],H=[D,623489802n,-222520933n,-900968867n];
const poly=x=>8n*x*x*x+4n*x*x*D-4n*x*D*D-D*D*D;
for(let i=1;i<=3;i++)if(poly(L[i])*poly(H[i])>=0n)throw Error("root bracket");
function prodBounds(ns,k,l){
 const z=k=>{
  let a=0n,b=0n;
  for(let i=0;i<7;i++)for(let j=0;j<7;j++){
   const r=(Math.abs(i-j)*k)%7,u=Math.min(r,7-r),w=BigInt(ns[i]*ns[j]);
   a+=w*L[u];b+=w*H[u];
  }
  return [a<0n?0n:a,b];
 };
 const a=z(k),b=z(l);return [a[0]*b[0],a[1]*b[1]];
}
const lens=[[2,3],[1,3]],out=[];
for(let m=3;m<=6;m++){
 const refs=[2,3].map(d=>{const r=[m-1,0,0,0,0,0,0];r[d]=1;return lens.map(([k,l])=>prodBounds(r,k,l)[0]);});
 let n=0;
 function go(a,r){
  if(a.length===6){
   a=[...a,r];if(a.filter(x=>x>0).length<3)return;
   const v=lens.map(([k,l])=>prodBounds(a,k,l)[1]);
   if(!refs.some(w=>w.every((b,i)=>b>v[i])))throw Error("finite dominance");
   n++;return;
  }
  for(let j=0;j<=r;j++)go([...a,j],r-j);
 }
 go([],m);out.push(n);
}
// Rational certificates at m=7. All log series terms are bounded upwards.
const ceil=(a,b)=>(a+b-1n)/b;
function upper(num,den){
 const Q=10n**12n;
 let s=0n;
 for(let j=1n;j<=12n;j++)s+=ceil(Q*num**j,j*den**j);
 return s+ceil(Q*num**13n,13n*den**12n*(den-num));
}
const U=L.slice(1).map(x=>upper(12n*(D-x),49n*D));
if(U[0]+U[1]+2n*U[2]>=1706n*10n**9n)throw Error("corner upper < .853");
const low=11n*(4n*D-2n*H[1]-H[2]-H[3]);
if(1000n*low<=870n*49n*D)throw Error("energy lower > .870");
return {finite:out,cornerUpper:Number(U[0]+U[1]+2n*U[2])/2e12,energyLower:Number(low)/(49e9)};
```
