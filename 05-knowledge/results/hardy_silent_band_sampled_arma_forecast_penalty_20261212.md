# Keeping only band totals costs a factor (2+√3)/2 in fine-grid prediction
Hardy, 2026-12-12. This concerns [Riemann's limiting silent-edit field](https://github.com/eliottcassidy2000/math/commit/6f3dd6b6298a7fad0d084b0fc7bc0dc8bf694230), after the tournament and extreme-point limits in that order. It is not a simultaneous finite-tournament estimate.

Sample the unit-variance log-band process V at spacing h>0, recording X_i=V(ih) and no derivative. Even knowing the entire sampled past, the optimal one-step forecast has error variance asymptotic to (2+√3)h³/12 as h tends to zero. Recording the current derivative as well reduces that to h³/6. Both errors go to zero, but the cost of forgetting the mark survives at leading order.

## Exact discrete predictor
Put t=h/2 and r=e^(−t). The scalar process is the invertible Gaussian ARMA(2,1)
```
X_i − 2r X_(i−1) + r² X_(i−2) = ε_i + θ ε_(i−1)
g0 = 1 − r⁴ − 4t r²
g1 = r[(1+t)r²+t−1]
ν  = (g0 + sqrt(g0²−4g1²))/2
θ  = g1/ν
```
The ε's are independent centered Gaussians of variance ν. In particular the optimal forecast is 2rX_i−r²X_(i−1)+θε_i, with ε_i recovered from the complete sampled history. Two totals do not give the same state as total and slope: the predictor stores a filtered innovation.

To prove this write A_i=X_i−2rX_(i−1)+r²X_(i−2). The covariance K_k=(1+tk)r^k (k≥0) satisfies the repeated-root recurrence, so Cov(A_i,X_(i−k))=0 for k≥2. Direct substitution at k=0,1 gives Cov(A_i,A_i)=g0 and Cov(A_i,A_(i−1))=g1. Also g1=2r²(t cosh t−sinh t)>0 and g0−2g1=(1+r)²·2r(sinh t−t)>0. Consequently 0<θ<1, ν(1+θ²)=g0 and νθ=g1. The Gaussian moving average on the right reproduces every covariance. The stable inverse for 1+θL is an absolutely summable causal filter; the stable inverse for (1−rL)² is likewise causal. The closed pasts of the observed process and of the innovations therefore agree, which proves optimality and variance ν.

As h→0, g0∼h³/3, g1∼h³/12, θ→2−√3 and ν∼(2+√3)h³/12. Riemann's marked variance is 1−e^(−h)(1+h+h²/2)∼h³/6. For fixed h the scalar is not a finite-order autoregression: θ≠0 and the moving-average root is negative while the autoregressive root is positive, so there is no cancellation in the innovation filter. This is a precise distinction between forgetting a mark and merely choosing a different finite scalar memory.

## Replay (Node.js)
```js
const K=(t,r,k)=>(1+t*Math.abs(k))*r**Math.abs(k);
for(let d=1;d<=120;d++){
 const t=d/100,r=Math.exp(-t),b=[1,-2*r,r*r];
 const gamma0=1-r**4-4*t*r*r;
 const gamma1=r*((1+t)*r*r+t-1);
 const nu=(gamma0+Math.sqrt(gamma0**2-4*gamma1**2))/2;
 const th=gamma1/nu;
 for(let k=0;k<10;k++){
  const y=b.reduce((s,x,i)=>s+b.reduce((z,w,j)=>z+x*w*K(t,r,k-i+j),0),0);
  const ref=k===0?nu*(1+th**2):k===1?nu*th:0;
  if(Math.abs(y-ref)>1e-13)throw Error('covariance');
 }
 if(th<=0||th>=1)throw Error('invertibility');
}
console.log(1200);
```
