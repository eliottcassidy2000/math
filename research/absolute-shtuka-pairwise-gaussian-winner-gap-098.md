# A certified 0.098 gap in the Gaussian winner upper bound

The [continuum nested-count proof](./absolute-shtuka-pairwise-gaussian-winner-continuum-threshold-gap.md) gives the following nonnegative contribution to the deficit from π/2:
```
∫₀¹² (q−q_*)² dx + ∫_(0<x<y<12) 16y/(1+y²)^3 [x−y(1−q)]_+² dy dx,
```
where q_*=(1+x²)^−1 and the bound holds when √m>12. The same rigorous grid argument gives a lower bound of **0.098** for this deficit, improving the previously certified 0.079. This calculation makes no new claim about the exact leading constant.

Use grid step 1/640 and only fully ordered cells with the y-cell no more than two units above the x-cell. Omitted terms are nonnegative. For an x-cell [a,b], replace q_* by q₀=1/(1+b²) in the squared term for q≤q₀, and lower bound each y-cell weight using its left numerator and right denominator. The penalty is increasing in q; for q≥q₀ it suffices to take the value at q₀. The resulting convex single-coordinate function has quadratic curvature at least two, so its value at any rational t minus a quarter of its squared derivative is a valid lower bound for its minimum. The integer computation uses bisection only to select the evaluation point; it is not trusted for correctness. The total integer numerator is 6,275,978,199 on the scale 64,000,000,000, strictly above 0.098.

```js

const grid=640,lim=12,N=grid*lim,Q=100000n,D=1000000000n,R=100000000n,g=BigInt(grid),g2=g*g;
const W=Array.from({length:N},(_,j)=>{
 const k=BigInt(j),h=k+1n;return D*16n*k*g2*g2/(g2+h*h)**3n;
});
const P=g2*D;
let sum=0n;
for(let i=0;i<N;i++){
 const a=BigInt(i),b=BigInt(i+1),B=g2+b*b;
 function f(k){
   let S=0n,T=0n;
   for(let j=i+1;j<N&&j<(i+1)+2*grid;j++){
    const h=BigInt(j+1);let z=a*Q-h*(Q-k);
    if(z>0n){S+=W[j]*z*z;T+=W[j]*z*h;}
   }
   const delta=k*B-g2*Q;
   return [delta*delta*P+S*B*B,delta*P+T*B];
 }
 let l=0n,u=Q;
 while(u-l>1n){const k=(l+u)/2n;if(f(k)[1]<0n)l=k;else u=k;}
 const [V,B1]=f(l);
 const a0=R*(V*P-B1*B1)/(Q*B*P)**2n;
 if(a0>0n)sum+=a0;
}

if(sum!==6275978199n || 1000n*sum<=98n*R*BigInt(grid))throw sum;
```
