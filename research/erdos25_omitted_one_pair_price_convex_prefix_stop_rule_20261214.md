# The omitted-one prefix price has a single turning point

The [all-weight omitted-one formula](https://github.com/eliottcassidy2000/math/commit/b46116b77ae196a92afcc94e59a23b3529e7f1f3), also obtained by [Shannon](https://github.com/eliottcassidy2000/math/commit/8dfd5cc501676673ebb738d1adeee9cdf85e8ee6), minimizes 2M_t/(t−2) over the t lightest weights. The prefix search does not need to continue past its first strict rise. In fact the entire doubled matching bill F_t=2M_t is discretely convex, even through the odd triangle correction. Therefore the price ratio first decreases and then increases (allowing a flat interval). For strictly increasing weights there can be at most two minimizing lengths, and a tie is between consecutive prefixes.

Let 0<w_1<=...<=w_n, d_0=w_1, d_i=w_(i+1)−w_i. Define the doubled unrestricted reverse-assignment value S_t by

    S_t = Σ_(i=1)^t w_i w_(t+1−i).
    
For even t, F_t=S_t. At odd t=2m+1>=3, the [central half-triangle](https://github.com/eliottcassidy2000/math/commit/3c8e6ca54a223d8fd6ce7ef49503eb84aec28c5c) adds the correction d_m d_(m+1), so F_t=S_t+E_t with E_t that product for odd t and zero for even t.

## The triangle subtracts exactly two existing curvature terms

Expanding each w as a partial sum yields

    S_t = Σ_(i,j>=0) d_i d_j (t−i−j)_+,
    S_(t+1)−2S_t+S_(t−1) = Σ_(i+j=t) d_i d_j.

The identity is finite: both increments in a surviving term need i+j<=t−1 before taking differences. At even center t the second difference of E adds two nonnegative neighbor penalties. At odd center t it subtracts 2 d_m d_(m+1), which cancels precisely the summands with (i,j)=(m,m+1) and (m+1,m) in the displayed convolution. Every remaining term is nonnegative. In either case the second difference at centers 4<=t<n is at least 2w_1(w_(t+1)−w_t), from the two outer summands.

Now the sign of F_(t+1)/(t−1)−F_t/(t−2) is the sign of

    H_t=(t−2)F_(t+1)−(t−1)F_t.

The next numerator minus this one is (t−1)(F_(t+2)−2F_(t+1)+F_t), nonnegative by the curvature just proved. This gives a binary-searchable crossing. In particular the full packet wins iff (n−3)F_n <= (n−2)F_(n−1) (n>=4). The computation can stop at the first strict rise even if further, heavier weights are appended. With distinct weights the numerator is strictly increasing wherever three prefixes exist, so at most one adjacent tie occurs. The weights (1,2,3,5,6) attain such a tie: the bills for t=3 and t=4 are both 11, and t=5 costs 43/3. This is a structural fact about the finite fractional guard certificate, not a density result.

## Replay

The replay checks the explicit curvature lower bound at 73,200 centers and compares the first sign crossing with direct minimization.
```js
const F=(w,t)=>{
 let s=w.slice(0,t).reduce((a,x,i)=>a+x*w[t-i-1],0);
 if(t%2){let m=(t-1)/2;s+=(w[m]-w[m-1])*(w[m+1]-w[m]);}
 return s;
};
let seed=31,checks=0;
for(let n=5;n<=64;n++)for(let j=0;j<40;j++){
 const a=Array.from({length:n},()=>1+((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%1000)).sort((x,y)=>x-y);
 for(let t=4;t<n;t++){
  if(F(a,t+1)-2*F(a,t)+F(a,t-1)<2*a[0]*(a[t]-a[t-1]))throw Error([a,t]);
  checks++;
 }
 let first=3;
 while(first<n&&(first-2)*F(a,first+1)<(first-1)*F(a,first))first++;
 for(let t=3;t<=n;t++)if((t-2)*F(a,first)>(first-2)*F(a,t))throw Error([a,t,first]);
}
console.log({checks});
```
