# The first seven rows cannot beat the disk: affine box certificate

The [first-three-row certificate](./littlewood-projective-strip-three-row-disk-exclusion.md) extends through row 7: the strip coefficient is **above −1.6469**. The [219-row witness](./riemann-projective-strip-219-rows-beats-half-disk.md) does beat the disk. Thus the least maximum row index at which a fixed strip beats the disk is in **[8,219]**. This bracket does not locate the global minimizer.

## Use opposite curvatures, without assuming convexity

Use the slope-mass objective G of the first-three-row note, with d=(1,1,2,2,4,2,6). By the [cheapest-row rule](./absolute-shtuka-projective-strip-no-skipped-rows-and-two-row-stability.md), a minimizer is represented by decreasing widths a_i=p_i/(2d_i), allowing final zero widths. One reason is that moving mass from an expensive row to an unfilled cheaper row at the same slope leaves every log-distance cost unchanged. With saturated centered intervals this rules out increasing widths.

Cover the mass simplex by dyadic boxes. For each box, replace F(a_i+a_j) by its secant on the range of a_i+a_j (or its constant minimum on a very short range) and replace −F(a_i−a_j) by its tangent at the midpoint difference. Both are *lower* bounds: F''(x)=log|x|≤0 on [−1,1]. F is concave through zero because F' is continuous there. The diagonal difference is the identically zero function. The resulting affine form c+Σ b_i p_i has a lower bound on the box [l,u] intersected with the simplex for *any* λ:
```
c + λ + Σ min((b_i−λ)l_i, (b_i−λ)u_i).
```
The replay uses the greedy box pivot for λ, but correctness does not require its optimality. This certifies regions that contain multiple stationary profiles or touch a face. It does not require polynomial or positive Hessian behavior at a zero width.

## Numerical enclosure and replay

Box bounds and their sums use exact dyadic arithmetic at depths ≤48 (at most seven coordinates, all in [0,1]). The width-order prune compares dyadic products with integer d_i≤6 and retains a slack of 10^−12. F and F' are evaluated by argument reduction and the odd-power logarithm series through exponent 33, with series remainder below 2×10^−17 on [1,2]. The absolute evaluation error is less than 5×10^−13 for F and 5×10^−12 for F': on that octave the series has |y|≤1/3, and multiplying the rounded log(2) by a reduction exponent of magnitude at most 60 adds less than 10^−14. The slope arguments involve at most two divisions by integers ≤12 and a sum or difference; rounding their results changes F by at most 4×10^−16 since |F'|≤1. For F' use |F'(x+e)−F'(x)|≤2|e|(1+|log|e||) when |e|<1/2. These evaluation bounds include those argument errors. A secant is taken only when the range exceeds 10^−4, so its slope error is less than 2×10^−8 (including the denominator error). On a shorter range the constant F(b) is already a true lower bound, since F is decreasing on [0,1].

Consequently each unweighted affine pair contribution, evaluated anywhere in its box, differs from the exact secant-and-tangent expression by less than 4×10^−8. The sum of its weights is 2(Σd_i)²=648, and assembling the linear objective and its box dual, with all magnitudes below 10,000, costs less than another 10^−8 by the binary64 roundoff bound. A margin of 10^−4 on the computed box bound covers all of this. Every retained box in the run passes −1.6468, so the valid global lower bound is −1.6469.

The replay closed all boxes after 853,593 visits at maximum depth 44. Pure JavaScript, no library logarithm:
```js
function verify(n,limit=500000){
const d=Array.from({length:n},(_,i)=>{let x=i+1,y=x;for(let p=2;p<=x;p++)if(x%p===0){y=y/p*(p-1);while(x%p===0)x/=p;}return y;});
const cache=new Map(); const log=x=>{let old=cache.get(x);if(old!==undefined)return old;let arg=x,k=0;while(x<1){x*=2;k--}while(x>=2){x*=0.5;k++}const y=(x-1)/(x+1),yy=y*y;let s=0,t=y;for(let j=1;j<=33;j+=2){s+=t/j;t*=yy}const z=2*s+k*0.6931471805599453;cache.set(arg,z);return z};
const F=x=>x===0?0:x*x*(.5*log(Math.abs(x))-.75);
const D=x=>x===0?0:x*(log(Math.abs(x))-1);
const L=d.map((_,i)=>2*log(i+1));
let processed=0,lowest=Infinity,depth=0;
const pending=[[d.map(()=>0),d.map(()=>1),0]];
while(pending.length){if(processed>=limit)return {n,processed,lowest,depth,remaining:pending.length};let [lo,hi,dep]=pending.pop();if(dep>48)throw Error("depth");processed++;depth=Math.max(depth,dep);let sl=lo.reduce((a,b)=>a+b),sh=hi.reduce((a,b)=>a+b);if(sl>1||sh<1)continue;for(let i=0;i<n;i++){lo[i]=Math.max(lo[i],1-(sh-hi[i]));hi[i]=Math.min(hi[i],1-(sl-lo[i]));}
if(lo.some((x,i)=>x>hi[i]+1e-13))continue;for(let i=0;i<n-1;i++)if(hi[i]*d[i+1]<lo[i+1]*d[i]-1e-12){sl=2;break;}
if(sl>1)continue;let coef=L.slice(),c=0,split=0;for(let i=0;i<n;i++){
if(hi[i]-lo[i]>hi[split]-lo[split])split=i;
const q=2*d[i];
for(let j=0;j<=i;j++){const r=2*d[j],m=(i===j?2:4)*d[i]*d[j];
const a=lo[i]/q+lo[j]/r,b=hi[i]/q+hi[j]/r;
const slope=b-a>1e-4?(F(b)-F(a))/(b-a):0;
const z=i===j?0:(lo[i]+hi[i])/(2*q)-(lo[j]+hi[j])/(2*r);
c+=m*((slope===0?F(b):F(a)-slope*a)-F(z)+D(z)*z);
coef[i]+=m*(slope-D(z))/q;coef[j]+=m*(slope+D(z))/r;
}}
let extra=1-lo.reduce((a,b)=>a+b), lambda=0;
for(const i of coef.map((x,i)=>i).sort((i,j)=>coef[i]-coef[j])){lambda=coef[i];extra-=hi[i]-lo[i];if(extra<=0)break;}
c+=lambda;for(let i=0;i<n;i++){const z=coef[i]-lambda;c+=Math.min(z*lo[i],z*hi[i]);}
if(c>-1.6468){lowest=Math.min(lowest,c);continue;}
let mid=(lo[split]+hi[split])/2;if(hi[split]-lo[split]<1e-7)return {n,processed,c,lo,hi};
let hi2=hi.slice(),lo2=lo.slice();hi2[split]=mid;lo2[split]=mid;pending.push([lo,hi2,dep+1],[lo2,hi,dep+1]);
}
return {n,processed,lowest,depth,remaining:0}
}
const result=verify(7,1000000);
if(result.remaining!==0 || result.lowest<=-1.6468) throw Error(JSON.stringify(result));
console.log(result);
```
