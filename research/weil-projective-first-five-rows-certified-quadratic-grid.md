# The first five projective strip rows cannot beat the half-disk

For primitive directions confined to rows 1 through 5 in any integral chart, the limiting coefficient is **greater than −1.642**, whereas the half-disk gives about −1.647030. Row masses are optimized over, not fixed. The proof uses the [saturated interval objective](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md) and the [decreasing-width condition at global minima](https://github.com/eliottcassidy2000/math/blob/e5e5c34a4050c9778a057d1494ccb6c5310efae9/research/hardy-projective-cusp-row-activation.md). It improves on the [three-row certificate](https://github.com/eliottcassidy2000/math/blob/1da58d4145a8cdad91797ec672a0a75e343c5036/research/absolute-shtuka-projective-three-row-certified-lower.md). The error control below avoids an ordinary linear Lipschitz loss, and handles nearly equal interval widths without bounding the Hessian at the diagonal.

Write c=(1,1,2,2,4), and round the cumulative row masses to the 1/K grid with one uniform offset U in [0,1): replace successive cumulative sums S_i by floor(K S_i+U)/K. Resulting differences are valid masses, their expected values are the original masses, and the change in each mass is at most 1/K. At an ordered-width profile, the grid candidates necessarily satisfy (m_i+1)/c_i ≥ (m_(i+1)−1)/c_(i+1), where m are the integer rounded masses. The linear height term is exactly preserved in expectation.

For F(t)=t² log|t|/2−3t²/4, all the sum and difference endpoint arguments have |t|≤1. Thus the positive F terms in the objective are concave and their expectation can only go down. For the negative F terms use the Taylor remainder: if |Δ|≤d, the excess over the tangent of −F is at most
```
(d²/2)(log(2/d)+3/2).
```
Indeed on an interval of length s, the integral of −log|t| is no larger than on the centered interval, i.e. s(log(2/s)+1). Integrate this once more and use monotonicity in d on [0,1]. The linear remainder cancels in expectation. For the pair i,j take d=(1/c_i+1/c_j)/(2K). At K=192 even the smallest such d has log(2/d)+3/2<9. Summing the error gives at most
```
9 Σ_(i,j) c_i c_j d² = 9·28.75 / 192².
```
It follows that the grid minimum minus this number is a lower bound on the continuous minimum. We need the grid only near ordered profiles: no assertion of convexity or a unique minimizer is used.

The following exact-integer replay gives 2,662,373 grid candidates, smallest interval **lower endpoint** −1634706724907/10¹² at masses (62,31,39,26,34)/192. Subtracting the displayed error still gives >−1.642. The log enclosure repeatedly scales by 2 to [1,2), uses 18 terms of 2 atanh((x−1)/(x+1)), and encloses the scaled truncation tail (less than one unit) and the 18 integer round-downs. All objective sums using Number are exact integers: endpoint magnitudes are below 10¹², heights at most 4·10¹² each, and the sum of the absolute weighted terms is below 10¹⁵.

```js

const K=192,c=[1,1,2,2,4],Q=8*K,S=10n**12n;
const abs=x=>x<0n?-x:x, floor=(p,q)=>p>=0n?p/q:-((-p+q-1n)/q);
function base(a,b){const u=a-b,v=a+b;let i=u,j=v,s=0n;for(let k=0;k<18;k++){s+=2n*S*i/(BigInt(2*k+1)*j);i*=u*u;j*=v*v;}return s;}
const ln2=base(2n,1n);
function logBounds(a,b){let k=0n;while(a<b){a*=2n;k--;}while(a>=2n*b){b*=2n;k++;}const l=base(a,b)+k*ln2;const d=20n*(1n+abs(k));return [l-d,l+d];}
const FL=[0],FU=[0];
for(let z=1;z<=Q;z++){const [l,u]=logBounds(BigInt(z),BigInt(Q));const zz=BigInt(z*z),q=BigInt(4*Q*Q);FL[z]=Number(floor(zz*(2n*l-3n*S),q));FU[z]=Number(-floor(-zz*(2n*u-3n*S),q));}
const ht=c.map((_,i)=>{const [l]=logBounds(BigInt(i+1),1n);return Array.from({length:K+1},(_,a)=>Number(floor(2n*l*BigInt(a),BigInt(K))));});
const m=[];let min=Infinity,arg=[],n=0;
function rec(i,r){if(i===5){if(r!==0)return;n++;let x=0;
 for(let a=0;a<5;a++){x+=ht[a][m[a]];for(let b=0;b<=a;b++){const h=m[a]*4/c[a],j=m[b]*4/c[b];x+=(a===b?2:4)*c[a]*c[b]*(FL[h+j]-FU[Math.abs(h-j)]);}}
 if(!Number.isSafeInteger(x))throw Error('overflow');
 if(x<min){min=x;arg=m.slice();}return;}
 let cap=i===0?r:Math.min(r,Math.floor((m[i-1]+1)*c[i]/c[i-1]+1));
 for(let j=i===4?r:0;j<=cap;j++){m[i]=j;rec(i+1,r-j);}
}rec(0,K);if(n!==2662373||min!==-1634706724907||arg.join()!=='62,31,39,26,34')throw Error('certificate');
console.log({n,min,arg});

```

[Shared multiscale witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) suggests a single rounding offset for all row masses. [Exact vs. noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) separates the exact integer enclosure from a sampled optimum. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) suggests keeping the error on the signed pair endpoints until Jensen has canceled the linear terms. This rules out fixed widths through five, not finite strips of arbitrary height.
