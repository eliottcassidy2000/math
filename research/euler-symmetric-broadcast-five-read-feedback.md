# Five symmetric adaptive reads beat every fixed bank

Use a fair root and a ternary tree of height two with common symmetric edge correlation 0<λ<1. Read one leaf in each of root branches A and B. If they agree, finish A by reading its other two leaves and read one from C. If they disagree, read one from C and finish whichever of A and B agrees with C. Then use Bayes classification. This beats all fixed five-sets throughout 0<λ<1. At λ=1/2 success is 2935/4096 versus 2908/4096; exact dynamic programming also makes the policy optimal there.

For reproducibility, write α=(1+λ)/(1−λ)=1+u. A branch with a positive and b negative responses has two root-conditional numerators α^(a+1)+α^b and α^a+α^(b+1), sharing denominator (1+α)^(a+b+1). Multiply the three branch numerators to obtain each terminal transcript’s two weights, sum their absolute differences, and divide by 4(2+u)^8 for the excess success over 1/2. Comparing the resulting polynomials:
* Fixed allocation (2,2,1): policy advantage numerator 12u^4(1+u)^2; equivalently a success gain (3/16)λ^4(1−λ²)^2.
* (3,2,0): advantage numerator 28u^4+56u^5+32u^6+4u^7.
* (3,1,1): advantage numerator D+4 min(0,W), where D=16u^4+32u^5+20u^6+4u^7 and W=4u²+12u³+10u^4−3u^6−u^7. Even D+4W is positive, equal to 16u²+48u³+56u^4+32u^5+8u^6.

These are all three partitions of five into three terms bounded by three, hence all fixed designs.

## Four-read exact controls

New exact checks: at all 45 combinations of arity 2,3,4, height 2,3,4 and stay/flip odds 2:1, 3:1, 5:1, 10:1, 11:10, the best four-read adaptive result ties the best four-read fixed set. This is evidence, not an all-channel or all-height theorem. The three-read symmetric theorem is [here](euler-broadcast-three-leaf-majority-geometry.md).

The JS below uses exact integer likelihoods and quotients only by automorphisms of the named partial tree. Seed 0 is unread, 1 and 2 are the two signs; max over representative unread leaf names is exact because rooted tree automorphisms act recursively on equal child shapes. The common denominator includes all edges, even those whose leaves are unread. Terminal likelihood difference is the exact correct objective, because the root is fair and the policy's decision is encoded by the recorded leaf values.

```js
function go(d,n,a,b,k=4){
const N=d**n, zero=Array(N).fill(0); const scales=[1n];for(let i=1;i<=n;i++)scales.push((BigInt(a+b)*scales[i-1])**BigInt(d));a=BigInt(a);b=BigInt(b);
function tree(v,s,j){if(!j)return [String(v[s]),v[s]===1?0n:1n,v[s]===2?0n:1n,[s]]; const D=d**(j-1),cs=Array.from({length:d},(_,i)=>tree(v,s+i*D,j-1));let x=1n,y=1n;for(const [,u,w] of cs){x*=a*u+b*w;y*=b*u+a*w}const h=new Set(), reps=[];for(const [key,,, r] of cs)if(!h.has(key)){h.add(key);reps.push(...r)}return ['('+cs.map(c=>c[0]).sort().join('')+')',x,y,reps];}
function filt(v,reps){return reps.filter(r=>!v[r])}
const cache=new Map();function dp(v,t){const [key,x,y,reps]=tree(v,0,n);if(!t)return x>y?x-y:y-x;const id=t+key;if(cache.has(id))return cache.get(id);let max=0n;for(const r of filt(v,reps)){v[r]=1;const x=dp(v,t-1);v[r]=2;const y=dp(v,t-1);v[r]=0;if(x+y>max)max=x+y}cache.set(id,max);return max}
const banks=new Map();function banksrec(v,t){const [key,,, reps]=tree(v,0,n);if(banks.has(key))return;banks.set(key,t?null:v.flatMap((x,i)=>x?[i]:[]));if(t)for(const r of filt(v,reps)){v[r]=1;banksrec(v,t-1);v[r]=0}}
banksrec(zero,k);let fixed=0n,bank;function ev(v,arr,i){if(i===arr.length)return dp(v,0);v[arr[i]]=1;const x=ev(v,arr,i+1);v[arr[i]]=2;const y=ev(v,arr,i+1);v[arr[i]]=0;return x+y}
for(const ar of banks.values())if(ar){const v=ev(zero,ar,0);if(v>fixed){fixed=v;bank=ar}}const ad=dp(zero,k);return {d,n,a:String(a),b:String(b),fixed:String(fixed),ad:String(ad),bank,diff:String(ad-fixed),den:String(4n*scales[n])}}

for(const d of [2,3,4])for(const n of [2,3,4])for(const [a,b] of [[2,1],[3,1],[5,1],[10,1],[11,10]]){
  const result=go(d,n,a,b);
  if(result.diff!=="0") throw Error(JSON.stringify(result));
}
console.log(go(3,2,3,1,5));
```
